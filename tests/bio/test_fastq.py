"""
Tests for edms.bio.fastq

fastq.py is ~6200 lines, the majority of which are either:
  (a) thin wrappers around external CLI bioinformatics tools (umi_tools, cutadapt,
      bowtie2, samtools, fgbio) that live in a separate 'umi_tools' conda env not
      available here, or
  (b) matplotlib/seaborn plotting functions built on top of (c).
Real test effort is focused on (c): the pure-Python/pandas/Biopython parsing,
quality-score handling, sequence alignment, and data-wrangling functions that do the
actual scientific computation. Three real bugs were found and fixed directly in
fastq.py during this work (split_fastqs_by_expected_errors()'s unsupported
write_gzip kwarg, trim_filter()'s 5' trim off-by-one, and extract_umis()'s
.extract_umi/.extract_umis log-path typo); the tests below assert the corrected
behavior.

Covers:
- fuzzy_substring_search(): Levenshtein-distance substring search
- _iter_fastq_files() / _natural_sorted_paths(): file discovery & natural sorting
- revcom_fastqs() / unzip_fastqs() / comb_fastqs(): real file I/O via Bio.SeqIO/gzip
  (no external binaries involved)
- split_fastqs_by_expected_errors(): expected-error quality computation
- trim_filter(): quality-based read filtering, trimming, and N-masking
- find_AA_edits(), trim(), format_alignment(), find_indel(): sequence-alignment
  helpers behind genotype()
- genotype(), outcomes(), abundances(): edit-calling and tidy summarization
- edit_change(): amino-acid property/conservation classification
- _signature_phred_summary(): per-signature Phred quality summaries
- _count_fractions() / _aggregate_edit_outcomes(): count -> fraction/percent conversion
  behind count_signatures(), including fastq files with no assigned reads
- editing_per_library(): editing relative to epeg-ngRNA library abundance, including
  paired regions files with no desired counts
- extract_umis() / trim_motifs(): subprocess command construction (mocked; the
  underlying binaries are not installed in this env)
- _parse_cutadapt_log() / trim_motifs_summary(): cutadapt log parsing and the
  read-fate summary built from it (logs are written as fixtures, so cutadapt
  itself is not needed)
"""
import builtins
import gzip
import os
import shutil
import time
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import pytest
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner
from Bio.SeqRecord import SeqRecord

from edms.bio import fastq
from edms.gen import io
from edms.gen import tidy as t
from edms.bio.signature import signature_from_alignment


# =========================================================================== #
# fuzzy_substring_search()
# =========================================================================== #
def test_fuzzy_substring_search_exact_match():
    df = fastq.fuzzy_substring_search(text="AAACGTAAA", pattern="CGT", max_distance=0)
    assert len(df) == 1
    row = df.iloc[0]
    assert row["window"] == "CGT"
    assert row["distance"] == 0
    assert row["start_i"] == 3
    assert row["end_i"] == 6


def test_fuzzy_substring_search_within_distance():
    df = fastq.fuzzy_substring_search(text="AAACGAAAA", pattern="CGT", max_distance=1)
    assert len(df) == 1
    assert df.iloc[0]["window"] == "CGA"
    assert df.iloc[0]["distance"] == 1


def test_fuzzy_substring_search_no_match_above_distance():
    df = fastq.fuzzy_substring_search(text="AAAAAAAAA", pattern="CGT", max_distance=0)
    assert len(df) == 0
    assert list(df.columns) == ["pattern", "window", "distance", "start_i", "end_i"]


def test_fuzzy_substring_search_multiple_hits():
    df = fastq.fuzzy_substring_search(text="CGTAACGT", pattern="CGT", max_distance=0)
    assert sorted(df["start_i"]) == [0, 5]


# =========================================================================== #
# _iter_fastq_files() / _natural_sorted_paths()
# =========================================================================== #
def test_iter_fastq_files_finds_fastq_and_gz_recursively(tmp_path):
    (tmp_path / "sub").mkdir()
    (tmp_path / "a.fastq").write_text("@x\nA\n+\nI\n")
    (tmp_path / "sub" / "b.fastq.gz").write_bytes(b"")
    (tmp_path / "not_fastq.txt").write_text("ignore me")

    found = sorted(fastq._iter_fastq_files(str(tmp_path)))
    basenames = sorted(os.path.basename(p) for p in found)
    assert basenames == ["a.fastq", "b.fastq.gz"]


def test_iter_fastq_files_empty_dir(tmp_path):
    assert list(fastq._iter_fastq_files(str(tmp_path))) == []


def test_natural_sorted_paths_basename_orders_numerically():
    paths = ["/x/file10.fastq", "/x/file2.fastq", "/x/file1.fastq"]
    result = fastq._natural_sorted_paths(paths)
    assert [os.path.basename(p) for p in result] == ["file1.fastq", "file2.fastq", "file10.fastq"]


def test_natural_sorted_paths_key_root_uses_relpath():
    root = "/root"
    paths = ["/root/sub/file2.fastq", "/root/sub/file10.fastq"]
    result = fastq._natural_sorted_paths(paths, key_root=root)
    assert result == ["/root/sub/file2.fastq", "/root/sub/file10.fastq"]


# =========================================================================== #
# fastq_open() / fastq_stem() / strip_fastq_suffix()
# (the gzip-or-plain dispatch every reader & writer in this module now shares)
# =========================================================================== #
def test_fastq_open_reads_plain_and_gzipped_identically(tmp_path):
    text = "@r1\nACGT\n+\nIIII\n"
    plain = tmp_path / "x.fastq"
    plain.write_text(text)
    zipped = tmp_path / "x.fastq.gz"
    with gzip.open(zipped, "wt") as fh:
        fh.write(text)

    with fastq.fastq_open(plain) as fh:
        assert fh.read() == text
    with fastq.fastq_open(zipped) as fh:
        assert fh.read() == text


def test_fastq_open_writes_gzip_only_for_a_gz_path(tmp_path):
    """The path's suffix is what picks the format, which is what lets a caller name an output file
    & get the format its name asks for without branching on it."""
    plain = tmp_path / "out.fastq"
    with fastq.fastq_open(plain, "wt") as fh:
        fh.write("hello\n")
    assert plain.read_bytes()[:2] != b"\x1f\x8b"  # not a gzip magic number

    zipped = tmp_path / "out.fastq.gz"
    with fastq.fastq_open(zipped, "wt") as fh:
        fh.write("hello\n")
    assert zipped.read_bytes()[:2] == b"\x1f\x8b"
    with gzip.open(zipped, "rt") as fh:
        assert fh.read() == "hello\n"


def test_fastq_stem_strips_the_whole_suffix():
    assert fastq.fastq_stem("s_S1_L001_R1_001.fastq.gz") == "s_S1_L001_R1_001"
    assert fastq.fastq_stem("s_S1_L001_R1_001.fastq") == "s_S1_L001_R1_001"


def test_fastq_stem_returns_none_for_a_non_fastq():
    """How every caller tells a fastq file from the rest of the directory; the .gz arm used to be
    checked 1st by hand in each of them, so .fastq.gz never came back as 's.fastq'."""
    assert fastq.fastq_stem("notes.txt") is None
    assert fastq.fastq_stem("s.fastq.bak") is None
    assert fastq.fastq_stem("s.fq") is None  # .fq is not what the pipeline reads


def test_fastq_stem_prefers_the_longer_suffix():
    assert fastq.fastq_stem("a.b.fastq.gz") == "a.b"


def test_strip_fastq_suffix_also_handles_fq_and_never_returns_none():
    assert fastq.strip_fastq_suffix("/d/s.fq.gz") == "s"
    assert fastq.strip_fastq_suffix("/d/s.fq") == "s"
    assert fastq.strip_fastq_suffix("/d/s.fastq.gz") == "s"
    assert fastq.strip_fastq_suffix("/d/notes.txt") == "notes"


# =========================================================================== #
# revcom_fastqs() / unzip_fastqs() / comb_fastqs()
# (real Bio.SeqIO + gzip file I/O -- no external binaries)
# =========================================================================== #
FASTQ_CONTENT = "@r1\nACGT\n+\nIIII\n@r2\nTTTT\n+\nIIII\n"


@pytest.fixture
def fastq_in_dir(tmp_path):
    in_dir = tmp_path / "in"
    in_dir.mkdir()
    (in_dir / "a.fastq").write_text(FASTQ_CONTENT)
    with gzip.open(in_dir / "b.fastq.gz", "wt") as f:
        f.write(FASTQ_CONTENT)
    return in_dir


def test_revcom_fastqs_uncompressed(fastq_in_dir, tmp_path):
    out_dir = tmp_path / "revcom"
    fastq.revcom_fastqs(in_dir=str(fastq_in_dir), out_dir=str(out_dir))

    content = (out_dir / "a.fastq").read_text()
    lines = content.strip().split("\n")
    # r1 = ACGT (palindromic revcomp), r2 = TTTT -> revcomp AAAA
    assert lines[1] == "ACGT"
    assert lines[5] == "AAAA"


def test_revcom_fastqs_gzipped(fastq_in_dir, tmp_path):
    out_dir = tmp_path / "revcom"
    fastq.revcom_fastqs(in_dir=str(fastq_in_dir), out_dir=str(out_dir))
    with gzip.open(out_dir / "b.fastq.gz", "rt") as f:
        lines = f.read().strip().split("\n")
    assert lines[5] == "AAAA"


def test_unzip_fastqs_decompresses_only_gz_files(fastq_in_dir, tmp_path):
    out_dir = tmp_path / "unzip"
    fastq.unzip_fastqs(in_dir=str(fastq_in_dir), out_dir=str(out_dir))
    # Only the .fastq.gz input produces an unzipped output (unzip_fastqs ignores
    # already-uncompressed .fastq files under its own logic).
    assert os.listdir(out_dir) == ["b.fastq"]
    assert (out_dir / "b.fastq").read_text() == FASTQ_CONTENT


def test_comb_fastqs_non_recursive_concatenates_in_natural_order(fastq_in_dir, tmp_path):
    out_dir = tmp_path / "comb"
    fastq.comb_fastqs(in_dir=str(fastq_in_dir), out_dir=str(out_dir), out_file="combined.fastq")
    combined = (out_dir / "combined.fastq").read_text()
    assert combined == FASTQ_CONTENT + FASTQ_CONTENT  # a.fastq then b.fastq.gz (natural sort)


def test_comb_fastqs_gzipped_output(fastq_in_dir, tmp_path):
    out_dir = tmp_path / "comb"
    fastq.comb_fastqs(in_dir=str(fastq_in_dir), out_dir=str(out_dir), out_file="combined.fastq.gz")
    with gzip.open(out_dir / "combined.fastq.gz", "rt") as f:
        combined = f.read()
    assert combined == FASTQ_CONTENT + FASTQ_CONTENT


def test_comb_fastqs_invalid_suffix_raises(fastq_in_dir, tmp_path):
    with pytest.raises(ValueError, match="fastq"):
        fastq.comb_fastqs(in_dir=str(fastq_in_dir), out_dir=str(tmp_path / "comb"), out_file="combined.txt")


def test_comb_fastqs_recursive_one_output_per_subdir(tmp_path):
    in_dir = tmp_path / "in"
    (in_dir / "groupA").mkdir(parents=True)
    (in_dir / "groupB").mkdir(parents=True)
    (in_dir / "groupA" / "x.fastq").write_text(FASTQ_CONTENT)
    (in_dir / "groupB" / "y.fastq").write_text(FASTQ_CONTENT)

    out_dir = tmp_path / "comb_recursive"
    fastq.comb_fastqs(in_dir=str(in_dir), out_dir=str(out_dir), recursive=True, recursive_zip=False)

    assert sorted(os.listdir(out_dir)) == ["groupA.fastq", "groupB.fastq"]
    assert (out_dir / "groupA.fastq").read_text() == FASTQ_CONTENT


# =========================================================================== #
# split_fastqs_by_expected_errors()
# CONFIRMED BUG: the nested helper is called with a `write_gzip` keyword argument
# that its signature does not accept, so the public function raises a TypeError
# on every call regardless of input -- the function is completely unusable.
# fastq.py ~line 560-566 (call site) vs ~line 440-445 (def site).
# =========================================================================== #
def test_split_fastqs_by_expected_errors_is_actually_callable(tmp_path):
    (tmp_path / "sample1.fastq").write_text("@r1\nACGT\n+\nIIII\n")
    out = fastq.split_fastqs_by_expected_errors(indir=str(tmp_path))
    assert out["total_reads"].iloc[0] == 1


def test_split_fastqs_by_expected_errors_splits_reads_by_threshold(tmp_path):
    # r1: all Q40 -> expected_errors ~= 4e-4 (< 1.0 threshold) -> ee0 bucket
    # r2: all Q0  -> expected_errors = 4.0   (>= 1.0 threshold) -> eeplus bucket
    (tmp_path / "sample1.fastq").write_text(
        "@r1\nACGT\n+\nIIII\n"
        "@r2\nACGT\n+\n!!!!\n"
    )
    out = fastq.split_fastqs_by_expected_errors(indir=str(tmp_path), threshold=1.0)
    row = out.iloc[0]
    assert row["total_reads"] == 2
    assert row["reads_expected_errors_lt_threshold"] == 1
    assert row["reads_expected_errors_ge_threshold"] == 1

    sample_dir = tmp_path / "split_fastqs_by_expected_errors" / "sample1"
    with gzip.open(sample_dir / "sample1_EE_lt_1.0.fastq.gz", "rt") as f:
        assert f.read().splitlines()[0] == "@r1"
    with gzip.open(sample_dir / "sample1_EE_ge_1.0.fastq.gz", "rt") as f:
        assert f.read().splitlines()[0] == "@r2"


def test_split_fastqs_by_expected_errors_write_gzip_false_writes_plain_fastq(tmp_path):
    (tmp_path / "sample1.fastq").write_text("@r1\nACGT\n+\nIIII\n")
    fastq.split_fastqs_by_expected_errors(indir=str(tmp_path), write_gzip=False)
    sample_dir = tmp_path / "split_fastqs_by_expected_errors" / "sample1"
    assert (sample_dir / "sample1_EE_lt_1.0.fastq").is_file()
    assert not (sample_dir / "sample1_EE_lt_1.0.fastq.gz").exists()


def test_split_fastqs_by_expected_errors_no_files_raises_filenotfound(tmp_path):
    empty_dir = tmp_path / "empty"
    empty_dir.mkdir()
    with pytest.raises(FileNotFoundError):
        fastq.split_fastqs_by_expected_errors(indir=str(empty_dir))


# =========================================================================== #
# trim_filter()
# The forward (5') quality-trim scan (fastq.py ~L2378-2380) records i+1 -- the
# position just past the last low-quality base -- as the slice start, mirroring
# the reversed (3') scan (~L2381-2383), which records the first low-quality
# index found scanning backward as the (exclusive) slice end. A single
# low-quality base at either end of a read is trimmed symmetrically.
# =========================================================================== #
def _mk_record(seq, quals, rid="r1"):
    r = SeqRecord(Seq(seq), id=rid)
    r.letter_annotations["phred_quality"] = quals
    return r


def test_trim_filter_passthrough_when_all_thresholds_met():
    r = _mk_record("ACGTACGTAC", [40] * 10)
    rid, seq, seqN, quals, alls, avgs, trims, masks = fastq.trim_filter(
        r, qall=10, qavg=30, qtrim=0, qmask=0, alls=0, avgs=0, trims=0, masks=0,
    )
    assert rid == "r1"
    assert str(seq) == "ACGTACGTAC"
    assert alls == 0 and avgs == 0 and trims == 0 and masks == 0


def test_trim_filter_drops_read_below_qall_threshold():
    r = _mk_record("ACGTACGTAC", [40, 40, 40, 5, 40, 40, 40, 40, 40, 40])
    rid, seq, seqN, quals, alls, avgs, trims, masks = fastq.trim_filter(
        r, qall=10, qavg=30, qtrim=0, qmask=0, alls=0, avgs=0, trims=0, masks=0,
    )
    assert rid is None and seq is None
    assert alls == 1 and avgs == 0


def test_trim_filter_drops_read_below_qavg_threshold():
    r = _mk_record("ACGTACGTAC", [15] * 10)
    rid, seq, seqN, quals, alls, avgs, trims, masks = fastq.trim_filter(
        r, qall=10, qavg=30, qtrim=0, qmask=0, alls=0, avgs=0, trims=0, masks=0,
    )
    assert rid is None
    assert alls == 0 and avgs == 1


def test_trim_filter_masks_low_quality_bases_to_N():
    quals = [40, 40, 5, 40, 40, 40, 40, 40, 40, 40]
    r = _mk_record("ACGTACGTAC", quals)
    rid, seq, seqN, out_quals, alls, avgs, trims, masks = fastq.trim_filter(
        r, qall=1, qavg=1, qtrim=0, qmask=10, alls=0, avgs=0, trims=0, masks=1,
    )
    assert str(seq) == "ACGTACGTAC"   # unmasked sequence untouched
    assert str(seqN) == "ACNTACGTAC"  # low-quality base #2 masked to N
    assert masks == 2                 # counter incremented from initial value of 1


def test_trim_filter_3prime_trims_single_trailing_low_quality_base():
    quals = [40, 40, 40, 40, 40, 40, 40, 40, 40, 5]
    r = _mk_record("ACGTACGTAC", quals)
    rid, seq, seqN, out_quals, alls, avgs, trims, masks = fastq.trim_filter(
        r, qall=1, qavg=1, qtrim=10, qmask=0, alls=0, avgs=0, trims=0, masks=0,
    )
    assert str(seq) == "ACGTACGTA"  # trailing low-quality base correctly dropped
    assert trims == 1


def test_trim_filter_5prime_trims_single_leading_low_quality_base():
    quals = [5, 40, 40, 40, 40, 40, 40, 40, 40, 40]
    r = _mk_record("ACGTACGTAC", quals)
    rid, seq, seqN, out_quals, alls, avgs, trims, masks = fastq.trim_filter(
        r, qall=1, qavg=1, qtrim=10, qmask=0, alls=0, avgs=0, trims=0, masks=0,
    )
    assert str(seq) == "CGTACGTAC"  # expect the single bad leading base dropped
    assert trims == 1


def test_trim_filter_qtrim_disabled_skips_trimming():
    quals = [5, 5, 40, 40, 40, 40, 40, 40, 5, 5]
    r = _mk_record("ACGTACGTAC", quals)
    rid, seq, seqN, out_quals, alls, avgs, trims, masks = fastq.trim_filter(
        r, qall=1, qavg=1, qtrim=0, qmask=0, alls=0, avgs=0, trims=0, masks=0,
    )
    assert str(seq) == "ACGTACGTAC"
    assert trims == 0


# =========================================================================== #
# find_AA_edits(), trim(), format_alignment(), find_indel()
# =========================================================================== #
def test_find_AA_edits_single_substitution():
    assert fastq.find_AA_edits(wt="MAK", res=1, seq="MAN") == "K3N"


def test_find_AA_edits_no_difference_returns_unknown():
    # find_AA_edits() is only ever called by genotype() after it has already
    # confirmed wt != seq (the wt==seq case is special-cased to 'WT' upstream), so
    # 'Unknown' here just documents find_AA_edits()'s own standalone behavior.
    assert fastq.find_AA_edits(wt="MAK", res=1, seq="MAK") == "Unknown"


def test_find_AA_edits_multiple_substitutions_joined_with_comma():
    assert fastq.find_AA_edits(wt="MAKG", res=1, seq="MANA") == "K3N, G4A"


def test_find_AA_edits_respects_res_offset():
    assert fastq.find_AA_edits(wt="MAK", res=101, seq="MAN") == "K103N"


def test_trim_truncates_to_multiple_of_three():
    assert fastq.trim("ATGGCTA") == "ATGGCT"
    assert str(fastq.trim(Seq("ATGGCTA"))) == "ATGGCT"


def test_trim_already_multiple_of_three_unchanged():
    assert fastq.trim("ATGGCTAAA") == "ATGGCTAAA"


def test_format_alignment_middle_string():
    mid = fastq.format_alignment("ATG-CT", "ATGACT")
    assert mid == "|||-||"


def test_format_alignment_return_full_text():
    full = fastq.format_alignment("AT", "AC", return_alignment=True)
    assert full == "AT\n|.\nAC"


def test_find_indel_in_frame_deletion():
    wt = "ATGGCTAAA"      # M A K
    mut = "ATGAAA"        # M K   (codon 'GCT'/A deleted)
    edit, category = fastq.find_indel(wt=wt, mut=mut, res=1)
    assert category == "In-frame Deletion"
    assert edit == "AK2K"


def test_find_indel_in_frame_insertion():
    wt = "ATGGCTAAA"          # M A K
    mut = "ATGGCTGCTAAA"      # M A A K (extra 'GCT'/A codon inserted)
    edit, category = fastq.find_indel(wt=wt, mut=mut, res=1)
    assert category == "In-frame Insertion"
    assert edit == "M1MA"


def test_find_indel_frameshift():
    wt = "ATGGCTAAA"     # 9 nt
    mut = "ATGGCAAA"     # 8 nt -> not a multiple of 3
    edit, category = fastq.find_indel(wt=wt, mut=mut, res=1)
    assert category == "Frameshift Indel"
    assert edit == "K3fs"


# =========================================================================== #
# genotype(), outcomes(), abundances()
# =========================================================================== #
@pytest.fixture
def wt_seq():
    return "ATGGCTAAA"  # M A K


def test_genotype_calls_wt_reads_as_WT(wt_seq):
    fastqs = {"s1": pd.DataFrame({"nuc": [wt_seq], "prot": [str(Seq(wt_seq).translate())]})}
    out = fastq.genotype(fastqs=fastqs, res=1, wt=wt_seq, save=False)
    assert out["s1"].iloc[0]["Edit"] == "WT"
    assert out["s1"].iloc[0]["Category"] == "WT"


def test_genotype_calls_substitution(wt_seq):
    mut_nuc = "ATGGCTAAC"  # M A N  (K -> N)
    fastqs = {"s1": pd.DataFrame({"nuc": [mut_nuc], "prot": [str(Seq(mut_nuc).translate())]})}
    out = fastq.genotype(fastqs=fastqs, res=1, wt=wt_seq, save=False)
    assert out["s1"].iloc[0]["Edit"] == "K3N"
    assert out["s1"].iloc[0]["Category"] == "Substitution"


def test_genotype_calls_indel_when_length_differs(wt_seq):
    del_nuc = "ATGAAA"  # deletion relative to wt_seq
    fastqs = {"s1": pd.DataFrame({"nuc": [del_nuc], "prot": [str(Seq(fastq.trim(del_nuc)).translate())]})}
    out = fastq.genotype(fastqs=fastqs, res=1, wt=wt_seq, save=False)
    assert out["s1"].iloc[0]["Edit"] == "AK2K"
    assert out["s1"].iloc[0]["Category"] == "In-frame Deletion"


def test_genotype_empty_translation_calls_unknown_flanks(wt_seq):
    fastqs = {"s1": pd.DataFrame({"nuc": [wt_seq], "prot": [""]})}
    out = fastq.genotype(fastqs=fastqs, res=1, wt=wt_seq, save=False)
    assert out["s1"].iloc[0]["Edit"] == "Unknown"
    assert out["s1"].iloc[0]["Category"] == "Flanks"


def test_genotype_rejects_out_of_frame_wt():
    with pytest.raises(ValueError, match="not in-frame"):
        fastq.genotype(fastqs={}, res=1, wt="ATGGC", save=False)


def test_outcomes_counts_and_fractions(wt_seq):
    fastqs = {"s1": pd.DataFrame({
        "nuc": [wt_seq, "ATGGCTAAC", "ATGAAA", ""],
        "prot": [
            str(Seq(wt_seq).translate()),
            str(Seq("ATGGCTAAC").translate()),
            str(Seq(fastq.trim("ATGAAA")).translate()),
            "",
        ],
    })}
    genotyped = fastq.genotype(fastqs=fastqs, res=1, wt=wt_seq, save=False)
    out = fastq.outcomes(fastqs=genotyped)

    assert set(out["fastq_file"]) == {"s1"}
    assert set(out["count"]) == {1}
    assert np.allclose(out["fraction"], 0.25)
    assert set(out["Edit"]) == {"WT", "K3N", "AK2K", "Unknown"}


def test_abundances_isolates_single_desired_edit():
    df = pd.DataFrame({
        "fastq_file": ["s1"] * 3,
        "Edit": ["K3N", "WT", "A5G"],
        "count": [5, 10, 3],
        "fraction": [0.28, 0.56, 0.16],
    })
    out = fastq.abundances(df=df, desired_edits=["K3N"])
    assert list(out["Edit"]) == ["K3N"]


def test_abundances_combinations_includes_paired_edit_strings():
    df = pd.DataFrame({
        "fastq_file": ["s1"] * 4,
        "Edit": ["K3N", "A5G", "K3N, A5G", "WT"],
        "count": [5, 3, 2, 10],
        "fraction": [0.25, 0.15, 0.10, 0.50],
    })
    out = fastq.abundances(df=df, desired_edits=["K3N", "A5G"], combinations=2)
    assert set(out["Edit"]) == {"K3N", "A5G", "K3N, A5G"}


def test_abundances_reads_from_file_path(tmp_path):
    csv_pt = tmp_path / "outcomes.csv"
    pd.DataFrame({
        "fastq_file": ["s1"],
        "Edit": ["K3N"],
        "count": [5],
        "fraction": [1.0],
    }).to_csv(csv_pt, index=False)
    out = fastq.abundances(df=str(csv_pt), desired_edits=["K3N"])
    assert list(out["Edit"]) == ["K3N"]


# =========================================================================== #
# edit_change()
# =========================================================================== #
def test_edit_change_substitution_classification():
    df = pd.DataFrame({"Edit": ["K3N"]})
    out = fastq.edit_change(df, edit="Edit")
    row = out.iloc[0]
    assert row["Before"] == "K" and row["After"] == "N" and row["AA Number"] == 3
    assert row["Initial AA"] == "K" and row["Resulting AA"] == "N"
    assert row["Change"] == "Polar"  # K (basic) -> N (polar)


def test_edit_change_excludes_WT_and_multi_edit_rows():
    df = pd.DataFrame({"Edit": ["K3N", "WT", "K3N, A5G", "Not WT"]})
    out = fastq.edit_change(df, edit="Edit")
    assert list(out["Edit"]) == ["K3N"]


def test_edit_change_insertion_classification():
    df = pd.DataFrame({"Edit": ["A5AG"]})
    out = fastq.edit_change(df, edit="Edit")
    row = out.iloc[0]
    assert row["Initial AA"] == "A" and row["Resulting AA"] == "insG"


def test_edit_change_deletion_classification():
    df = pd.DataFrame({"Edit": ["GA5A"]})
    out = fastq.edit_change(df, edit="Edit")
    row = out.iloc[0]
    assert row["Initial AA"] == "G" and row["Resulting AA"] == "del"


def test_edit_change_includes_aa_properties_when_requested():
    df = pd.DataFrame({"Edit": ["K3N"]})
    out = fastq.edit_change(df, edit="Edit", aa_properties=["hydrophobicity"])
    assert "Before_AA_Properties" in out.columns
    assert "hydrophobicity" in out.iloc[0]["Before_AA_Properties"]


# =========================================================================== #
# _signature_phred_summary()
# =========================================================================== #
def _global_aligner():
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.1
    return aligner


def test_signature_phred_summary_snv_reports_read_base_quality():
    ref = "ACGTACGTAC"
    query = "ACGTGCGTAC"  # SNV at 0-based pos 4: A->G
    aligner = _global_aligner()
    aln = aligner.align(ref, query)[0]
    sig = signature_from_alignment(aln, ref_seq=ref, query_seq=query)

    read_quals = [30] * len(query)
    read_quals[4] = 10
    result = fastq._signature_phred_summary(sig, aln, read_quals)
    snv_min, snv_med, snv_mean, snv_max, read_min, read_med, read_mean, read_max = result
    assert snv_min == 10 and snv_max == 10
    assert read_min == 10 and read_max == 30


def test_signature_phred_summary_no_variant_returns_nan():
    ref = "ACGTACGTAC"
    aligner = _global_aligner()
    aln = aligner.align(ref, ref)[0]
    sig = signature_from_alignment(aln, ref_seq=ref, query_seq=ref)
    result = fastq._signature_phred_summary(sig, aln, [30] * len(ref))
    assert all(np.isnan(v) for v in result[:4])


def test_signature_phred_summary_insertion_uses_inserted_base_quality():
    ref = "ACGTACGTAC"
    query = "ACGTAACGTAC"  # inserted extra 'A' after 0-based ref pos 4
    aligner = _global_aligner()
    aln = aligner.align(ref, query)[0]
    sig = signature_from_alignment(aln, ref_seq=ref, query_seq=query)
    assert len(sig.indels) == 1 and sig.indels[0].ins != ""

    read_quals = [30] * len(query)
    result = fastq._signature_phred_summary(sig, aln, read_quals)
    assert not np.isnan(result[0])  # an inserted-base quality was found


def test_signature_phred_summary_deletion_uses_flanking_base_quality():
    ref = "ACGTACGTAC"
    query = "ACGTCGTAC"  # 1-nt deletion relative to ref
    aligner = _global_aligner()
    aln = aligner.align(ref, query)[0]
    sig = signature_from_alignment(aln, ref_seq=ref, query_seq=query)
    assert len(sig.indels) == 1 and sig.indels[0].dellen > 0

    read_quals = [30] * len(query)
    result = fastq._signature_phred_summary(sig, aln, read_quals)
    assert not np.isnan(result[0])


# =========================================================================== #
# extract_umis() / trim_motifs()
# Subprocess command construction only -- umi_tools/cutadapt are not installed in
# this env (they live in the separate 'umi_tools' conda env per the README), so
# subprocess.run is mocked and we assert on the constructed command string(s).
# =========================================================================== #
class _FakeCompletedProcess:
    def __init__(self):
        self.stdout = ""
        self.stderr = ""


def test_extract_umis_constructs_umi_tools_command(tmp_path, mocker):
    fastq_dir = tmp_path / "fastqs"
    fastq_dir.mkdir()
    (fastq_dir / "sample1.fastq").write_text(FASTQ_CONTENT)
    out_dir = tmp_path / "out"

    mock_run = mocker.patch("edms.bio.fastq.subprocess.run", return_value=_FakeCompletedProcess())
    fastq.extract_umis(fastq_dir=str(fastq_dir), out_dir=str(out_dir), bc_pattern="NNNN", env="myenv")

    assert mock_run.call_count == 1
    command = mock_run.call_args[0][0]
    assert "conda run -n myenv umi_tools extract" in command
    assert "--bc-pattern=NNNN" in command
    assert f"--stdin={str(fastq_dir / 'sample1.fastq')}" in command
    assert mock_run.call_args.kwargs["shell"] is True


def test_extract_umis_log_path_matches_created_directory(tmp_path, mocker):
    """extract_umis() creates the logging subdirectory
    os.path.join(out_dir, '.extract_umis') (plural) via mkdir(), and the
    constructed umi_tools --log path must reference that same directory."""
    fastq_dir = tmp_path / "fastqs"
    fastq_dir.mkdir()
    (fastq_dir / "sample1.fastq").write_text(FASTQ_CONTENT)
    out_dir = tmp_path / "out"

    created_dirs = []
    real_mkdir = fastq.mkdir

    def _tracking_mkdir(dir, *a, **kw):
        created_dirs.append(os.path.abspath(str(dir)))
        return real_mkdir(dir, *a, **kw)

    mocker.patch("edms.bio.fastq.mkdir", side_effect=_tracking_mkdir)
    mock_run = mocker.patch("edms.bio.fastq.subprocess.run", return_value=_FakeCompletedProcess())
    fastq.extract_umis(fastq_dir=str(fastq_dir), out_dir=str(out_dir), bc_pattern="NNNN")

    command = mock_run.call_args[0][0]
    # Extract the directory referenced by --log=<dir>/<file>.log
    log_arg = [tok for tok in command.split() if tok.startswith("--log=")][0]
    log_dir = os.path.dirname(log_arg[len("--log="):])
    assert log_dir in created_dirs


def test_trim_motifs_derives_motif5_motif3_from_target_sequence(tmp_path, mocker):
    fastq_dir = tmp_path / "fastqs"
    fastq_dir.mkdir()
    (fastq_dir / "sample1.fastq").write_text(FASTQ_CONTENT)

    in_file = pd.DataFrame({
        "target_name": ["t1"],
        "target_sequence": ["AAAAAAAAAAGGGGGGGGGG(ATCG)CCCCCCCCCCTTTTTTTTTT"],
    })

    mock_run = mocker.patch("edms.bio.fastq.subprocess.run", return_value=_FakeCompletedProcess())
    # subprocess.run is mocked, so cutadapt never writes the logs that
    # trim_motifs_summary() reads; summary=False keeps this test on the
    # motif derivation it is checking.
    fastq.trim_motifs(fastq_dir=str(fastq_dir), out_dir=str(tmp_path / "out"), in_file=in_file,
                      motif_length=10, summary=False)

    assert mock_run.call_count == 2
    first_command = mock_run.call_args_list[0][0][0]
    second_command = mock_run.call_args_list[1][0][0]
    assert "-g GGGGGGGGGG" in first_command
    assert "-a CCCCCCCCCC" in second_command


def test_trim_motifs_requires_motif_source(tmp_path):
    fastq_dir = tmp_path / "fastqs"
    fastq_dir.mkdir()
    with pytest.raises(ValueError, match="in_file"):
        fastq.trim_motifs(fastq_dir=str(fastq_dir), out_dir=str(tmp_path / "out"))


# =========================================================================== #
# count_signatures(): single motif regions, Signature reference frame & cut site outcomes
# =========================================================================== #
CS_FLANK5 = "GGCCAATT"
CS_FLANK3 = "AATTGGCC"
CS_REGION = "TTGACCTAGGATCCAGTTACGGATCAAGCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCTAGCTAC"
CS_REF = CS_FLANK5 + CS_REGION + CS_FLANK3


def _cs_library(**kw):
    from edms.bio import pe
    edit = CS_REF[:30] + "C" + CS_REF[31:]                       # intended A>C SNV at region index 22
    row = {"ID": "p1", "Edit": "E1", "fastq": "s1.fastq", "Reference_sequence": CS_REF, "Edit_sequence": edit,
           "Spacer_sequence": CS_REF[0:20],                       # spans flank5 => not in CS_REGION; nick at region 9
           "ngRNA_Spacer_sequence": str(Seq(CS_REF[50:70]).reverse_complement())}   # nick at region 45
    row.update(kw)
    lib = pe.pegRNA_signature(pd.DataFrame([row]), flank5_sequence=CS_FLANK5, flank3_sequence=CS_FLANK3,
                              ngRNA_spacer_sequence='ngRNA_Spacer_sequence')
    return lib                                                    # Signature objects (not strings) straight from pegRNA_signature()


def _cs_write_fastq(path, reads):
    with open(path, "w") as f:
        for name, seq in reads.items():
            f.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")


def _cs_sig_names(sig_dir):
    """The Signature files of a directory by name, leaving out the part directory of a run still
    going (or of one that was killed), which is not a sample."""
    return sorted(fn for fn in os.listdir(str(sig_dir)) if fn != fastq.SIGNATURE_PART_DIR)


def _cs_signature(out_dir, name="s1"):
    """The per-read Signature table, read back whatever format it was written in."""
    pts = [pt for pt in fastq.signature_files(os.path.join(str(out_dir), "Signature"))
           if fastq.signature_name(pt) == name]
    assert len(pts) == 1, f"expected 1 {name} Signature file, found {pts}"
    return io.get(pt=pts[0])


def _cs_run(tmp_path, df_ref, reads, **kw):
    fq_dir = Path(tmp_path) / "fq"
    fq_dir.mkdir(parents=True, exist_ok=True)
    _cs_write_fastq(fq_dir / "s1.fastq", reads)
    out_dir = tmp_path / "out"
    fastq.count_signatures(df_ref=df_ref, signature_col='Signature', id_col='ID', edit_col='Edit',
                           fastq_dir=str(fq_dir), out_dir=str(out_dir), out_file='c.csv', **kw)
    return _cs_signature(out_dir)


def test_count_signatures_motif5_only_keeps_reads_with_the_motif(tmp_path):
    lib = _cs_library()
    reads = {"with_motif": CS_FLANK5 + CS_REGION, "without_motif": "N" * 8 + CS_REGION}
    df_motif5 = pd.DataFrame({"fastq_file": ["s1.fastq"] * 2, "end_i": [len(CS_FLANK5), -1]})
    out = _cs_run(tmp_path, lib, reads, sequence=CS_REGION, df_motif5=df_motif5)
    assert out["ID"].tolist()[0] == "WT"
    assert pd.isna(out["ID"].tolist()[1])


def test_count_signatures_motif3_only_keeps_reads_with_the_motif(tmp_path):
    lib = _cs_library()
    reads = {"with_motif": CS_REGION + CS_FLANK3, "without_motif": CS_REGION + "N" * 8}
    df_motif3 = pd.DataFrame({"fastq_file": ["s1.fastq"] * 2, "start_i": [len(CS_REGION), -1]})
    out = _cs_run(tmp_path, lib, reads, sequence=CS_REGION, df_motif3=df_motif3)
    assert out["ID"].tolist()[0] == "WT"
    assert pd.isna(out["ID"].tolist()[1])


def test_count_signatures_raises_on_a_different_reference_frame(tmp_path):
    lib = _cs_library()
    with pytest.raises(ValueError, match=r"Signature_ref = ref_seq\[3:"):
        _cs_run(tmp_path, lib, {"wt": CS_FLANK5[-3:] + CS_REGION}, sequence=CS_FLANK5[-3:] + CS_REGION)


def test_count_signatures_uses_stored_nick_indexes(tmp_path):
    lib = _cs_library()
    reads = {"wt": CS_REGION,
             "intended": CS_REGION[:22] + "C" + CS_REGION[23:],
             "del_peg_nick": CS_REGION[:7] + CS_REGION[11:],              # spacer is not in ref_seq; stored nick (9) is used
             "del_ng_nick": CS_REGION[:43] + CS_REGION[47:],              # ngRNA labels from the stored ngRNA nick (45)
             "far_snv": CS_REGION[:60] + ("A" if CS_REGION[60] != "A" else "C") + CS_REGION[61:]}
    out = _cs_run(tmp_path, lib, reads, sequence=CS_REGION, fastq_col='fastq')
    assert out["ID"].tolist() == ["WT", "p1", "p1 indels", "p1 ngRNA indels", "Not WT"]


def test_count_signatures_falls_back_to_spacer_search_without_nick_columns(tmp_path):
    lib = _cs_library(Spacer_sequence=CS_REF[12:32])              # nick at region 21
    lib = lib.drop(columns=['Signature_nick_index', 'Signature_ngRNA_nick_index'])
    reads = {"del_peg_nick": CS_REGION[:19] + CS_REGION[23:], "del_ng_nick": CS_REGION[:43] + CS_REGION[47:]}
    lib['Signature'] = lib['Signature'].astype(str)               # string Signatures, as loaded from a saved library
    out = _cs_run(tmp_path, lib, reads, sequence=CS_REGION, fastq_col='fastq')
    assert out["ID"].tolist() == ["p1 indels", "Not WT"]          # ngRNA search is off without ngRNA_spacer_col


def _cs_two_pegRNA_library():
    """p1 nicks at region 9, p2 nicks at region 45; each is assigned to its own fastq file."""
    from edms.bio import pe
    rows = [{"ID": "p1", "Edit": "E1", "fastq": "s1.fastq", "Reference_sequence": CS_REF,
             "Edit_sequence": CS_REF[:30] + "C" + CS_REF[31:], "Spacer_sequence": CS_REF[0:20]},
            {"ID": "p2", "Edit": "E2", "fastq": "s2.fastq", "Reference_sequence": CS_REF,
             "Edit_sequence": CS_REF[:66] + "C" + CS_REF[67:],
             "Spacer_sequence": str(Seq(CS_REF[50:70]).reverse_complement())}]
    return pe.pegRNA_signature(pd.DataFrame(rows), flank5_sequence=CS_FLANK5, flank3_sequence=CS_FLANK3)


CS_SNV_AT_PEG_NICK = CS_REGION[:9] + ("A" if CS_REGION[9] != "A" else "C") + CS_REGION[10:]
CS_DEL_AT_PEG_NICK = CS_REGION[:7] + CS_REGION[11:]
CS_DEL_AT_NG_NICK = CS_REGION[:43] + CS_REGION[47:]


def test_count_signatures_searches_cut_sites_without_fastq_col(tmp_path):
    lib = _cs_library()                                           # pegRNA + ngRNA spacers and stored nick indexes
    reads = {"wt": CS_REGION, "del_peg_nick": CS_DEL_AT_PEG_NICK,
             "snv_peg_nick": CS_SNV_AT_PEG_NICK, "del_ng_nick": CS_DEL_AT_NG_NICK}
    out = _cs_run(tmp_path, lib, reads, sequence=CS_REGION)        # no fastq_col

    assert out["ID"].tolist() == ["WT", "p1 indels", "p1 non-indels", "p1 ngRNA indels"]


def test_count_signatures_without_fastq_col_uses_every_pegRNA(tmp_path):
    lib = _cs_two_pegRNA_library()
    reads = {"del_p1_nick": CS_DEL_AT_PEG_NICK, "del_p2_nick": CS_DEL_AT_NG_NICK}
    out = _cs_run(tmp_path, lib, reads, sequence=CS_REGION)        # no fastq_col => both pegRNAs searched

    assert out["ID"].tolist() == ["p1 indels", "p2 indels"]


def test_count_signatures_with_fastq_col_only_uses_that_fastqs_pegRNAs(tmp_path):
    lib = _cs_two_pegRNA_library()                                 # p2 belongs to s2.fastq, not s1.fastq
    reads = {"del_p1_nick": CS_DEL_AT_PEG_NICK, "del_p2_nick": CS_DEL_AT_NG_NICK}
    out = _cs_run(tmp_path, lib, reads, sequence=CS_REGION, fastq_col='fastq')

    assert out["ID"].tolist() == ["p1 indels", "Not WT"]           # p2's cut site is not searched for s1.fastq


def test_count_signatures_moves_each_fastq_into_a_new_processed_folder(tmp_path):
    lib = _cs_library()
    fq_dir = tmp_path / "fq"
    fq_dir.mkdir()
    for name in ("s1.fastq", "s2.fastq"):
        _cs_write_fastq(fq_dir / name, {"wt": CS_REGION})

    fastq.count_signatures(df_ref=lib, signature_col='Signature', id_col='ID', edit_col='Edit',
                           fastq_dir=str(fq_dir), out_dir=str(tmp_path / "out"), out_file='c.csv',
                           sequence=CS_REGION)

    assert sorted(p.name for p in fq_dir.iterdir()) == ["processed"]          # nothing left to re-count
    assert sorted(p.name for p in (fq_dir / "processed").iterdir()) == ["s1.fastq", "s2.fastq"]


def test_count_signatures_counts_up_when_processed_already_exists(tmp_path):
    lib = _cs_library()
    fq_dir = tmp_path / "fq"
    fq_dir.mkdir()
    (fq_dir / "processed").mkdir()                                            # a previous run's folder
    (fq_dir / "processed" / "s1.fastq").write_text("kept")
    (fq_dir / "processed1").mkdir()
    _cs_write_fastq(fq_dir / "s1.fastq", {"wt": CS_REGION})

    fastq.count_signatures(df_ref=lib, signature_col='Signature', id_col='ID', edit_col='Edit',
                           fastq_dir=str(fq_dir), out_dir=str(tmp_path / "out"), out_file='c.csv',
                           sequence=CS_REGION)

    assert (fq_dir / "processed" / "s1.fastq").read_text() == "kept"          # previous run is not overwritten
    assert (fq_dir / "processed2" / "s1.fastq").exists()


# =========================================================================== #
# Signature file format: parquet by default, csv on request, convertible either way
# =========================================================================== #
def _cs_sig_dir(tmp_path):
    return os.path.join(str(tmp_path), "out", "Signature")


def test_count_signatures_writes_parquet_by_default(tmp_path):
    lib = _cs_library()
    _cs_run(tmp_path, lib, {"wt": CS_REGION}, sequence=CS_REGION)
    assert [os.path.basename(pt) for pt in fastq.signature_files(_cs_sig_dir(tmp_path))] == ["s1.parquet"]


def test_count_signatures_writes_csv_when_asked_for_human_readable(tmp_path):
    lib = _cs_library()
    _cs_run(tmp_path, lib, {"wt": CS_REGION}, sequence=CS_REGION, signature_suf='.csv')
    assert [os.path.basename(pt) for pt in fastq.signature_files(_cs_sig_dir(tmp_path))] == ["s1.csv"]


def test_count_signatures_refuses_a_format_it_cannot_write(tmp_path):
    lib = _cs_library()
    with pytest.raises(ValueError, match="signature_suf"):
        _cs_run(tmp_path, lib, {"wt": CS_REGION}, sequence=CS_REGION, signature_suf='.xlsx')


def test_signature_suffix_falls_back_to_csv_gz_without_pyarrow(monkeypatch, capsys):
    real_import = builtins.__import__

    def no_pyarrow(name, *args, **kw):
        if name == 'pyarrow':
            raise ImportError('no pyarrow here')
        return real_import(name, *args, **kw)

    monkeypatch.setattr(builtins, '__import__', no_pyarrow)
    assert fastq.signature_suffix('.parquet') == '.csv.gz'       # the storage win survives
    assert fastq.signature_suffix('.csv') == '.csv'              # and nothing else is touched
    assert 'pyarrow' in capsys.readouterr().out


def test_both_formats_hand_back_the_same_table(tmp_path):
    """A .parquet run and a .csv run of the same reads must be indistinguishable downstream."""
    lib = _cs_library()
    reads = {"wt": CS_REGION, "edit": CS_REGION[:22] + "C" + CS_REGION[23:],
             "del_peg_nick": CS_DEL_AT_PEG_NICK}
    pq = _cs_run(tmp_path / "a", lib, reads, sequence=CS_REGION)
    csv = _cs_run(tmp_path / "b", lib, reads, sequence=CS_REGION, signature_suf='.csv')
    pd.testing.assert_frame_equal(pq, csv)


def test_convert_round_trips_a_file_through_csv_and_back(tmp_path):
    lib = _cs_library()
    before = _cs_run(tmp_path, lib, {"wt": CS_REGION, "edit": CS_REGION[:22] + "C" + CS_REGION[23:]},
                     sequence=CS_REGION)
    sig_dir = _cs_sig_dir(tmp_path)
    parquet = fastq.signature_files(sig_dir)[0]

    csv = fastq.signature_convert(pt=parquet, signature_suf='.csv', show=False)
    assert csv.endswith('s1.csv') and os.path.exists(parquet)    # the original is kept by default
    pd.testing.assert_frame_equal(io.get(pt=csv), before)

    os.remove(parquet)
    back = fastq.signature_convert(pt=csv, signature_suf='.parquet', replace=True, show=False)
    assert not os.path.exists(csv)                               # replace removed the original
    pd.testing.assert_frame_equal(io.get(pt=back), before)


def test_convert_leaves_a_file_that_is_already_that_format(tmp_path):
    lib = _cs_library()
    _cs_run(tmp_path, lib, {"wt": CS_REGION}, sequence=CS_REGION)
    pt = fastq.signature_files(_cs_sig_dir(tmp_path))[0]
    assert fastq.signature_convert(pt=pt, signature_suf='.parquet', show=False) == pt


def test_convert_dir_rewrites_every_file_and_shrinks_them(tmp_path, capsys):
    lib = _cs_library()
    out_dir = tmp_path / "out"
    fq_dir = tmp_path / "fq"
    fq_dir.mkdir()
    for name in ("s1.fastq", "s2.fastq"):
        _cs_write_fastq(fq_dir / name, {"wt": CS_REGION, "edit": CS_REGION[:22] + "C" + CS_REGION[23:]})
    fastq.count_signatures(df_ref=lib, signature_col='Signature', id_col='ID', edit_col='Edit',
                           fastq_dir=str(fq_dir), out_dir=str(out_dir), out_file='c.csv',
                           sequence=CS_REGION, signature_suf='.csv')

    written = fastq.signature_convert_dir(dir=str(out_dir / "Signature"), signature_suf='.parquet',
                                          replace=True)
    assert sorted(os.path.basename(pt) for pt in written) == ["s1.parquet", "s2.parquet"]
    assert sorted(os.path.basename(pt) for pt in
                  fastq.signature_files(str(out_dir / "Signature"))) == ["s1.parquet", "s2.parquet"]
    assert "2 Signature file(s) -> .parquet" in capsys.readouterr().out


def test_convert_dir_finds_signature_folders_recursively(tmp_path):
    lib = _cs_library()
    for run in ("run1", "run2"):
        _cs_run(tmp_path / run, lib, {"wt": CS_REGION}, sequence=CS_REGION)
    written = fastq.signature_convert_dir(dir=str(tmp_path), signature_suf='.csv',
                                          recursive=True, show=False)
    assert len(written) == 2 and all(pt.endswith('.csv') for pt in written)


def test_count_signatures_dir_reads_whichever_format_is_there(tmp_path):
    """An old .csv run, a new .parquet run, and a half-converted directory all count the same."""
    lib = _cs_library()
    reads = {"wt": CS_REGION, "edit": CS_REGION[:22] + "C" + CS_REGION[23:],
             "del_peg_nick": CS_DEL_AT_PEG_NICK}
    counts = {}
    for tag, suf in (("pq", '.parquet'), ("csv", '.csv')):
        run = tmp_path / tag
        _cs_run(run, lib, reads, sequence=CS_REGION, signature_suf=suf)
        out = run / "recounted"
        fastq.count_signatures_dir(df_ref=lib, signature_col='Signature', id_col='ID', edit_col='Edit',
                                   signature_dir=str(run / "out" / "Signature"),
                                   out_dir=str(out), out_file='c.csv', fastq_suf='.fastq')
        counts[tag] = pd.read_csv(out / "c.csv")
    pd.testing.assert_frame_equal(counts["pq"], counts["csv"])


def test_count_signatures_dir_reads_a_directory_holding_both_formats(tmp_path):
    lib = _cs_library()
    fq_dir = tmp_path / "fq"
    fq_dir.mkdir()
    for name in ("s1.fastq", "s2.fastq"):
        _cs_write_fastq(fq_dir / name, {"wt": CS_REGION})
    out_dir = tmp_path / "out"
    fastq.count_signatures(df_ref=lib, signature_col='Signature', id_col='ID', edit_col='Edit',
                           fastq_dir=str(fq_dir), out_dir=str(out_dir), out_file='c.csv',
                           sequence=CS_REGION)
    # Convert only one of the two, leaving the directory half .parquet and half .csv
    one = [pt for pt in fastq.signature_files(str(out_dir / "Signature"))
           if fastq.signature_name(pt) == "s1"][0]
    fastq.signature_convert(pt=one, signature_suf='.csv', replace=True, show=False)

    recounted = tmp_path / "recounted"
    fastq.count_signatures_dir(df_ref=lib, signature_col='Signature', id_col='ID', edit_col='Edit',
                               signature_dir=str(out_dir / "Signature"),
                               out_dir=str(recounted), out_file='c.csv', fastq_suf='.fastq')
    out = pd.read_csv(recounted / "c.csv")
    assert set(out["fastq_file"]) == {"s1.fastq", "s2.fastq"}    # neither file was dropped


def test_re_running_in_the_other_format_leaves_only_the_new_one(tmp_path):
    """The run that writes last owns the file; a stale sibling would be counted as a 2nd sample."""
    lib = _cs_library()
    reads = {"wt": CS_REGION, "edit": CS_REGION[:22] + "C" + CS_REGION[23:]}
    _cs_run(tmp_path, lib, reads, sequence=CS_REGION)                       # .parquet
    assert [os.path.basename(pt) for pt in fastq.signature_files(_cs_sig_dir(tmp_path))] == ["s1.parquet"]

    _cs_run(tmp_path, lib, reads, sequence=CS_REGION, signature_suf='.csv')  # same out_dir, -hr
    assert _cs_sig_names(_cs_sig_dir(tmp_path)) == ["s1.csv"]                # not both


def test_a_re_run_counts_the_sample_once(tmp_path):
    """The bug this guards: two formats of one name made count_signatures_dir() double it."""
    lib = _cs_library()
    reads = {"wt": CS_REGION, "edit": CS_REGION[:22] + "C" + CS_REGION[23:]}
    _cs_run(tmp_path, lib, reads, sequence=CS_REGION)
    _cs_run(tmp_path, lib, reads, sequence=CS_REGION, signature_suf='.csv')

    out = tmp_path / "recounted"
    fastq.count_signatures_dir(df_ref=lib, signature_col='Signature', id_col='ID', edit_col='Edit',
                               signature_dir=_cs_sig_dir(tmp_path), out_dir=str(out),
                               out_file='c.csv', fastq_suf='.fastq')
    counted = pd.read_csv(out / "c.csv")
    assert counted["count"].sum() == len(reads)                              # 2 reads, not 4
    assert len(counted[counted["ID"] == "WT"]) == 1                          # 1 row per outcome


def test_signature_files_keeps_the_newest_when_a_directory_holds_both(tmp_path, capsys):
    """Directories written before the fix, and signature_convert(replace=False), still have both."""
    lib = _cs_library()
    _cs_run(tmp_path, lib, {"wt": CS_REGION}, sequence=CS_REGION)
    sig_dir = _cs_sig_dir(tmp_path)
    parquet = fastq.signature_files(sig_dir)[0]
    time.sleep(0.01)
    csv = fastq.signature_convert(pt=parquet, signature_suf='.csv', show=False)  # keeps both
    assert _cs_sig_names(sig_dir) == ["s1.csv", "s1.parquet"]

    got = fastq.signature_files(sig_dir)
    assert got == [csv]                                                      # the newer one
    warning = capsys.readouterr().out
    assert "s1 is in 2 formats" in warning and "s1.parquet" in warning


def test_mixed_formats_across_different_samples_are_all_read(tmp_path):
    """One format per name is the rule; the directory as a whole may still be mixed."""
    lib = _cs_library()
    fq_dir = tmp_path / "fq"
    fq_dir.mkdir()
    for name in ("s1.fastq", "s2.fastq"):
        _cs_write_fastq(fq_dir / name, {"wt": CS_REGION})
    out_dir = tmp_path / "out"
    fastq.count_signatures(df_ref=lib, signature_col='Signature', id_col='ID', edit_col='Edit',
                           fastq_dir=str(fq_dir), out_dir=str(out_dir), out_file='c.csv',
                           sequence=CS_REGION)
    one = [pt for pt in fastq.signature_files(str(out_dir / "Signature"))
           if fastq.signature_name(pt) == "s1"][0]
    fastq.signature_convert(pt=one, signature_suf='.csv', replace=True, show=False)

    got = sorted(os.path.basename(pt) for pt in fastq.signature_files(str(out_dir / "Signature")))
    assert got == ["s1.csv", "s2.parquet"]                                   # both kept


def test_aggregate_and_per_edit_outputs_stay_csv(tmp_path):
    """Whatever the Signature files are written as, the results a human reads stay .csv."""
    lib = _cs_library()
    _cs_run(tmp_path, lib, {"wt": CS_REGION}, sequence=CS_REGION)
    out_dir = tmp_path / "out"
    names = sorted(f for f in os.listdir(out_dir) if os.path.isfile(out_dir / f))
    assert names, "no results were written"
    assert all(f.endswith('.csv') for f in names), names        # counts, aggregate & per-threshold
    assert "c.csv" in names and "c_aggregate.csv" in names


def test_count_signatures_dir_counts_cut_site_outcomes_without_fastq_col(tmp_path):
    lib = _cs_library()
    reads = {"wt": CS_REGION, "del_peg_nick": CS_DEL_AT_PEG_NICK, "snv_peg_nick": CS_SNV_AT_PEG_NICK,
             "del_ng_nick": CS_DEL_AT_NG_NICK}
    _cs_run(tmp_path, lib, reads, sequence=CS_REGION)              # writes out/Signature/s1.parquet

    out_dir = tmp_path / "resumed"
    fastq.count_signatures_dir(df_ref=lib, signature_col='Signature', id_col='ID', edit_col='Edit',
                               signature_dir=str(tmp_path / "out" / "Signature"),
                               out_dir=str(out_dir), out_file='c.csv', fastq_suf='.fastq')
    resumed = pd.read_csv(out_dir / "c.csv")

    counts = dict(zip(resumed["ID"], resumed["count"]))
    assert counts["p1 indels"] == 1 and counts["p1 non-indels"] == 1 and counts["p1 ngRNA indels"] == 1
    assert counts["WT"] == 1 and counts["Not WT"] == 0
    assert resumed["count"].sum() == len(reads)                    # nothing dropped by the reference merge


def _cs_other(i):
    return "A" if CS_REGION[i] != "A" else "C"


def test_count_signatures_assigns_one_cut_site_outcome_per_read(tmp_path):
    """A read with unintended changes at several cut sites is labeled once, not once per change."""
    lib = _cs_library()                                            # pegRNA nick at 9, ngRNA nick at 45
    reads = {"del_peg_and_del_ng": CS_REGION[:7] + CS_REGION[11:43] + CS_REGION[47:],
             "snv_peg_and_del_ng": CS_REGION[:9] + _cs_other(9) + CS_REGION[10:43] + CS_REGION[47:],
             "snv_peg_and_snv_ng": CS_REGION[:9] + _cs_other(9) + CS_REGION[10:45] + _cs_other(45) + CS_REGION[46:],
             "del_peg_and_snv_ng": CS_REGION[:7] + CS_REGION[11:45] + _cs_other(45) + CS_REGION[46:],
             "wt": CS_REGION}
    out = _cs_run(tmp_path, lib, reads, sequence=CS_REGION)
    counts = pd.read_csv(tmp_path / "out" / "c.csv")

    assert out["ID"].tolist() == ["p1 indels",          # indels outrank substitutions; pegRNA outranks ngRNA
                                  "p1 ngRNA indels",    # the only indel wins over the pegRNA substitution
                                  "p1 non-indels",      # substitutions only => the first cut site wins
                                  "p1 indels",
                                  "WT"]
    assert len(out) == len(reads)                       # one row per read
    assert counts["count"].sum() == len(reads)          # and each read counted exactly once
    assert counts[counts["count"] > 0].set_index("ID")["count"].to_dict() == {
        "WT": 1, "p1 indels": 2, "p1 non-indels": 1, "p1 ngRNA indels": 1}


def test_count_signatures_assigns_one_outcome_across_pegRNAs(tmp_path):
    """Changes at two different pegRNAs' cut sites still produce a single label."""
    lib = _cs_two_pegRNA_library()                                 # p1 nicks at 9, p2 nicks at 45
    reads = {"del_p1_and_del_p2": CS_REGION[:7] + CS_REGION[11:43] + CS_REGION[47:],
             "snv_p1_and_snv_p2": CS_REGION[:9] + _cs_other(9) + CS_REGION[10:45] + _cs_other(45) + CS_REGION[46:]}
    out = _cs_run(tmp_path, lib, reads, sequence=CS_REGION)
    counts = pd.read_csv(tmp_path / "out" / "c.csv")

    assert out["ID"].tolist() == ["p1 indels", "p1 non-indels"]    # cut_sites order: p1 before p2
    assert counts["count"].sum() == len(reads)                     # p2's rows stay at 0
    assert counts[counts["ID"].str.startswith("p2")]["count"].sum() == 0


# =========================================================================== #
# trim_motifs_summary(): cutadapt log parsing & read-fate summary
# =========================================================================== #
def _cutadapt_log(total: int, adapters: int, percent: str=None) -> str:
    """A cutadapt log carrying the two lines trim_motifs_summary() reads."""
    if percent is None:
        percent = f"{100*adapters/total:.1f}" if total else "nan"
    return ("This is cutadapt 4.4 with Python 3.12.2\n"
            "Command line parameters: -g GGGGGGGGGG -e 0.1 --trimmed-only -o out.fastq in.fastq\n"
            "Processing single-end reads on 1 core ...\n"
            "Finished in 0.001 s (1.000 us/read; 60.000 M reads/minute).\n"
            "\n=== Summary ===\n\n"
            f"Total reads processed:               {total:,}\n"
            f"Reads with adapters:                 {adapters:,} ({percent}%)\n"
            f"Reads written (passing filters):     {adapters:,} ({percent}%)\n")


def _write_cutadapt_logs(log_dir, logs: dict):
    """logs: {fastq file name: (trim5 log, trim53 log or None)}"""
    os.makedirs(log_dir, exist_ok=True)
    for name, (trim5, trim53) in logs.items():
        with open(os.path.join(log_dir, f"{name}_trim5.log"), "w") as handle:
            handle.write(trim5)
        if trim53 is not None:
            with open(os.path.join(log_dir, f"{name}_trim53.log"), "w") as handle:
                handle.write(trim53)


@pytest.fixture
def no_plot(mocker):
    """Isolate the log parsing from the stacked bar plot."""
    return mocker.patch("edms.bio.fastq.p.stack")


def test_parse_cutadapt_log_reads_counts_and_percent():
    out = fastq._parse_cutadapt_log(_cutadapt_log(total=1000, adapters=900))
    assert out == {"total_reads_processed": 1000, "reads_with_adapters": 900,
                   "reads_with_adapters_percent": 90.0}


def test_parse_cutadapt_log_derives_percent_when_cutadapt_reports_nan():
    # cutadapt prints 'nan%' when it cannot compute the percentage itself
    out = fastq._parse_cutadapt_log(_cutadapt_log(total=200, adapters=50, percent="nan"))
    assert out["reads_with_adapters_percent"] == 25.0


def test_parse_cutadapt_log_percent_is_none_without_reads():
    out = fastq._parse_cutadapt_log(_cutadapt_log(total=0, adapters=0))
    assert out["total_reads_processed"] == 0
    assert out["reads_with_adapters_percent"] is None


def test_parse_cutadapt_log_missing_fields_are_none():
    out = fastq._parse_cutadapt_log("This is cutadapt 4.4\nno summary here\n")
    assert out == {"total_reads_processed": None, "reads_with_adapters": None,
                   "reads_with_adapters_percent": None}


def test_trim_motifs_summary_read_fates_sum_to_the_reads_entering_the_5prime_trim(tmp_path, no_plot):
    # 1,000 reads in; 900 keep the 5' motif; of those, 750 also keep the 3' motif
    _write_cutadapt_logs(tmp_path, {"sample1.fastq": (_cutadapt_log(1000, 900),
                                                      _cutadapt_log(900, 750))})
    out = fastq.trim_motifs_summary(pt=str(tmp_path))

    assert out["fastq_file"].tolist() == ["sample1.fastq"]
    row = out.iloc[0]
    assert row["trim5_total_reads_processed"] == 1000
    assert row["trim5_reads_with_adapters"] == 900
    assert row["trim3_total_reads_processed"] == 900
    assert row["missing 5' trim adapter"] == 100
    assert row["missing 3' trim adapter"] == 150
    assert row["found 5' and 3' adapters"] == 750
    # The 3' trim reads the 5' trim's output, so the three fates partition the input
    assert (row["missing 5' trim adapter"] + row["missing 3' trim adapter"]
            + row["found 5' and 3' adapters"]) == row["trim5_total_reads_processed"]


def test_trim_motifs_summary_writes_the_csv(tmp_path, no_plot):
    _write_cutadapt_logs(tmp_path, {"sample1.fastq": (_cutadapt_log(10, 8), _cutadapt_log(8, 6))})
    out = fastq.trim_motifs_summary(pt=str(tmp_path), csv_file="summary.csv")

    written = pd.read_csv(tmp_path / "summary.csv")
    assert written["fastq_file"].tolist() == out["fastq_file"].tolist()
    assert written["found 5' and 3' adapters"].tolist() == [6]


def test_trim_motifs_summary_finds_the_trim_motifs_subdirectory(tmp_path, no_plot):
    _write_cutadapt_logs(tmp_path / ".trim_motifs",
                         {"sample1.fastq": (_cutadapt_log(10, 9), _cutadapt_log(9, 8))})
    out = fastq.trim_motifs_summary(pt=str(tmp_path))  # the output directory, not the log subdirectory

    assert out["fastq_file"].tolist() == ["sample1.fastq"]
    assert (tmp_path / ".trim_motifs" / "trim_motifs_summary.csv").exists()


def test_trim_motifs_summary_orders_fastq_files_naturally(tmp_path, no_plot):
    _write_cutadapt_logs(tmp_path, {name: (_cutadapt_log(10, 9), _cutadapt_log(9, 8))
                                    for name in ("sample10.fastq", "sample2.fastq", "sample1.fastq")})
    out = fastq.trim_motifs_summary(pt=str(tmp_path))
    assert out["fastq_file"].tolist() == ["sample1.fastq", "sample2.fastq", "sample10.fastq"]


def test_trim_motifs_summary_keeps_an_empty_fastq_with_no_percent(tmp_path, no_plot):
    _write_cutadapt_logs(tmp_path, {"empty.fastq": (_cutadapt_log(0, 0), _cutadapt_log(0, 0))})
    out = fastq.trim_motifs_summary(pt=str(tmp_path))

    assert out["trim5_total_reads_processed"].tolist() == [0]
    assert pd.isna(out["trim5_reads_with_adapters_percent"].iloc[0])


def test_trim_motifs_summary_skips_a_fastq_missing_its_3prime_log(tmp_path, no_plot, capsys):
    _write_cutadapt_logs(tmp_path, {"paired.fastq": (_cutadapt_log(10, 9), _cutadapt_log(9, 8)),
                                    "lonely.fastq": (_cutadapt_log(10, 9), None)})
    out = fastq.trim_motifs_summary(pt=str(tmp_path))

    assert out["fastq_file"].tolist() == ["paired.fastq"]
    assert "3' trim log not found for lonely.fastq" in capsys.readouterr().out


def test_trim_motifs_summary_skips_an_unparseable_log(tmp_path, no_plot, capsys):
    _write_cutadapt_logs(tmp_path, {"good.fastq": (_cutadapt_log(10, 9), _cutadapt_log(9, 8)),
                                    "truncated.fastq": ("cutadapt died before the summary\n",
                                                        _cutadapt_log(9, 8))})
    out = fastq.trim_motifs_summary(pt=str(tmp_path))

    assert out["fastq_file"].tolist() == ["good.fastq"]
    assert "could not parse cutadapt logs for truncated.fastq" in capsys.readouterr().out


def test_trim_motifs_summary_raises_without_any_5prime_logs(tmp_path, no_plot):
    (tmp_path / "sample1.fastq_trim53.log").write_text(_cutadapt_log(9, 8))
    with pytest.raises(ValueError, match="no '\\*_trim5.log' cutadapt logs found"):
        fastq.trim_motifs_summary(pt=str(tmp_path))


def test_trim_motifs_summary_raises_when_nothing_can_be_summarized(tmp_path, no_plot):
    _write_cutadapt_logs(tmp_path, {"lonely.fastq": (_cutadapt_log(10, 9), None)})
    with pytest.raises(ValueError, match="no cutadapt logs could be summarized"):
        fastq.trim_motifs_summary(pt=str(tmp_path))


def test_trim_motifs_summary_raises_for_a_missing_path(tmp_path, no_plot):
    with pytest.raises(ValueError, match="cutadapt log directory or file not found"):
        fastq.trim_motifs_summary(pt=str(tmp_path / "absent"))


def test_trim_motifs_summary_reads_a_combined_sh_log(tmp_path, no_plot):
    combined = tmp_path / "20260101_000000.log"
    combined.write_text(
        "preamble that belongs to no source file\n"
        "### SOURCE_FILE: sample1.fastq_trim5.log\n" + _cutadapt_log(1000, 900) +
        "### SOURCE_FILE: sample1.fastq_trim53.log\n" + _cutadapt_log(900, 750) +
        "### SOURCE_FILE: 20260101_000000_memories.csv\n" + "Task,Memory, MB,Time, s\n")
    out = fastq.trim_motifs_summary(pt=str(combined))

    assert out["fastq_file"].tolist() == ["sample1.fastq"]
    assert out.iloc[0]["found 5' and 3' adapters"] == 750
    assert (tmp_path / "trim_motifs_summary.csv").exists()  # beside the combined log


def test_trim_motifs_summary_writes_the_plot(tmp_path):
    _write_cutadapt_logs(tmp_path, {"sample1.fastq": (_cutadapt_log(1000, 900), _cutadapt_log(900, 750)),
                                    "sample2.fastq": (_cutadapt_log(500, 400), _cutadapt_log(400, 300))})
    fastq.trim_motifs_summary(pt=str(tmp_path), plot_file="summary.pdf")  # real plot, Agg backend

    plot = tmp_path / "summary.pdf"
    assert plot.exists() and plot.stat().st_size > 0


def test_trim_motifs_summary_respects_out_dir(tmp_path, no_plot):
    _write_cutadapt_logs(tmp_path / "logs", {"sample1.fastq": (_cutadapt_log(10, 9), _cutadapt_log(9, 8))})
    out_dir = tmp_path / "elsewhere"
    fastq.trim_motifs_summary(pt=str(tmp_path / "logs"), out_dir=str(out_dir), csv_file="summary.csv")
    assert (out_dir / "summary.csv").exists()


# ---------------------------------------------------------------------------
# _count_fractions(): count -> fraction/percent, including the empty-fastq case
# ---------------------------------------------------------------------------

def test_count_fractions_divides_counts_by_the_total():
    df = fastq._count_fractions(
        fastq_df_ref_by=pd.DataFrame({"ID": ["WT", "Not WT", "e1"], "count": [50.0, 25.0, 25.0]}),
        fastq_name="sample1.fastq")

    assert df["fraction"].tolist() == [0.5, 0.25, 0.25]
    assert df["percent"].tolist() == [50.0, 25.0, 25.0]


def test_count_fractions_returns_zeros_when_no_reads_were_assigned(capsys):
    df = fastq._count_fractions(
        fastq_df_ref_by=pd.DataFrame({"ID": ["WT", "Not WT", "e1"], "count": [0.0, 0.0, 0.0]}),
        fastq_name="empty.fastq")

    assert df["fraction"].tolist() == [0.0, 0.0, 0.0]  # no ZeroDivisionError
    assert df["percent"].tolist() == [0.0, 0.0, 0.0]
    assert "empty.fastq has 0 assigned reads" in capsys.readouterr().out


def test_count_fractions_handles_an_empty_reference():
    df = fastq._count_fractions(fastq_df_ref_by=pd.DataFrame({"ID": [], "count": []}),
                                fastq_name="empty.fastq")

    assert df["fraction"].tolist() == []
    assert df["percent"].tolist() == []


def test_aggregate_edit_outcomes_sums_zero_fractions_from_an_empty_fastq():
    counts = fastq._count_fractions(
        fastq_df_ref_by=pd.DataFrame({"ID": ["WT", "Not WT", "e1", "e2"],
                                      "Edit": ["WT", "Not WT", "A1G", "C2T"],
                                      "count": [0.0, 0.0, 0.0, 0.0]}),
        fastq_name="empty.fastq")
    agg = fastq._aggregate_edit_outcomes(fastq_df_ref_by=counts, id_col="ID", edit_col="Edit",
                                         cut_site_outcomes={}, edit_row={"fastq_file": ["empty.fastq"]})

    assert agg["ID"].tolist() == ["WT", "Not WT", "Edit"]
    assert agg["count"].tolist() == [0.0, 0.0, 0.0]
    assert agg["fraction"].tolist() == [0.0, 0.0, 0.0]
    assert agg["percent"].tolist() == [0.0, 0.0, 0.0]


# ---------------------------------------------------------------------------
# editing_per_library(): editing relative to library abundance
# ---------------------------------------------------------------------------

def _editing_per_library_inputs(desired):
    """edit outcomes + paired regions (3x A1G, 1x C2T) keyed to one fastq pair."""
    edit_df = pd.DataFrame({"Edit": ["A1G", "C2T"], "fraction": [0.5, 0.25]})
    paired_regions_df = pd.DataFrame({"Edit": ["A1G"]*3 + ["C2T"],
                                      "ID": ["pegA"]*3 + ["pegC"],
                                      "desired": [desired]*4})
    fastq_ids = pd.DataFrame({"genotyping": ["g1.csv"], "paired_regions": ["p1.csv"]})
    return {"g1.csv": edit_df}, {"p1.csv": paired_regions_df}, fastq_ids


def test_editing_per_library_divides_edit_fraction_by_library_fraction():
    edit_dc, paired_regions_dc, fastq_ids = _editing_per_library_inputs(desired=True)
    out = fastq.editing_per_library(edit_dc=edit_dc, paired_regions_dc=paired_regions_dc, fastq_ids=fastq_ids)

    assert out["library_count+1"].tolist() == [4, 2]  # 3+1 and 1+1
    assert out["library_fraction+1"].tolist() == pytest.approx([4/6, 2/6])
    assert out["editing_per_library"].tolist() == pytest.approx([0.5/(4/6), 0.25/(2/6)])


def test_editing_per_library_returns_zeros_when_every_read_is_a_chimera(capsys):
    edit_dc, paired_regions_dc, fastq_ids = _editing_per_library_inputs(desired=False)
    with warnings.catch_warnings():  # an unguarded 0/0 divide would be a RuntimeWarning (or ZeroDivisionError)
        warnings.simplefilter("error", RuntimeWarning)
        out = fastq.editing_per_library(edit_dc=edit_dc, paired_regions_dc=paired_regions_dc, fastq_ids=fastq_ids)

    assert "p1.csv has 0 desired epeg-ngRNA counts" in capsys.readouterr().out
    assert out["library_count+1"].tolist() == [1, 1]  # pseudocount only; no ZeroDivisionError
    assert out["library_fraction+1"].tolist() == pytest.approx([0.5, 0.5])


# --------------------------------------------------------------------------- #
# signatures_per_sample()
# --------------------------------------------------------------------------- #
@pytest.fixture
def sig_ref():
    """3 library members, 2 of which install the same edit & so share a Signature."""
    return pd.DataFrame({'ID': ['A1', 'A2', 'B1'],
                         'Signature': ['sig(A)', 'sig(A)', 'sig(B)'],
                         'Edit': ['A', 'A', 'B']})


@pytest.fixture
def sig_counts():
    """1 row per sample per library member, as count_signatures_dir() writes it.

    s1 was given A1, s2 A2 (which reads out of A1's class) & s3 no pegRNA at all.
    """
    percents = {
        's1': {'A1': 40.0, 'A2': 0.0, 'B1': 0.5, 'A1 indels': 2.0, 'A1 non-indels': 1.0,
               'B1 indels': 0.0, 'B1 non-indels': 0.0, 'WT': 50.0, 'Not WT': 6.5},
        's2': {'A1': 30.0, 'A2': 0.0, 'B1': 0.25, 'A1 indels': 1.0, 'A1 non-indels': 0.5,
               'B1 indels': 0.0, 'B1 non-indels': 0.0, 'WT': 60.0, 'Not WT': 8.25},
        's3': {'A1': 0.1, 'A2': 0.0, 'B1': 0.2, 'A1 indels': 0.05, 'A1 non-indels': 0.0,
               'B1 indels': 0.0, 'B1 non-indels': 0.0, 'WT': 90.0, 'Not WT': 9.65},
    }
    given = {'s1': 'e1', 's2': 'e2', 's3': None}
    return pd.DataFrame([
        {'fastq_file': sample, 'Tranduce ID': given[sample], 'Replicate': 1,
         'reads_processed': 1000, 'ID': id, 'percent': percent, 'count': percent * 10}
        for sample, row in percents.items() for id, percent in row.items()
    ])


def _per_sample(counts, ref, **kwargs):
    kwargs.setdefault('intended', 'Tranduce ID')
    kwargs.setdefault('intended_map', {'e1': 'A1', 'e2': 'A2'})
    kwargs.setdefault('show', False)
    return fastq.signatures_per_sample(df_counts=counts, df_ref=ref, **kwargs).set_index('fastq_file')


def test_signatures_per_sample_reads_each_sample_off_its_own_pegRNA(sig_counts, sig_ref):
    out = _per_sample(sig_counts, sig_ref)
    assert list(out.index) == ['s1', 's2', 's3']
    assert out.loc['s1', 'Precise edit %'] == 40.0
    assert out.loc['s1', 'Cut site indels %'] == 2.0
    assert out.loc['s1', 'Cut site non-indels %'] == 1.0
    assert out.loc['s1', 'Cut site outcomes %'] == 3.0
    assert out.loc['s1', 'Edited %'] == 43.0
    assert out.loc['s1', 'WT %'] == 50.0 and out.loc['s1', 'Not WT %'] == 6.5


def test_a_shared_signature_is_read_out_of_the_class_that_holds_it(sig_counts, sig_ref):
    """A2's own rows are 0 because count_signatures() counts those reads under A1."""
    out = _per_sample(sig_counts, sig_ref)
    assert out.loc['s2', 'Intended ID'] == 'A2'
    assert out.loc['s2', 'Signature class'] == 'A1'
    assert out.loc['s2', 'Precise edit %'] == 30.0   # not the 0.0 on A2's own row
    assert out.loc['s1', 'Signature class'] == 'A1'  # & a member that shares with nobody is itself


def test_shared_signatures_are_reported(sig_counts, sig_ref, capsys):
    _per_sample(sig_counts, sig_ref, show=True)
    out = capsys.readouterr().out
    assert "{'A2': 'A1'}" in out and '3 sample(s); 1 read as background' in out


def test_a_sample_with_no_pegRNA_reads_the_background(sig_counts, sig_ref):
    """There is no signature to read, so the row holds the floor under every sample instead."""
    out = _per_sample(sig_counts, sig_ref)
    assert pd.isna(out.loc['s3', 'Intended ID'])
    assert out.loc['s3', 'Metric basis'] == 'background (any library edit)'
    assert out.loc['s3', 'Any library edit %'] == pytest.approx(0.3)  # A1 + A2 + B1
    assert out.loc['s3', 'Precise edit %'] == pytest.approx(0.3)
    assert out.loc['s3', 'Cut site indels %'] == 0.0   # not A1's 0.05; it is not this sample's
    assert out.loc['s3', 'Edited %'] == pytest.approx(0.3)
    assert set(out.loc[['s1', 's2'], 'Metric basis']) == {'intended pegRNA signature'}


def test_any_library_edit_counts_every_member(sig_counts, sig_ref):
    out = _per_sample(sig_counts, sig_ref)
    assert out.loc['s1', 'Any library edit %'] == pytest.approx(40.5)


def test_keys_default_to_what_holds_one_value_for_the_sample(sig_counts, sig_ref):
    out = _per_sample(sig_counts, sig_ref)
    assert {'Tranduce ID', 'Replicate', 'reads_processed'} <= set(out.columns)
    assert 'ID' not in out.columns and 'percent' not in out.columns and 'count' not in out.columns


def test_keys_can_be_named(sig_counts, sig_ref):
    out = _per_sample(sig_counts, sig_ref, keys=['fastq_file', 'Replicate'])
    assert 'reads_processed' not in out.columns
    assert out.loc['s1', 'Precise edit %'] == 40.0


def test_an_intended_column_can_already_hold_library_ids(sig_counts, sig_ref):
    sig_counts['Given'] = sig_counts['Tranduce ID'].map({'e1': 'A1', 'e2': 'A2'})
    out = _per_sample(sig_counts, sig_ref, intended='Given', intended_map=None)
    assert out.loc['s2', 'Signature class'] == 'A1'


def test_a_member_counted_but_never_seen_reads_zero(sig_counts, sig_ref):
    """A class with no row at all is 0 reads, not a missing measurement."""
    out = _per_sample(sig_counts[sig_counts['ID'] != 'B1'], sig_ref,
                      intended_map={'e1': 'A1', 'e2': 'B1'})
    assert out.loc['s2', 'Precise edit %'] == 0.0


@pytest.mark.parametrize('kwargs, match', [
    (dict(intended='Nope'), 'Missing intended column'),
    (dict(sample_col='Nope'), 'Missing sample_col column'),
    (dict(keys=['Nope']), r'Missing keys column\(s\)'),
    (dict(intended_map={'e1': 'ZZ', 'e2': 'A2'}), r"Intended ID\(s\) not in df_ref: \['ZZ'\]"),
])
def test_signatures_per_sample_checks_its_input(sig_counts, sig_ref, kwargs, match):
    with pytest.raises(Exception, match=match):
        _per_sample(sig_counts, sig_ref, **kwargs)


def test_signatures_per_sample_reads_file_paths(sig_counts, sig_ref, tmp_path):
    counts, ref = tmp_path / 'counts.csv', tmp_path / 'ref.csv'
    sig_counts.to_csv(counts, index=False)
    sig_ref.to_csv(ref, index=False)
    out = _per_sample(str(counts), str(ref))
    assert out.loc['s1', 'Precise edit %'] == 40.0


# =========================================================================== #
# count_signatures(): Phred thresholds, per-event quality & the position profile
# =========================================================================== #
# A read is classified by an exact match of its WHOLE Signature, so 1 base the
# instrument is unsure of is enough to hold it out of both 'WT' & its edit. These
# cover scoring the same alignment again with those events dropped.

def _q(length, low=None):
    """Phred+33 string of Q40, with {index: phred} overridden."""
    quals = [40] * length
    for i, phred in (low or {}).items():
        quals[int(i)] = phred
    return ''.join(chr(phred + 33) for phred in quals)


def _cs_write_fastq_q(path, reads):
    """reads: {name: (sequence, quality string)}"""
    with open(path, "w") as f:
        for name, (seq, qual) in reads.items():
            f.write(f"@{name}\n{seq}\n+\n{qual}\n")


def _cs_run_q(tmp_path, df_ref, reads, **kw):
    fq_dir = tmp_path / "fq"
    fq_dir.mkdir(exist_ok=True)
    _cs_write_fastq_q(fq_dir / "s1.fastq", reads)
    out_dir = tmp_path / "out"
    fastq.count_signatures(df_ref=df_ref, signature_col='Signature', id_col='ID', edit_col='Edit',
                           fastq_dir=str(fq_dir), out_dir=str(out_dir), out_file='c.csv',
                           sequence=CS_REGION, fastq_col='fastq', **kw)
    return _cs_signature(out_dir), out_dir


_FAR = 60                                             # far from both nicks (9 & 45), so not a cut site outcome
_FAR_ALT = "A" if CS_REGION[_FAR] != "A" else "C"
_INTENDED = CS_REGION[:22] + "C" + CS_REGION[23:]     # the library's A>C SNV at region index 22


def test_signature_event_quals_scores_each_event_on_its_own_bases():
    from Bio.Align import PairwiseAligner
    from edms.bio.fastq import _signature_event_quals
    from edms.bio.signature import signature_from_alignment

    read = _INTENDED[:_FAR] + _FAR_ALT + _INTENDED[_FAR + 1:]
    aligner = PairwiseAligner()
    aligner.mode = 'global'
    alignment = aligner.align(Seq(CS_REGION), Seq(read))[0]
    signature = signature_from_alignment(alignment=alignment, ref_seq=CS_REGION, query_seq=read)

    quals = [40] * len(read)
    quals[_FAR] = 9
    snv_quals, indel_quals = _signature_event_quals(signature=signature, alignment=alignment, read_quals=quals)

    assert indel_quals == []
    by_pos = dict(zip([snv.pos for snv in signature.snvs], snv_quals))
    assert by_pos[22] == 40                            # the intended edit is called well
    assert by_pos[_FAR] == 9                           # only the far base is not


def test_filter_signature_by_phred_drops_only_the_events_below_it():
    from edms.bio.fastq import _filter_signature_by_phred
    from edms.bio.signature import SNV, Indel, Signature

    signature = Signature(snvs=(SNV(pos=5, ref='A', alt='T'), SNV(pos=9, ref='C', alt='G')),
                          indels=(Indel(pos=20, ins='', dellen=2),))
    kept = _filter_signature_by_phred(signature, snv_quals=[40, 9], indel_quals=[38], min_phred=20)
    assert [snv.pos for snv in kept.snvs] == [5]
    assert len(kept.indels) == 1

    assert _filter_signature_by_phred(signature, [40, 9], [38], 0) == signature      # 0 keeps everything
    nan_kept = _filter_signature_by_phred(signature, [float('nan'), 9], [38], 20)
    assert [snv.pos for snv in nan_kept.snvs] == [5]                                 # nan is unfilterable, so kept


def test_a_low_quality_base_no_longer_hides_an_edit(tmp_path):
    reads = {"edit_plus_bad_base": (_INTENDED[:_FAR] + _FAR_ALT + _INTENDED[_FAR + 1:],
                                    _q(len(CS_REGION), {_FAR: 9}))}
    out, _ = _cs_run_q(tmp_path, _cs_library(), reads)
    assert out["ID"].tolist() == ["Not WT"]            # unfiltered: the extra base hides the edit
    assert out["ID_Q20"].tolist() == ["p1"]            # Q20: the Q9 base is read as reference
    assert out["Edit_Q20"].tolist() == ["E1"]
    assert out["ID_Q10"].tolist() == ["p1"]
    assert out["Signature_SNV_Phred"].tolist()[0].count('9') >= 1


def test_a_low_quality_base_no_longer_hides_WT(tmp_path):
    reads = {"wt_plus_bad_base": (CS_REGION[:_FAR] + _FAR_ALT + CS_REGION[_FAR + 1:],
                                  _q(len(CS_REGION), {_FAR: 9}))}
    out, _ = _cs_run_q(tmp_path, _cs_library(), reads)
    assert out["ID"].tolist() == ["Not WT"]
    assert out["ID_Q20"].tolist() == ["WT"]


def test_a_well_called_difference_survives_every_threshold(tmp_path):
    reads = {"wt_plus_good_base": (CS_REGION[:_FAR] + _FAR_ALT + CS_REGION[_FAR + 1:],
                                   _q(len(CS_REGION)))}
    out, _ = _cs_run_q(tmp_path, _cs_library(), reads)
    assert out["ID"].tolist() == ["Not WT"]
    for q in (10, 20, 30):
        assert out[f"ID_Q{q}"].tolist() == ["Not WT"]  # Q40 base, so no threshold drops it


def test_a_clean_read_is_unchanged_by_every_threshold(tmp_path):
    reads = {"wt": (CS_REGION, _q(len(CS_REGION))),
             "intended": (_INTENDED, _q(len(CS_REGION)))}
    out, _ = _cs_run_q(tmp_path, _cs_library(), reads)
    assert out["ID"].tolist() == ["WT", "p1"]
    for q in (10, 20, 30):
        assert out[f"ID_Q{q}"].tolist() == ["WT", "p1"]


def test_a_count_file_is_written_for_each_threshold(tmp_path):
    reads = {"edit_plus_bad_base": (_INTENDED[:_FAR] + _FAR_ALT + _INTENDED[_FAR + 1:],
                                    _q(len(CS_REGION), {_FAR: 9}))}
    _, out_dir = _cs_run_q(tmp_path, _cs_library(), reads, min_phred=(0, 20))

    assert (out_dir / "c.csv").exists() and (out_dir / "c_aggregate.csv").exists()    # 0 keeps the plain name
    assert (out_dir / "c_Q20.csv").exists() and (out_dir / "c_Q20_aggregate.csv").exists()
    assert not (out_dir / "c_Q0.csv").exists()

    unfiltered = pd.read_csv(out_dir / "c.csv")
    filtered = pd.read_csv(out_dir / "c_Q20.csv")
    assert dict(zip(unfiltered["ID"], unfiltered["count"]))["p1"] == 0
    assert dict(zip(filtered["ID"], filtered["count"]))["p1"] == 1
    assert (filtered["min_phred"] == 20).all()


def test_a_single_threshold_can_be_given_as_an_int(tmp_path):
    reads = {"wt": (CS_REGION, _q(len(CS_REGION)))}
    _, out_dir = _cs_run_q(tmp_path, _cs_library(), reads, min_phred=20)
    assert (out_dir / "c_Q20.csv").exists()
    assert (out_dir / "c.csv").exists()               # 0 is always scored, even when it was not asked for


def test_thresholds_can_be_turned_off(tmp_path):
    reads = {"wt": (CS_REGION, _q(len(CS_REGION)))}
    out, out_dir = _cs_run_q(tmp_path, _cs_library(), reads, min_phred=0)
    assert [c for c in out.columns if '_Q' in c] == []
    assert not any(p.name.startswith("c_Q") for p in out_dir.glob("c_Q*.csv"))


def test_the_position_profile_records_the_column_the_run_disagrees_on(tmp_path):
    bad = (CS_REGION[:_FAR] + _FAR_ALT + CS_REGION[_FAR + 1:], _q(len(CS_REGION), {_FAR: 9}))
    reads = {f"r{i}": bad for i in range(4)}
    _, out_dir = _cs_run_q(tmp_path, _cs_library(), reads)

    profile = pd.read_csv(next((out_dir / ".count_signature").glob("*_position_profile.csv")))
    row = profile[profile["position"] == _FAR].iloc[0]
    assert row["count"] == 4 and row["percent"] == 100.0
    assert row["ref_base"] == CS_REGION[_FAR]
    assert profile["position"].tolist() == [_FAR]      # nothing else disagrees


def test_the_position_profile_can_be_turned_off(tmp_path):
    reads = {"wt": (CS_REGION, _q(len(CS_REGION)))}
    _, out_dir = _cs_run_q(tmp_path, _cs_library(), reads, position_profile=False)
    assert list((out_dir / ".count_signature").glob("*_position_profile.csv")) == []


def test_count_signatures_dir_recounts_at_each_threshold(tmp_path):
    reads = {"edit_plus_bad_base": (_INTENDED[:_FAR] + _FAR_ALT + _INTENDED[_FAR + 1:],
                                    _q(len(CS_REGION), {_FAR: 9})),
             "wt": (CS_REGION, _q(len(CS_REGION)))}
    lib = _cs_library()
    _, out_dir = _cs_run_q(tmp_path, lib, reads, min_phred=(0, 20))

    resumed_dir = tmp_path / "resumed"
    fastq.count_signatures_dir(df_ref=lib, signature_col='Signature', id_col='ID', edit_col='Edit',
                               signature_dir=str(out_dir / "Signature"), out_dir=str(resumed_dir),
                               out_file='c.csv', fastq_suf='.fastq', min_phred=(0, 20))

    assert dict(zip(*pd.read_csv(resumed_dir / "c.csv")[["ID", "count"]].values.T))["p1"] == 0
    assert dict(zip(*pd.read_csv(resumed_dir / "c_Q20.csv")[["ID", "count"]].values.T))["p1"] == 1


def test_count_signatures_dir_warns_when_a_threshold_was_never_scored(tmp_path, capsys):
    reads = {"wt": (CS_REGION, _q(len(CS_REGION)))}
    lib = _cs_library()
    _, out_dir = _cs_run_q(tmp_path, lib, reads, min_phred=0)      # no _Q columns written

    resumed_dir = tmp_path / "resumed"
    fastq.count_signatures_dir(df_ref=lib, signature_col='Signature', id_col='ID', edit_col='Edit',
                               signature_dir=str(out_dir / "Signature"), out_dir=str(resumed_dir),
                               out_file='c.csv', fastq_suf='.fastq', min_phred=(0, 20))

    assert "Phred threshold(s) [20]" in capsys.readouterr().out
    assert not (resumed_dir / "c_Q20.csv").exists()
    assert (resumed_dir / "c.csv").exists()                        # the unfiltered counts still land


# =========================================================================== #
# count_signatures(): resume a run that was killed part way through
# =========================================================================== #
CS_EDITED = CS_REGION[:22] + "C" + CS_REGION[23:]
CS_INS = CS_REGION[:30] + "TT" + CS_REGION[30:]


def _cs_resume_reads(n_wt=5, n_edit=4, n_ins=3):
    reads = {}
    for i in range(n_wt):
        reads[f"wt{i}"] = CS_REGION
    for i in range(n_edit):
        reads[f"ed{i}"] = CS_EDITED
    for i in range(n_ins):
        reads[f"in{i}"] = CS_INS
    return reads


def _cs_kill_after(n):
    """Make signature_from_alignment() raise once it has been called n times, as a time or memory
    limit would, and give back a callable that puts it straight."""
    real = fastq.signature_from_alignment
    calls = {"n": 0}

    def killed(*args, **kwargs):
        calls["n"] += 1
        if calls["n"] > n:
            raise MemoryError("simulated kill")
        return real(*args, **kwargs)

    fastq.signature_from_alignment = killed
    return lambda: setattr(fastq, "signature_from_alignment", real)


def _cs_outputs(out_dir):
    return {fn: io.get(pt=os.path.join(str(out_dir), fn))
            for fn in sorted(os.listdir(str(out_dir))) if fn.endswith('.csv')}


def test_a_checkpoint_holds_every_column_the_finished_file_does(tmp_path):
    lib = _cs_library()
    restore = _cs_kill_after(6)
    try:
        with pytest.raises(MemoryError):
            _cs_run(tmp_path, lib, _cs_resume_reads(), sequence=CS_REGION, chunk=4, min_phred=(0, 20))
    finally:
        restore()
    parts = fastq.signature_parts(out_dir=str(tmp_path / "out"), fastq_name="s1")
    assert len(parts) > 0, "a killed run left no block"
    df_part = io.get(pt=parts[0])
    for col in ['Read_i', 'Signature', 'ID', 'Edit', 'Exact_match',
                'Signature_SNV_Phred', 'Signature_Indel_Phred', 'ID_Q20', 'Edit_Q20', 'Exact_match_Q20']:
        assert col in df_part.columns, f"{col} is not in the checkpoint, so it cannot be resumed from"


def test_a_checkpoint_is_not_counted_as_a_finished_file(tmp_path):
    lib = _cs_library()
    restore = _cs_kill_after(6)
    try:
        with pytest.raises(MemoryError):
            _cs_run(tmp_path, lib, _cs_resume_reads(), sequence=CS_REGION, chunk=4)
    finally:
        restore()
    # The part directory sits inside Signature/, where a reader must not mistake it for a sample
    assert fastq.signature_files(str(tmp_path / "out" / "Signature")) == []
    assert fastq.signature_done(out_dir=str(tmp_path / "out"), fastq_name="s1") is None


def test_a_resumed_run_matches_an_uninterrupted_one(tmp_path):
    reads = _cs_resume_reads()
    kw = dict(sequence=CS_REGION, chunk=4, min_phred=(0, 20), fastq_suf='.fastq')

    whole = _cs_run(tmp_path / "whole", _cs_library(), reads, **kw)

    restore = _cs_kill_after(9)                       # dies at read 10 of 12, after 2 checkpoints
    try:
        with pytest.raises(MemoryError):
            _cs_run(tmp_path / "killed", _cs_library(), reads, **kw)
    finally:
        restore()
    assert fastq.signature_parts(out_dir=str(tmp_path / "killed" / "out"), fastq_name="s1") != []

    # the resubmit: the fastq file is still in fastq_dir, so count_signatures() is called again as it was
    fq_dir = tmp_path / "killed" / "fq"
    out_dir = tmp_path / "killed" / "out"
    fastq.count_signatures(df_ref=_cs_library(), signature_col='Signature', id_col='ID', edit_col='Edit',
                           fastq_dir=str(fq_dir), out_dir=str(out_dir), out_file='c.csv', **kw)
    resumed = _cs_signature(out_dir)

    assert list(resumed.columns) == list(whole.columns)
    assert resumed.equals(whole), "the resumed per-read table is not the uninterrupted one"
    for fn, df in _cs_outputs(tmp_path / "whole" / "out").items():
        assert df.equals(_cs_outputs(out_dir)[fn]), f"{fn} differs after a resume"


def test_a_resumed_run_counts_the_samples_it_did_not_align(tmp_path):
    """The killed run finished s1 & moved it to processed/, so the resubmit never sees that fastq
    file. Its reads still have to reach the counts."""
    kw = dict(sequence=CS_REGION, chunk=4, min_phred=(0, 20), fastq_suf='.fastq')
    fq_dir = tmp_path / "fq"
    fq_dir.mkdir(parents=True)
    _cs_write_fastq(fq_dir / "s1.fastq", _cs_resume_reads(5, 4, 3))
    _cs_write_fastq(fq_dir / "s2.fastq", _cs_resume_reads(4, 2, 1))
    out_dir = tmp_path / "out"

    restore = _cs_kill_after(17)                      # 12 reads of s1, then dies inside s2
    try:
        with pytest.raises(MemoryError):
            fastq.count_signatures(df_ref=_cs_library(), signature_col='Signature', id_col='ID',
                                   edit_col='Edit', fastq_dir=str(fq_dir), out_dir=str(out_dir),
                                   out_file='c.csv', **kw)
    finally:
        restore()
    assert "s1.fastq" not in os.listdir(fq_dir), "s1 was finished, so it should have been moved"
    assert "s2.fastq" in os.listdir(fq_dir)

    fastq.count_signatures(df_ref=_cs_library(), signature_col='Signature', id_col='ID', edit_col='Edit',
                           fastq_dir=str(fq_dir), out_dir=str(out_dir), out_file='c.csv', **kw)

    counts = io.get(pt=os.path.join(str(out_dir), 'c.csv'))
    assert sorted(counts['fastq_file'].dropna().unique()) == ['s1.fastq', 's2.fastq']
    assert counts['count'].sum() == 12 + 7, "the resubmit did not count every read that was sequenced"
    # & the read totals of the sample it did not align survive the kill, via the progress stats file
    s1 = counts[counts['fastq_file'] == 's1.fastq']
    assert set(s1['reads_total']) == {12}
    assert set(s1['reads_processed']) == {12}


def test_resume_false_aligns_the_whole_fastq_again(tmp_path):
    reads = _cs_resume_reads()
    kw = dict(sequence=CS_REGION, chunk=4, fastq_suf='.fastq')
    restore = _cs_kill_after(9)
    try:
        with pytest.raises(MemoryError):
            _cs_run(tmp_path, _cs_library(), reads, **kw)
    finally:
        restore()
    out_dir = tmp_path / "out"
    assert fastq.signature_parts(out_dir=str(out_dir), fastq_name="s1") != []

    calls = {"n": 0}
    real = fastq.signature_from_alignment

    def counted(*args, **kwargs):
        calls["n"] += 1
        return real(*args, **kwargs)
    fastq.signature_from_alignment = counted
    try:
        fastq.count_signatures(df_ref=_cs_library(), signature_col='Signature', id_col='ID', edit_col='Edit',
                               fastq_dir=str(tmp_path / "fq"), out_dir=str(out_dir), out_file='c.csv',
                               resume=False, **kw)
    finally:
        fastq.signature_from_alignment = real
    assert calls["n"] == len(reads), "resume=False should align every read again"


def test_a_block_whose_columns_do_not_match_is_not_joined_on(tmp_path):
    """A block written before the per-threshold columns were in it cannot be joined onto the rest
    without leaving those columns empty for its reads, so the fastq file is aligned from the start."""
    reads = _cs_resume_reads()
    kw = dict(sequence=CS_REGION, chunk=4, min_phred=(0, 20), fastq_suf='.fastq')
    restore = _cs_kill_after(9)
    try:
        with pytest.raises(MemoryError):
            _cs_run(tmp_path, _cs_library(), reads, **kw)
    finally:
        restore()
    parts = fastq.signature_parts(out_dir=str(tmp_path / "out"), fastq_name="s1")
    assert len(parts) == 2
    df_part = io.get(pt=parts[0])
    io.save(obj=df_part.drop(columns=['ID_Q20', 'Edit_Q20', 'Exact_match_Q20']), file=parts[0])

    fastq.count_signatures(df_ref=_cs_library(), signature_col='Signature', id_col='ID', edit_col='Edit',
                           fastq_dir=str(tmp_path / "fq"), out_dir=str(tmp_path / "out"),
                           out_file='c.csv', **kw)
    done = _cs_signature(tmp_path / "out")
    assert len(done) == len(reads)
    for col in ['ID_Q20', 'Edit_Q20', 'Exact_match_Q20']:
        assert col in done.columns and done[col].notna().all(), \
            f"{col} is empty for the reads of the block that was dropped"


def test_a_finished_signature_file_is_never_half_written(tmp_path):
    """_save_signature() builds the file in the part directory & moves it into place, so a reader
    that takes a file in Signature/ as proof the fastq is done is never handed a truncated one."""
    lib = _cs_library()
    seen = {}
    real_replace = os.replace

    def watched(src, dst):
        seen['dst_existed_before'] = os.path.exists(dst)
        seen['src_in_part'] = fastq.SIGNATURE_PART_DIR in src
        return real_replace(src, dst)
    os.replace = watched
    try:
        _cs_run(tmp_path, lib, {"wt": CS_REGION}, sequence=CS_REGION)
    finally:
        os.replace = real_replace
    assert seen['src_in_part'], "the finished file was not built in the part directory"
    assert seen['dst_existed_before'] is False


# =========================================================================== #
# count_signatures(): read, align & write a block of reads at a time
# =========================================================================== #
def _cs_chunk_reads(n=23):
    """A spread of outcomes, in a count that is not a round number."""
    reads = {}
    for i in range(n):
        if i % 5 == 0:
            reads[f"r{i}"] = CS_EDITED
        elif i % 7 == 0:
            reads[f"r{i}"] = CS_INS
        else:
            reads[f"r{i}"] = CS_REGION
    return reads


@pytest.mark.parametrize("chunk", [1, 2, 5, 7, 23, 24, 100])
def test_any_block_size_gives_the_same_answer(tmp_path, chunk):
    """The block size is a memory knob & nothing else: it must not reach the result, including
    where it does not divide the number of reads evenly."""
    reads = _cs_chunk_reads()
    kw = dict(sequence=CS_REGION, min_phred=(0, 20), fastq_suf='.fastq')

    whole = _cs_run(tmp_path / "whole", _cs_library(), reads, chunk=10_000, **kw)
    blocks = _cs_run(tmp_path / f"c{chunk}", _cs_library(), reads, chunk=chunk, **kw)

    assert list(blocks.columns) == list(whole.columns)
    assert blocks.equals(whole), f"chunk={chunk} changed the per-read table"
    for fn, df in _cs_outputs(tmp_path / "whole" / "out").items():
        assert df.equals(_cs_outputs(tmp_path / f"c{chunk}" / "out")[fn]), f"chunk={chunk} changed {fn}"


def test_the_blocks_are_cleared_once_they_are_joined(tmp_path):
    _cs_run(tmp_path, _cs_library(), _cs_chunk_reads(), sequence=CS_REGION, chunk=5)
    assert fastq.signature_parts(out_dir=str(tmp_path / "out"), fastq_name="s1") == []
    assert _cs_sig_names(tmp_path / "out" / "Signature") == ["s1.parquet"]


def test_a_kill_leaves_one_block_per_finished_chunk(tmp_path):
    restore = _cs_kill_after(11)                      # 2 whole blocks of 5, then dies in the 3rd
    try:
        with pytest.raises(MemoryError):
            _cs_run(tmp_path, _cs_library(), _cs_chunk_reads(), sequence=CS_REGION, chunk=5)
    finally:
        restore()
    parts = fastq.signature_parts(out_dir=str(tmp_path / "out"), fastq_name="s1")
    assert len(parts) == 2, "a block should be on disk for each chunk that finished"
    assert [os.path.basename(pt) for pt in parts] == ["s1.000000.parquet", "s1.000001.parquet"]
    assert sum(len(io.get(pt=pt)) for pt in parts) == 10
    # the reads of the block that did not finish are not in any of them, so none is counted twice
    assert io.get(pt=parts[0])['Read_i'].tolist() == [0, 1, 2, 3, 4]
    assert io.get(pt=parts[1])['Read_i'].tolist() == [5, 6, 7, 8, 9]


def test_a_resume_picks_up_at_the_next_block(tmp_path):
    reads = _cs_chunk_reads()
    kw = dict(sequence=CS_REGION, chunk=5, min_phred=(0, 20), fastq_suf='.fastq')
    whole = _cs_run(tmp_path / "whole", _cs_library(), reads, **kw)

    restore = _cs_kill_after(11)
    try:
        with pytest.raises(MemoryError):
            _cs_run(tmp_path / "killed", _cs_library(), reads, **kw)
    finally:
        restore()

    calls = {"n": 0}
    real = fastq.signature_from_alignment

    def counted(*args, **kwargs):
        calls["n"] += 1
        return real(*args, **kwargs)
    fastq.signature_from_alignment = counted
    try:
        fastq.count_signatures(df_ref=_cs_library(), signature_col='Signature', id_col='ID',
                               edit_col='Edit', fastq_dir=str(tmp_path / "killed" / "fq"),
                               out_dir=str(tmp_path / "killed" / "out"), out_file='c.csv', **kw)
    finally:
        fastq.signature_from_alignment = real

    assert calls["n"] == len(reads) - 10, "the 2 finished blocks should not have been aligned again"
    resumed = _cs_signature(tmp_path / "killed" / "out")
    assert resumed.equals(whole), "resuming at a block boundary changed the per-read table"
    for fn, df in _cs_outputs(tmp_path / "whole" / "out").items():
        assert df.equals(_cs_outputs(tmp_path / "killed" / "out")[fn]), f"{fn} differs after a resume"


def test_a_block_with_a_gap_before_it_is_not_used(tmp_path):
    """Blocks say which reads are already done by their number, so a missing one means the blocks
    after it are not the start of the file & cannot be counted towards the resume point."""
    restore = _cs_kill_after(16)                      # 3 whole blocks of 5
    try:
        with pytest.raises(MemoryError):
            _cs_run(tmp_path, _cs_library(), _cs_chunk_reads(), sequence=CS_REGION, chunk=5)
    finally:
        restore()
    parts = fastq.signature_parts(out_dir=str(tmp_path / "out"), fastq_name="s1")
    assert len(parts) == 3
    os.remove(parts[1])                               # lose the middle block
    kept = fastq.signature_parts(out_dir=str(tmp_path / "out"), fastq_name="s1")
    assert len(kept) == 1, "only the unbroken run of blocks from 0 may be used"


def test_chunk_has_to_be_a_positive_integer(tmp_path):
    with pytest.raises(ValueError, match="chunk="):
        _cs_run(tmp_path, _cs_library(), {"wt": CS_REGION}, sequence=CS_REGION, chunk=0)


# =========================================================================== #
# count_signatures(): write the finished Signature file straight from the blocks
# =========================================================================== #
def test_the_finished_file_is_written_without_holding_the_table(tmp_path):
    """The blocks are read, written & let go of one at a time, so no step holds the whole table."""
    sizes = []
    real = fastq._read_signature_columns

    import pyarrow.parquet as pq
    real_write = pq.ParquetWriter.write_table

    def watched(self, table, *a, **k):
        sizes.append(table.num_rows)
        return real_write(self, table, *a, **k)
    pq.ParquetWriter.write_table = watched
    try:
        _cs_run(tmp_path, _cs_library(), _cs_chunk_reads(23), sequence=CS_REGION, chunk=5)
    finally:
        pq.ParquetWriter.write_table = real_write
    # every write is a block: the blocks going out (5,5,5,5,3), then the same again as they are
    # streamed into the finished file. What matters is that no single write carried the lot.
    assert max(sizes) <= 5, f"the whole table went out in one write: {sizes}"
    assert sizes[-5:] == [5, 5, 5, 5, 3], f"the finished file should be written a block at a time, got {sizes}"
    assert sum(sizes[-5:]) == 23


def test_a_streamed_file_reads_back_the_same_whatever_the_block_size(tmp_path):
    reads = _cs_chunk_reads(23)
    kw = dict(sequence=CS_REGION, min_phred=(0, 20), fastq_suf='.fastq')
    whole = _cs_run(tmp_path / "whole", _cs_library(), reads, chunk=10_000, **kw)
    blocks = _cs_run(tmp_path / "blocks", _cs_library(), reads, chunk=3, **kw)
    assert list(blocks.columns) == list(whole.columns)
    assert blocks.dtypes.astype(str).to_dict() == whole.dtypes.astype(str).to_dict()
    assert blocks.equals(whole)


@pytest.mark.parametrize("suf", ['.parquet', '.csv', '.csv.gz'])
def test_every_format_is_streamed_from_its_blocks(tmp_path, suf):
    reads = _cs_chunk_reads(23)
    kw = dict(sequence=CS_REGION, min_phred=(0, 20), fastq_suf='.fastq')
    whole = _cs_run(tmp_path / "whole", _cs_library(), reads, chunk=10_000, signature_suf=suf, **kw)
    blocks = _cs_run(tmp_path / "blocks", _cs_library(), reads, chunk=4, signature_suf=suf, **kw)
    assert len(blocks) == len(reads)
    assert list(blocks.columns) == list(whole.columns)
    assert blocks.equals(whole), f"{suf} did not survive being streamed from blocks"
    for fn, df in _cs_outputs(tmp_path / "whole" / "out").items():
        assert df.equals(_cs_outputs(tmp_path / "blocks" / "out")[fn]), f"{suf} changed {fn}"


def test_blocks_whose_schemas_differ_are_still_joined(tmp_path):
    """Blocks are written on their own, so their types can differ honestly: a block of reads that
    all had a region has an int64 Phred column where one holding a read without a region has a
    double, and a block whose column is entirely empty is typed 'null'."""
    pytest.importorskip("pyarrow")
    import pyarrow as pa
    import pyarrow.parquet as pq

    # 5' motif present for the first 4 reads only, so the later block has no region at all
    reads = {f"r{i}": CS_FLANK5 + CS_REGION for i in range(8)}
    fq_dir = tmp_path / "fq"
    fq_dir.mkdir(parents=True)
    _cs_write_fastq(fq_dir / "s1.fastq", reads)
    df_motif5 = pd.DataFrame({"fastq_file": ["s1.fastq"] * 8,
                              "end_i": [len(CS_FLANK5)] * 4 + [-1] * 4})
    out_dir = tmp_path / "out"
    fastq.count_signatures(df_ref=_cs_library(), signature_col='Signature', id_col='ID', edit_col='Edit',
                           fastq_dir=str(fq_dir), out_dir=str(out_dir), out_file='c.csv',
                           sequence=CS_REGION, df_motif5=df_motif5, chunk=4, fastq_suf='.fastq')
    done = _cs_signature(out_dir)
    assert len(done) == 8
    assert done['Signature'].head(4).notna().all()
    assert done['Signature'].tail(4).isna().all(), "the reads with no region should still have rows"


def test_counting_reads_only_the_columns_it_uses(tmp_path):
    """The per-event Phred lists & the alignments are the most expensive columns to hold & the
    counts never touch them, so they are not read back."""
    seen = {}
    real = io.read_parquet

    def watched(pt, columns=None, **kwargs):
        if 'Signature' in (columns or []):
            seen['columns'] = columns
        return real(pt, columns=columns, **kwargs)
    io.read_parquet = watched
    try:
        _cs_run(tmp_path, _cs_library(), _cs_chunk_reads(10), sequence=CS_REGION,
                chunk=5, min_phred=(0, 20))
    finally:
        io.read_parquet = real
    assert 'columns' in seen, "the counts were not read with a column subset"
    for col in ['Signature_SNV_Phred', 'Signature_Indel_Phred', 'Edit_Q20', 'Exact_match_Q20', 'Read_i']:
        assert col not in seen['columns'], f"{col} is not needed for the counts but was read"
    for col in ['Signature', 'ID', 'ID_Q20', 'Read_Phred_min', 'Signature_Phred_max']:
        assert col in seen['columns'], f"{col} is needed for the counts but was not read"


# =========================================================================== #
# count_region() / count_alignments() / perform_alignments()
#
# These pin the behaviour as it stands before the reads were streamed, so that
# the refactor has something to be measured against. 'mismatch' here means a
# reference position the alignment did NOT cover (a gap), not a substitution:
# two equal-length sequences align end to end & record nothing, which is why
# only the deletion read below has any.
# =========================================================================== #
CR_R1 = "ACGTACGTACGTACGTACGT"
CR_R2 = "TTTTCCCCGGGGAAAATTTT"
CR_F5 = "GGCCAATT"
CR_F3 = "AATTGGCC"


def _cr_library():
    return pd.DataFrame({"Align": [CR_R1, CR_R2], "ID": ["a", "b"]})


def _cr_write(fq_dir, reads, flanked=False, name="s1.fastq"):
    """reads: list of sequences, in read order."""
    fq_dir = Path(fq_dir)
    fq_dir.mkdir(parents=True, exist_ok=True)
    with open(fq_dir / name, "w") as f:
        for i, seq in enumerate(reads):
            if flanked:
                seq = CR_F5 + seq + CR_F3
            f.write(f"@r{i}\n{seq}\n+\n{'I' * len(seq)}\n")
    return fq_dir


def _cr_motifs(reads, name="s1.fastq", region_len=20):
    """Both motifs present on every read, at the fixed flank offsets."""
    n = len(reads)
    m5 = pd.DataFrame({"fastq_file": [name] * n, "end_i": [len(CR_F5)] * n})
    m3 = pd.DataFrame({"fastq_file": [name] * n, "start_i": [len(CR_F5) + region_len] * n})
    return m5, m3


def _cr_region(tmp_path, reads, df_motif5=None, df_motif3=None, **kw):
    fq_dir = _cr_write(tmp_path / "fq", reads, flanked=True)
    m5, m3 = _cr_motifs(reads)
    out_dir = tmp_path / "out"
    fastq.count_region(df_ref=_cr_library(), align_col="Align", id_col="ID", fastq_dir=str(fq_dir),
                       df_motif5=df_motif5 if df_motif5 is not None else m5,
                       df_motif3=df_motif3 if df_motif3 is not None else m3,
                       out_dir=str(out_dir), **kw)
    return _cr_table(out_dir), out_dir


def _cr_alignments(tmp_path, reads, **kw):
    fq_dir = _cr_write(tmp_path / "fq", reads)
    out_dir = tmp_path / "out"
    fastq.count_alignments(df_ref=_cr_library(), align_col="Align", id_col="ID",
                           fastq_dir=str(fq_dir), out_dir=str(out_dir), **kw)
    return _cr_table(out_dir), out_dir


def _cr_table(out_dir, name="s1"):
    """The alignment table, read back whatever format it was written in."""
    pt = fastq._align_pt(out_dir=str(out_dir), fastq_name=name)
    assert pt is not None, f"no {name} table in {out_dir}: {sorted(os.listdir(str(out_dir)))}"
    return io.get(pt=pt, literal_eval=True)


def _cr_stats(out_dir, folder):
    pts = [fn for fn in os.listdir(os.path.join(str(out_dir), folder)) if fn.endswith('_stats.csv')]
    assert len(pts) == 1, f"expected 1 stats file, found {pts}"
    return io.get(pt=os.path.join(str(out_dir), folder, pts[0]))


def test_count_region_counts_an_alignment_for_every_read_with_a_region(tmp_path):
    df, out_dir = _cr_region(tmp_path, [CR_R1, CR_R2, CR_R1, CR_R1])
    assert dict(zip(df['Align'], df['alignments'])) == {CR_R1: 3, CR_R2: 1}
    assert {a: list(r) for a, r in zip(df['Align'], df['reads_aligned'])} == {CR_R1: [0, 2, 3], CR_R2: [1]}
    assert list(df['reads_total']) == [4, 4]
    assert list(df['reads_processed']) == [4, 4]
    assert list(df['align_dims']) == [(0, 4), (0, 4)]
    assert list(df['alignments_fraction']) == [0.75, 0.25]
    assert list(df['alignments_percent']) == [75.0, 25.0]


def test_count_region_does_not_align_a_read_whose_motifs_are_missing(tmp_path):
    reads = [CR_R1, CR_R2, CR_R1]
    m5, m3 = _cr_motifs(reads)
    m5.loc[1, 'end_i'] = -1                       # read 1 loses its 5' motif
    m3.loc[1, 'start_i'] = -1
    df, out_dir = _cr_region(tmp_path, reads, df_motif5=m5, df_motif3=m3)
    assert dict(zip(df['Align'], df['alignments'])) == {CR_R1: 2, CR_R2: 0}
    assert {a: list(r) for a, r in zip(df['Align'], df['reads_aligned'])} == {CR_R1: [0, 2], CR_R2: []}
    stats = _cr_stats(out_dir, '.count_region')
    assert list(stats['reads_w_region']) == [2]
    assert list(stats['reads_wo_motif5']) == [1]
    assert list(stats['reads_wo_motif3']) == [1]
    assert list(stats['reads_w_motif_overlap']) == [0]


def test_count_region_records_a_motif_overlap_rather_than_a_region(tmp_path):
    reads = [CR_R1, CR_R2]
    m5, m3 = _cr_motifs(reads)
    m5.loc[0, 'end_i'] = len(CR_F5) + 20          # 5' motif ends after the 3' motif starts
    df, out_dir = _cr_region(tmp_path, reads, df_motif5=m5, df_motif3=m3)
    stats = _cr_stats(out_dir, '.count_region')
    assert list(stats['reads_w_motif_overlap']) == [1]
    assert list(stats['reads_w_region']) == [1]
    assert dict(zip(df['Align'], df['alignments'])) == {CR_R1: 0, CR_R2: 1}


def test_count_region_align_dims_only_aligns_the_window(tmp_path):
    df, out_dir = _cr_region(tmp_path, [CR_R1, CR_R2, CR_R1, CR_R2], align_dims=(1, 3))
    assert dict(zip(df['Align'], df['alignments'])) == {CR_R1: 1, CR_R2: 1}
    assert list(df['reads_total']) == [4, 4]
    assert list(df['reads_processed']) == [2, 2]
    assert list(df['align_dims']) == [(1, 3), (1, 3)]
    # the read index is the position in the window, not in the fastq file
    assert {a: list(r) for a, r in zip(df['Align'], df['reads_aligned'])} == {CR_R1: [1], CR_R2: [0]}


def test_count_alignments_aligns_the_whole_read(tmp_path):
    df, out_dir = _cr_alignments(tmp_path, [CR_R1, CR_R2, CR_R1])
    assert dict(zip(df['Align'], df['alignments'])) == {CR_R1: 2, CR_R2: 1}
    assert {a: list(r) for a, r in zip(df['Align'], df['reads_aligned'])} == {CR_R1: [0, 2], CR_R2: [1]}


def test_count_alignments_skips_an_empty_read_but_still_counts_it(tmp_path):
    df, out_dir = _cr_alignments(tmp_path, [CR_R1, "", CR_R2])
    assert dict(zip(df['Align'], df['alignments'])) == {CR_R1: 1, CR_R2: 1}
    assert {a: list(r) for a, r in zip(df['Align'], df['reads_aligned'])} == {CR_R1: [0], CR_R2: [2]}
    stats = _cr_stats(out_dir, '.count_alignments')
    assert list(stats['reads_total']) == [3]
    assert list(stats['reads_processed']) == [3]
    assert list(stats['reads_empty']) == [1]
    assert list(stats['reads_nonempty']) == [2]
    assert list(stats['reads_aligned']) == [2]


def test_a_read_the_alignment_could_not_cover_records_those_positions(tmp_path):
    """A 4 bp deletion leaves reference positions the alignment did not reach; those are what
    mismatch_pos & mismatch_num hold, & what the per-alignment profile is worked out from."""
    deletion = CR_R1[:8] + CR_R1[12:]
    df, out_dir = _cr_alignments(tmp_path, [CR_R1, CR_R2, deletion, CR_R1])
    by_align = {a: (n, pos, per) for a, n, pos, per in
                zip(df['Align'], df['mismatch_num'], df['mismatch_pos'], df['mismatch_num_per_alignment'])}
    num_a, pos_a, per_a = by_align[CR_R1]
    # a count per position, not 1 entry per read that missed it: the same histogram, bounded by
    # the length of the reference rather than by how many reads went through
    assert pos_a == {1: 1, 2: 1, 3: 1}, f"the uncovered positions changed: {pos_a}"
    assert num_a == 3                              # the total is still a total
    assert per_a == 1.0                            # 3 positions over 3 alignments
    assert by_align[CR_R2] == (0, {}, 0.0)
    profile = df.set_index('Align').loc[CR_R1, 'mismatch_pos_per_alignment']
    assert set(profile) == set(range(1, len(CR_R1) + 1)), "the profile should span the reference"
    assert profile[1] == profile[2] == profile[3] == 1 / 3
    assert profile[4] == 0.0


def test_exact_only_skips_a_read_that_does_not_match_a_reference(tmp_path):
    off = "GGGGGGGGGGGGGGGGGGGG"
    df_exact, _ = _cr_alignments(tmp_path / "exact", [CR_R1, off, CR_R2], exact=True)
    df_any, _ = _cr_alignments(tmp_path / "any", [CR_R1, off, CR_R2])
    assert dict(zip(df_exact['Align'], df_exact['alignments'])) == {CR_R1: 1, CR_R2: 1}
    # without exact, the unmatched read is still given to its best-scoring reference
    assert sum(df_any['alignments']) == 3
    assert 'mismatch_num_per_alignment' not in df_exact.columns, "exact runs skip the mismatch profile"


def test_a_checkpoint_is_written_before_the_run_is_over(tmp_path):
    """align_ckpt saves the table every so many reads, so a killed run leaves something behind."""
    seen = []
    real = fastq.mismatch_alignments

    def watched(*a, **k):
        seen.append(k.get('fastq_name'))
        return real(*a, **k)
    fastq.mismatch_alignments = watched
    try:
        df, out_dir = _cr_alignments(tmp_path, [CR_R1] * 9, align_ckpt=3)
    finally:
        fastq.mismatch_alignments = real
    assert len(seen) >= 3, f"expected checkpoints at 3 & 6 plus the final write, got {len(seen)}"
    assert fastq.align_done(out_dir=str(out_dir), fastq_name="s1")
    assert dict(zip(df['Align'], df['alignments'])) == {CR_R1: 9, CR_R2: 0}


def test_every_fastq_in_the_directory_gets_its_own_table(tmp_path):
    fq_dir = _cr_write(tmp_path / "fq", [CR_R1, CR_R1], name="s1.fastq")
    _cr_write(fq_dir, [CR_R2], name="s2.fastq")
    out_dir = tmp_path / "out"
    fastq.count_alignments(df_ref=_cr_library(), align_col="Align", id_col="ID",
                           fastq_dir=str(fq_dir), out_dir=str(out_dir))
    s1 = _cr_table(out_dir, "s1")
    s2 = _cr_table(out_dir, "s2")
    assert dict(zip(s1['Align'], s1['alignments'])) == {CR_R1: 2, CR_R2: 0}
    assert dict(zip(s2['Align'], s2['alignments'])) == {CR_R1: 0, CR_R2: 1}
    stats = _cr_stats(out_dir, '.count_alignments')
    assert sorted(stats['file']) == ['s1', 's2']


def test_a_gzipped_fastq_gives_the_same_table_as_a_plain_one(tmp_path):
    reads = [CR_R1, CR_R2, CR_R1]
    plain, _ = _cr_alignments(tmp_path / "plain", reads)
    fq_dir = tmp_path / "gz" / "fq"
    _cr_write(fq_dir, reads, name="s1.fastq")
    with open(fq_dir / "s1.fastq", "rb") as src, gzip.open(fq_dir / "s1.fastq.gz", "wb") as dst:
        shutil.copyfileobj(src, dst)
    os.remove(fq_dir / "s1.fastq")
    out_dir = tmp_path / "gz" / "out"
    fastq.count_alignments(df_ref=_cr_library(), align_col="Align", id_col="ID",
                           fastq_dir=str(fq_dir), out_dir=str(out_dir))
    gz = _cr_table(out_dir)
    assert gz.equals(plain)


def test_a_read_missing_only_its_5_motif_is_counted_against_motif5(tmp_path):
    """The branch that catches a missing 5' motif used to test start_i==0 where every other branch
    tests -1, so once exactly 1 motif was missing a missing 5' motif fell through to the 3' count.
    Reading through the shared iterator, which tests -1, counts it where it belongs."""
    reads = [CR_R1, CR_R2, CR_R1]
    m5, m3 = _cr_motifs(reads)
    m5.loc[1, 'end_i'] = -1                       # read 1 loses its 5' motif, & only that
    df, out_dir = _cr_region(tmp_path, reads, df_motif5=m5, df_motif3=m3)
    stats = _cr_stats(out_dir, '.count_region')
    assert list(stats['reads_w_region']) == [2]
    assert list(stats['reads_wo_motif5']) == [1]
    assert list(stats['reads_wo_motif3']) == [0]


def test_the_reads_are_aligned_as_they_are_parsed(tmp_path):
    """The file used to be parsed into a list in full before the 1st alignment ran. If parsing &
    aligning interleave, what is held is a read rather than a sample."""
    events = []
    real_parse = fastq.SeqIO.parse

    def watched_parse(handle, fmt):
        for record in real_parse(handle, fmt):
            events.append('parse')
            yield record
    real_align = fastq.PairwiseAligner.align

    def watched_align(self, *a, **k):
        events.append('align')
        return real_align(self, *a, **k)
    fastq.SeqIO.parse = watched_parse
    fastq.PairwiseAligner.align = watched_align
    try:
        _cr_alignments(tmp_path, [CR_R1] * 6)
    finally:
        fastq.SeqIO.parse = real_parse
        fastq.PairwiseAligner.align = real_align
    assert 'align' in events, "nothing was aligned"
    first_align = events.index('align')
    assert events[:first_align].count('parse') == 1, (
        f"the file was parsed {events[:first_align].count('parse')} reads deep before the 1st "
        f"alignment, so it is still being read into memory first")
    assert events.count('parse') == 6


def test_the_uncovered_position_record_does_not_grow_with_reads(tmp_path):
    """Every read with the same deletion misses the same reference positions. Held as a count per
    position, that record is the size of the reference whatever the depth."""
    deletion = CR_R1[:8] + CR_R1[12:]
    few, _ = _cr_alignments(tmp_path / "few", [deletion] * 4)
    many, _ = _cr_alignments(tmp_path / "many", [deletion] * 40)
    pos_few = few.set_index('Align').loc[CR_R1, 'mismatch_pos']
    pos_many = many.set_index('Align').loc[CR_R1, 'mismatch_pos']
    assert set(pos_few) == set(pos_many), "the positions themselves should not depend on depth"
    assert len(pos_many) <= len(CR_R1), "the record outgrew the reference"
    assert sum(pos_many.values()) == 10 * sum(pos_few.values()), "the counts should scale with depth"
    # and the profile, which is what the counts are actually read from, is unchanged by depth
    assert (few.set_index('Align').loc[CR_R1, 'mismatch_pos_per_alignment']
            == many.set_index('Align').loc[CR_R1, 'mismatch_pos_per_alignment'])


def test_a_fastq_with_no_motif_rows_still_streams(tmp_path):
    """count_alignments has no motifs at all, so it reads whole reads through the same iterator."""
    tally = fastq._read_tally()
    fq_dir = _cr_write(tmp_path / "fq", [CR_R1, "", CR_R2])
    got = list(fastq._iter_fastq_regions(fastq_dir=str(fq_dir), fastq_file="s1.fastq",
                                         tally=tally, empty_as_missing=True))
    assert [seq for seq, _ in got] == [CR_R1, None, CR_R2]
    assert tally['reads'] == 3
    assert tally['processed'] == 3
    assert tally['empty'] == 1
    assert tally['regions'] == 2


# =========================================================================== #
# count_region() / count_alignments(): picking a killed run back up
# =========================================================================== #
def _cr_kill_after(n):
    """Make the aligner raise once it has been called n times, as a time or memory limit would,
    and give back a callable that puts it straight."""
    real = fastq.PairwiseAligner.align
    calls = {"n": 0}

    def killed(self, *a, **k):
        calls["n"] += 1
        if calls["n"] > n:
            raise MemoryError("simulated kill")
        return real(self, *a, **k)

    fastq.PairwiseAligner.align = killed
    return lambda: setattr(fastq.PairwiseAligner, "align", real)


def _cr_run_alignments(fq_dir, out_dir, **kw):
    fastq.count_alignments(df_ref=_cr_library(), align_col="Align", id_col="ID",
                           fastq_dir=str(fq_dir), out_dir=str(out_dir), **kw)


def test_a_killed_run_leaves_a_checkpoint_and_no_finished_table(tmp_path):
    fq_dir = _cr_write(tmp_path / "fq", [CR_R1, CR_R2] * 6)
    out_dir = tmp_path / "out"
    restore = _cr_kill_after(5)
    try:
        with pytest.raises(MemoryError):
            _cr_run_alignments(fq_dir, out_dir, align_ckpt=2, exact=True)
    finally:
        restore()
    assert not fastq.align_done(out_dir=str(out_dir), fastq_name="s1"), \
        "a table in out_dir should mean the pass ran to the end"
    assert fastq._align_part_found(out_dir=str(out_dir), fastq_name="s1") is not None
    part = io.get(pt=fastq._align_part_found(out_dir=str(out_dir), fastq_name="s1"), literal_eval=True)
    for col in ['Align', 'alignments', 'reads_aligned', 'mismatch_num', 'mismatch_pos',
                fastq.ALIGN_UPTO_COL]:
        assert col in part.columns, f"{col} is not in the checkpoint, so it cannot be resumed from"


def test_a_resumed_run_gives_what_an_uninterrupted_one_gives(tmp_path):
    reads = [CR_R1, CR_R2, CR_R1, CR_R1, CR_R2, CR_R1, CR_R2, CR_R1, CR_R1, CR_R2, CR_R1, CR_R2]
    whole_dir = tmp_path / "whole"
    _cr_run_alignments(_cr_write(whole_dir / "fq", reads), whole_dir / "out",
                       align_ckpt=3, exact=True)
    whole = _cr_table(whole_dir / "out")

    killed_dir = tmp_path / "killed"
    fq_dir = _cr_write(killed_dir / "fq", reads)
    out_dir = killed_dir / "out"
    restore = _cr_kill_after(7)
    try:
        with pytest.raises(MemoryError):
            _cr_run_alignments(fq_dir, out_dir, align_ckpt=3, exact=True)
    finally:
        restore()
    _cr_run_alignments(fq_dir, out_dir, align_ckpt=3, exact=True)   # pick it back up
    resumed = _cr_table(out_dir)
    assert resumed.equals(whole), "resuming changed the answer"
    assert fastq._align_part_found(out_dir=str(out_dir), fastq_name="s1") is None, \
        "the checkpoint should be spent once the table is written"


def test_a_resumed_run_does_not_align_the_same_read_twice(tmp_path):
    reads = [CR_R1, CR_R2] * 6
    fq_dir = _cr_write(tmp_path / "fq", reads)
    out_dir = tmp_path / "out"
    restore = _cr_kill_after(7)
    try:
        with pytest.raises(MemoryError):
            _cr_run_alignments(fq_dir, out_dir, align_ckpt=3, exact=True)
    finally:
        restore()
    before = io.get(pt=fastq._align_part_found(out_dir=str(out_dir), fastq_name="s1"),
                    literal_eval=True)
    done = int(before[fastq.ALIGN_UPTO_COL].iloc[0])
    assert 0 < done < len(reads), f"the kill left nothing useful to resume from: {done}"

    aligned = {"n": 0}
    real = fastq.PairwiseAligner.align

    def counted(self, *a, **k):
        aligned["n"] += 1
        return real(self, *a, **k)
    fastq.PairwiseAligner.align = counted
    try:
        _cr_run_alignments(fq_dir, out_dir, align_ckpt=3, exact=True)
    finally:
        fastq.PairwiseAligner.align = real
    assert aligned["n"] == len(reads) - done, (
        f"the second run aligned {aligned['n']} reads; {len(reads) - done} were left")
    resumed = _cr_table(out_dir)
    assert dict(zip(resumed['Align'], resumed['alignments'])) == {CR_R1: 6, CR_R2: 6}
    assert {a: list(r) for a, r in zip(resumed['Align'], resumed['reads_aligned'])} == {
        CR_R1: list(range(0, 12, 2)), CR_R2: list(range(1, 12, 2))}


def test_a_finished_sample_is_skipped_and_keeps_its_stats_row(tmp_path):
    fq_dir = _cr_write(tmp_path / "fq", [CR_R1, CR_R1], name="s1.fastq")
    out_dir = tmp_path / "out"
    _cr_run_alignments(fq_dir, out_dir, exact=True)
    _cr_write(fq_dir, [CR_R2], name="s2.fastq")      # a 2nd sample turns up later

    aligned = {"n": 0}
    real = fastq.PairwiseAligner.align

    def counted(self, *a, **k):
        aligned["n"] += 1
        return real(self, *a, **k)
    fastq.PairwiseAligner.align = counted
    try:
        _cr_run_alignments(fq_dir, out_dir, exact=True)
    finally:
        fastq.PairwiseAligner.align = real
    assert aligned["n"] == 1, f"s1 was aligned again: {aligned['n']} alignments for 1 new read"
    stats = _cr_stats(out_dir, '.count_alignments')
    assert sorted(stats['file']) == ['s1', 's2'], "the skipped sample lost its stats row"
    assert dict(zip(stats['file'], stats['reads_total'])) == {'s1': 2, 's2': 1}


def test_resume_off_aligns_every_sample_again(tmp_path):
    fq_dir = _cr_write(tmp_path / "fq", [CR_R1, CR_R2])
    out_dir = tmp_path / "out"
    _cr_run_alignments(fq_dir, out_dir, exact=True)

    aligned = {"n": 0}
    real = fastq.PairwiseAligner.align

    def counted(self, *a, **k):
        aligned["n"] += 1
        return real(self, *a, **k)
    fastq.PairwiseAligner.align = counted
    try:
        _cr_run_alignments(fq_dir, out_dir, exact=True, resume=False)
    finally:
        fastq.PairwiseAligner.align = real
    assert aligned["n"] == 2, f"resume=False skipped something: {aligned['n']} alignments for 2 reads"
    stats = _cr_stats(out_dir, '.count_alignments')
    assert list(stats['file']) == ['s1'], "resume=False should not carry earlier rows over"


def test_count_region_resumes_too(tmp_path):
    reads = [CR_R1, CR_R2] * 5
    whole, _ = _cr_region(tmp_path / "whole", reads, align_ckpt=3, exact=True)

    killed_dir = tmp_path / "killed"
    fq_dir = _cr_write(killed_dir / "fq", reads, flanked=True)
    m5, m3 = _cr_motifs(reads)
    out_dir = killed_dir / "out"
    restore = _cr_kill_after(6)
    try:
        with pytest.raises(MemoryError):
            fastq.count_region(df_ref=_cr_library(), align_col="Align", id_col="ID",
                               fastq_dir=str(fq_dir), df_motif5=m5, df_motif3=m3,
                               out_dir=str(out_dir), align_ckpt=3, exact=True)
    finally:
        restore()
    fastq.count_region(df_ref=_cr_library(), align_col="Align", id_col="ID",
                       fastq_dir=str(fq_dir), df_motif5=m5, df_motif3=m3,
                       out_dir=str(out_dir), align_ckpt=3, exact=True)
    resumed = _cr_table(out_dir)
    assert resumed.equals(whole), "resuming count_region changed the answer"


def test_a_sample_run_again_does_not_get_a_second_stats_row(tmp_path):
    """Deleting a finished table by hand leaves its progress row behind; the sample is aligned
    again on the next run & should replace that row, not add to it."""
    fq_dir = _cr_write(tmp_path / "fq", [CR_R1, CR_R2])
    out_dir = tmp_path / "out"
    _cr_run_alignments(fq_dir, out_dir, exact=True)
    os.remove(fastq._align_pt(out_dir=str(out_dir), fastq_name="s1"))
    _cr_run_alignments(fq_dir, out_dir, exact=True)
    stats = _cr_stats(out_dir, '.count_alignments')
    assert list(stats['file']) == ['s1'], f"s1 got more than 1 row: {list(stats['file'])}"


# =========================================================================== #
# count_region() / count_alignments(): the format the tables are written in
# =========================================================================== #
@pytest.mark.parametrize("suf", ['.parquet', '.csv', '.csv.gz'])
def test_every_format_holds_the_same_alignment_table(tmp_path, suf):
    reads = [CR_R1, CR_R2, CR_R1, CR_R1[:8] + CR_R1[12:]]
    ref, _ = _cr_alignments(tmp_path / "ref", reads)                 # the default
    got, out_dir = _cr_alignments(tmp_path / suf.replace('.', '_'), reads, align_suf=suf)
    assert os.path.exists(os.path.join(str(out_dir), f's1{suf}'))
    assert list(got.columns) == list(ref.columns)
    assert {a: list(r) for a, r in zip(got['Align'], got['reads_aligned'])} == \
           {a: list(r) for a, r in zip(ref['Align'], ref['reads_aligned'])}
    for col in ['alignments', 'mismatch_num', 'mismatch_pos', 'mismatch_pos_per_alignment',
                'reads_total', 'reads_processed']:
        assert list(got[col]) == list(ref[col]), f"{col} did not survive being written as {suf}"


def test_parquet_holds_the_read_indexes_as_a_list_not_as_text(tmp_path):
    """Where the size & the read speed come from: reads_aligned is the one read-sized column, &
    parquet stores it as a real list of integers rather than as a string to be parsed back."""
    pytest.importorskip("pyarrow")
    import pyarrow.parquet as pq
    _cr_alignments(tmp_path, [CR_R1, CR_R2, CR_R1], align_suf='.parquet')
    schema = pq.read_schema(os.path.join(str(tmp_path / "out"), "s1.parquet"))
    kind = schema.field('reads_aligned').type
    assert str(kind).startswith('list'), f"reads_aligned went out as {kind}, not a list"
    # & it comes back without literal_eval having to run over it
    df = io.get(pt=os.path.join(str(tmp_path / "out"), "s1.parquet"))   # note: no literal_eval
    assert list(df.set_index('Align').loc[CR_R1, 'reads_aligned']) == [0, 2]


def test_re_running_in_another_format_leaves_only_the_new_table(tmp_path):
    fq_dir = _cr_write(tmp_path / "fq", [CR_R1, CR_R2])
    out_dir = tmp_path / "out"
    _cr_run_alignments(fq_dir, out_dir, align_suf='.parquet')
    assert os.path.exists(os.path.join(str(out_dir), "s1.parquet"))
    _cr_run_alignments(fq_dir, out_dir, align_suf='.csv', resume=False)
    assert os.path.exists(os.path.join(str(out_dir), "s1.csv"))
    assert not os.path.exists(os.path.join(str(out_dir), "s1.parquet")), "both formats were kept"


def test_align_suf_has_to_be_one_we_write(tmp_path):
    with pytest.raises(ValueError, match="align_suf="):
        _cr_alignments(tmp_path, [CR_R1], align_suf='.tsv')


def test_a_checkpoint_is_written_in_the_runs_own_format(tmp_path):
    fq_dir = _cr_write(tmp_path / "fq", [CR_R1, CR_R2] * 6)
    out_dir = tmp_path / "out"
    restore = _cr_kill_after(5)
    try:
        with pytest.raises(MemoryError):
            _cr_run_alignments(fq_dir, out_dir, align_ckpt=2, exact=True, align_suf='.parquet')
    finally:
        restore()
    part = fastq._align_part_found(out_dir=str(out_dir), fastq_name="s1")
    assert part is not None and part.endswith('.parquet'), f"the checkpoint went out as {part}"
    _cr_run_alignments(fq_dir, out_dir, align_ckpt=2, exact=True, align_suf='.parquet')
    assert fastq.align_done(out_dir=str(out_dir), fastq_name="s1")


def test_paired_regions_reads_the_tables_whatever_format_they_are_in(tmp_path):
    """count_region() writes .parquet by default now, & paired_regions() used to look for .csv
    only, so it would have found nothing at all."""
    reads = [CR_R1, CR_R2, CR_R1, CR_R2]
    r1_dir, r2_dir = tmp_path / "r1", tmp_path / "r2"
    # paired_regions() hardcodes 'r1_alignment'/'r2_alignment' further down, so the region tables
    # have to have been built with those as align_col
    for out_dir, align_col, name in ((r1_dir, 'r1_alignment', "sR1.fastq"),
                                     (r2_dir, 'r2_alignment', "sR2.fastq")):
        fq_dir = _cr_write(out_dir / "fq", reads, flanked=True, name=name)
        m5, m3 = _cr_motifs(reads, name=name)
        fastq.count_region(df_ref=_cr_library().rename(columns={'Align': align_col}),
                           align_col=align_col, id_col="ID",
                           fastq_dir=str(fq_dir), df_motif5=m5, df_motif3=m3,
                           out_dir=str(out_dir / "out"), exact=True)
    meta_dir = tmp_path / "meta"
    meta_dir.mkdir()
    io.save(obj=pd.DataFrame({'r1_alignment': [CR_R1, CR_R2], 'r2_alignment': [CR_R1, CR_R2],
                              'ID': ['pair_a', 'pair_b'], 'desired': [True, False]}),
            file=os.path.join(str(meta_dir), "sR.csv"))
    out = tmp_path / "paired"
    # the plot is not what is under test here, & plot_paired() has a bug of its own (it passes
    # x_ord through to matplotlib), so it is stood down for this test
    real_plot = fastq.plot_paired
    fastq.plot_paired = lambda *a, **k: None
    try:
        fastq.paired_regions(meta_dir=str(meta_dir), region1_dir=str(r1_dir / "out"),
                             region2_dir=str(r2_dir / "out"), out_dir=str(out),
                             region1_alignment_col='r1_alignment', region2_alignment_col='r2_alignment')
    finally:
        fastq.plot_paired = real_plot
    got = io.get(pt=fastq._align_pt(out_dir=str(out), fastq_name="sR"), literal_eval=True)
    assert 'alignment_status' in got.columns
    assert set(got['r1_alignment'].dropna()) == {CR_R1, CR_R2}, "the parquet tables were not read"
    assert len(got) == len(reads), f"{len(got)} rows for {len(reads)} reads"
    assert got['read'].notna().all(), "a read index landed outside the table"
    # each read's own alignment, on its own row
    assert list(got['r1_alignment']) == reads
    assert list(got['r2_alignment']) == reads
    assert list(got['alignment_status']) == ['region 1 & 2'] * len(reads)


# =========================================================================== #
# paired_regions()
# =========================================================================== #
def _pr_build(tmp_path, r1_reads, r2_reads, meta=None):
    """Run count_region() over each side, then hand the two output directories to
    paired_regions(). Returns (paired table, out_dir, meta_dir, r1_out, r2_out)."""
    dirs = {}
    for side, reads, align_col, name in (('r1', r1_reads, 'r1_alignment', 'sR1.fastq'),
                                         ('r2', r2_reads, 'r2_alignment', 'sR2.fastq')):
        side_dir = tmp_path / side
        fq_dir = _cr_write(side_dir / "fq", reads, flanked=True, name=name)
        m5, m3 = _cr_motifs(reads, name=name)
        fastq.count_region(df_ref=_cr_library().rename(columns={'Align': align_col}),
                           align_col=align_col, id_col="ID", fastq_dir=str(fq_dir),
                           df_motif5=m5, df_motif3=m3, out_dir=str(side_dir / "out"), exact=True)
        dirs[side] = side_dir / "out"
    meta_dir = tmp_path / "meta"
    meta_dir.mkdir(exist_ok=True)
    if meta is None:
        meta = pd.DataFrame({'r1_alignment': [CR_R1, CR_R2], 'r2_alignment': [CR_R1, CR_R2],
                             'ID': ['pair_a', 'pair_b'], 'desired': [True, False]})
    io.save(obj=meta, file=os.path.join(str(meta_dir), "sR.csv"))
    return meta_dir, dirs['r1'], dirs['r2']


def _pr_run(tmp_path, meta_dir, r1_out, r2_out, **kw):
    out = tmp_path / "paired"
    fastq.paired_regions(meta_dir=str(meta_dir), region1_dir=str(r1_out), region2_dir=str(r2_out),
                         out_dir=str(out), region1_alignment_col='r1_alignment',
                         region2_alignment_col='r2_alignment', plot_suf=None, **kw)
    return io.get(pt=fastq._align_pt(out_dir=str(out), fastq_name="sR"), literal_eval=True), out


def test_a_read_that_aligned_on_one_side_only_is_marked_as_such(tmp_path):
    off = "GGGGGGGGGGGGGGGGGGGG"                       # matches no reference, so it does not align
    meta_dir, r1_out, r2_out = _pr_build(tmp_path, [CR_R1, CR_R2, off, off],
                                                   [CR_R1, off, CR_R2, off])
    got, _ = _pr_run(tmp_path, meta_dir, r1_out, r2_out)
    assert list(got['alignment_status']) == ['region 1 & 2', 'region 1', 'region 2', 'neither']
    assert list(got['read']) == [1, 2, 3, 4]


def test_paired_regions_skips_a_sample_it_already_wrote(tmp_path):
    meta_dir, r1_out, r2_out = _pr_build(tmp_path, [CR_R1, CR_R2], [CR_R1, CR_R2])
    first, out = _pr_run(tmp_path, meta_dir, r1_out, r2_out)
    marker = os.path.getmtime(fastq._align_pt(out_dir=str(out), fastq_name="sR"))
    time.sleep(0.01)
    again, _ = _pr_run(tmp_path, meta_dir, r1_out, r2_out)
    assert os.path.getmtime(fastq._align_pt(out_dir=str(out), fastq_name="sR")) == marker, \
        "the sample was paired again"
    assert again.equals(first)


def test_resume_off_pairs_the_sample_again(tmp_path):
    meta_dir, r1_out, r2_out = _pr_build(tmp_path, [CR_R1, CR_R2], [CR_R1, CR_R2])
    first, out = _pr_run(tmp_path, meta_dir, r1_out, r2_out)
    marker = os.path.getmtime(fastq._align_pt(out_dir=str(out), fastq_name="sR"))
    time.sleep(0.01)
    again, _ = _pr_run(tmp_path, meta_dir, r1_out, r2_out, resume=False)
    assert os.path.getmtime(fastq._align_pt(out_dir=str(out), fastq_name="sR")) > marker
    assert again.equals(first)


@pytest.mark.parametrize("suf", ['.parquet', '.csv', '.csv.gz'])
def test_every_format_holds_the_same_paired_table(tmp_path, suf):
    meta_dir, r1_out, r2_out = _pr_build(tmp_path, [CR_R1, CR_R2], [CR_R1, CR_R2])
    got, out = _pr_run(tmp_path, meta_dir, r1_out, r2_out, paired_suf=suf)
    assert os.path.exists(os.path.join(str(out), f'sR{suf}'))
    assert list(got['alignment_status']) == ['region 1 & 2', 'region 1 & 2']
    assert list(got['read']) == [1, 2]


def test_plot_suf_none_writes_no_plots(tmp_path):
    meta_dir, r1_out, r2_out = _pr_build(tmp_path, [CR_R1], [CR_R1])
    called = []
    real = fastq.plot_paired
    fastq.plot_paired = lambda *a, **k: called.append(1)
    try:
        _pr_run(tmp_path, meta_dir, r1_out, r2_out)
    finally:
        fastq.plot_paired = real
    assert called == [], "plot_suf=None still plotted"


def test_a_read_index_past_the_read_count_is_reported_not_written(tmp_path, capsys):
    """A region table and the read count it carries have to belong together; if they do not, the
    stray index used to land wherever pandas put it."""
    meta_dir, r1_out, r2_out = _pr_build(tmp_path, [CR_R1, CR_R2], [CR_R1, CR_R2])
    pt = fastq._align_pt(out_dir=str(r1_out), fastq_name="sR1")
    df = io.get(pt=pt, literal_eval=True)
    df['reads_aligned'] = [list(r) + [99] for r in df['reads_aligned']]   # indexes that cannot fit
    io.save(obj=fastq._alignment_text(df), file=pt)
    got, _ = _pr_run(tmp_path, meta_dir, r1_out, r2_out)
    assert len(got) == 2, "the stray index made a row"
    assert "outside its 2 processed reads" in capsys.readouterr().out


# ---------------------------------------------------------------------------
# genotyping(): a sample at a time, written & let go of before the next one
# ---------------------------------------------------------------------------
GT_F5, GT_F3 = "GGCCAATT", "AATTGGCC"
GT_WT = "ATGGCTTGTGACGAATTCAAG"   # 21 nt, in frame -> MACDEFK
GT_MUT = "ATGGGTTGTGACGAATTCAAG"  # GCT -> GGT, so A2G


def _gt_fastqs(tmp_path, samples):
    """samples: {name: [sequences]}; each read gets both flanks."""
    fq = Path(tmp_path) / "fq"
    fq.mkdir(parents=True, exist_ok=True)
    for name, reads in samples.items():
        with open(fq / f"{name}.fastq", "w") as f:
            for i, r in enumerate(reads):
                seq = GT_F5 + r + GT_F3
                f.write(f"@r{i}\n{seq}\n+\n{'I' * len(seq)}\n")
    return fq


def _gt_run(fq, out, **kwargs):
    return fastq.genotyping(in_dir=str(fq), sequence=f"{GT_F5}({GT_WT}){GT_F3}", res=1,
                            out_dir=str(out), return_dc=True, **kwargs)


def _gt_counts(df, col):
    """{(sample, value): count}"""
    return {(r["fastq_file"], r[col]): int(r["count"]) for _, r in df.iterrows()}


def test_every_sample_is_counted_and_the_edits_are_right(tmp_path):
    fq = _gt_fastqs(tmp_path, {"s1": [GT_WT, GT_WT, GT_MUT], "s2": [GT_WT, GT_MUT, GT_MUT, GT_MUT]})
    dc = _gt_run(fq, tmp_path / "out")
    assert _gt_counts(dc["Edit"], "Edit") == {("s1", "WT"): 2, ("s1", "A2G"): 1,
                                              ("s2", "WT"): 1, ("s2", "A2G"): 3}
    assert _gt_counts(dc["Category"], "Category") == {("s1", "WT"): 2, ("s1", "Substitution"): 1,
                                                      ("s2", "WT"): 1, ("s2", "Substitution"): 3}


def test_a_sample_is_on_disk_before_the_next_one_starts(tmp_path):
    out = tmp_path / "out"
    fq = _gt_fastqs(tmp_path, {"s1": [GT_WT], "s2": [GT_MUT]})
    _gt_run(fq, out)
    part = Path(fastq._genotype_part_dir(str(out)))
    assert sorted(f.name for f in part.glob("s*.parquet")) == ["s1.parquet", "s2.parquet"]
    assert (part / fastq.GENOTYPE_PROGRESS).is_file()


def test_each_samples_stage_files_are_its_own(tmp_path):
    """Both samples' stage files survive: the name carries the sample, not just the second."""
    out = tmp_path / "out"
    fq = _gt_fastqs(tmp_path, {"s1": [GT_WT], "s2": [GT_MUT]})
    _gt_run(fq, out, save=True)   # genotype() only writes its stage file when asked to
    stages = [f.name for f in (out / ".genotyping").glob("*_s*_*.csv")]
    for sample in ("s1", "s2"):
        for stage in ("get_fastqs", "region", "genotype"):
            assert any(f.endswith(f"_{sample}_{stage}.csv") for f in stages), (sample, stage, stages)


def test_a_finished_sample_is_not_genotyped_again(tmp_path, capsys):
    out = tmp_path / "out"
    fq = _gt_fastqs(tmp_path, {"s1": [GT_WT], "s2": [GT_MUT]})
    _gt_run(fq, out)
    capsys.readouterr()
    dc = _gt_run(fq, out)
    printed = capsys.readouterr().out
    assert "s1 was already genotyped" in printed and "s2 was already genotyped" in printed
    assert _gt_counts(dc["Edit"], "Edit") == {("s1", "WT"): 1, ("s2", "A2G"): 1}, "skipped samples still counted"


def test_resume_off_genotypes_every_sample_again(tmp_path, capsys):
    out = tmp_path / "out"
    fq = _gt_fastqs(tmp_path, {"s1": [GT_WT], "s2": [GT_MUT]})
    _gt_run(fq, out)
    capsys.readouterr()
    dc = _gt_run(fq, out, resume=False)
    printed = capsys.readouterr().out
    assert "was already genotyped" not in printed
    assert _gt_counts(dc["Edit"], "Edit") == {("s1", "WT"): 1, ("s2", "A2G"): 1}, "no sample counted twice"


def test_a_run_killed_between_samples_picks_up_where_it_stopped(tmp_path):
    """The 1st run finishes s1 only; the 2nd does s2 & the counts are the whole plate's."""
    out = tmp_path / "out"
    fq = _gt_fastqs(tmp_path, {"s1": [GT_WT, GT_WT], "s2": [GT_MUT]})
    (fq / "s2.fastq").rename(fq / "s2.hold")
    _gt_run(fq, out)
    (fq / "s2.hold").rename(fq / "s2.fastq")
    dc = _gt_run(fq, out)
    assert _gt_counts(dc["Edit"], "Edit") == {("s1", "WT"): 2, ("s2", "A2G"): 1}


@pytest.mark.parametrize("suf", [".parquet", ".csv", ".csv.gz"])
def test_the_per_sample_table_is_written_in_the_format_asked_for(tmp_path, suf):
    out = tmp_path / "out"
    fq = _gt_fastqs(tmp_path, {"s1": [GT_WT, GT_MUT]})
    dc = _gt_run(fq, out, genotype_suf=suf)
    pt = Path(fastq._genotype_part_dir(str(out))) / f"s1{suf}"
    assert pt.is_file(), sorted(p.name for p in pt.parent.iterdir())
    got = io.get(pt=str(pt))
    assert len(got) == 2, "1 row per read"
    assert sorted(got["Edit"]) == ["A2G", "WT"]
    assert _gt_counts(dc["Edit"], "Edit") == {("s1", "WT"): 1, ("s1", "A2G"): 1}


def test_a_finished_sample_is_recognised_whatever_format_it_was_written_in(tmp_path, capsys):
    out = tmp_path / "out"
    fq = _gt_fastqs(tmp_path, {"s1": [GT_WT]})
    _gt_run(fq, out, genotype_suf=".csv")
    capsys.readouterr()
    _gt_run(fq, out, genotype_suf=".parquet")   # a different format this time round
    assert "s1 was already genotyped" in capsys.readouterr().out


def test_a_sequence_with_no_flanks_still_genotypes(tmp_path):
    """No '(' or ')' means region() is skipped; the reads are the genotype region."""
    fq = Path(tmp_path) / "fq"
    fq.mkdir(parents=True)
    with open(fq / "s1.fastq", "w") as f:
        for i, r in enumerate([GT_WT, GT_MUT]):
            f.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
    dc = fastq.genotyping(in_dir=str(fq), sequence=GT_WT, res=1,
                          out_dir=str(tmp_path / "out"), return_dc=True)
    assert _gt_counts(dc["Edit"], "Edit") == {("s1", "WT"): 1, ("s1", "A2G"): 1}


def test_the_outcome_files_are_written_next_to_the_run(tmp_path):
    out = tmp_path / "out"
    fq = _gt_fastqs(tmp_path, {"s1": [GT_WT, GT_MUT]})
    _gt_run(fq, out, out_file_prefix="run1")
    edits = io.get(pt=str(out / "run1_edit_outcomes.csv"))
    cats = io.get(pt=str(out / "run1_category_outcomes.csv"))
    assert _gt_counts(edits, "Edit") == {("s1", "WT"): 1, ("s1", "A2G"): 1}
    assert _gt_counts(cats, "Category") == {("s1", "WT"): 1, ("s1", "Substitution"): 1}
    assert float(edits["percent"].sum()) == pytest.approx(100.0)


def test_the_default_thresholds_are_0_10_20_and_30(tmp_path):
    """6 thresholds put 3 more columns each on every per-read row for little extra to read from.
    The 4 that are kept are the ones the runs are actually scored on."""
    import inspect
    for fn in (fastq.count_signatures, fastq.count_signatures_dir):
        assert inspect.signature(fn).parameters['min_phred'].default == (0, 10, 20, 30), \
            f"{fn.__name__} does not default to (0, 10, 20, 30)"
    out, _ = _cs_run_q(tmp_path, _cs_library(), {"wt": (CS_REGION, _q(len(CS_REGION)))})
    assert [col for col in out.columns if col.startswith('ID_Q')] == ['ID_Q10', 'ID_Q20', 'ID_Q30']
    for gone in ['ID_Q15', 'ID_Q25', 'Edit_Q15', 'Edit_Q25', 'Exact_match_Q15', 'Exact_match_Q25']:
        assert gone not in out.columns, f"{gone} is still being written by default"


# ---------------------------------------------------------------------------
# plot_paired(): the keyword names have to be the ones p.stack() answers to
# ---------------------------------------------------------------------------
def _pp_frame():
    """A paired_regions()-shaped frame: 1 row per read."""
    return pd.DataFrame({
        "read": [0, 1, 2, 3, 4, 5],
        "ID": ["a", "a", "b", "chimera", "a", "b"],
        "desired": [True, True, False, False, True, False],
        "alignment_status": ["region 1 & 2"] * 4 + ["region 1", "neither"],
    })


def test_plot_paired_draws_both_plots(tmp_path):
    """p.stack() takes x_order, not x_ord: a name it does not know lands in **kwargs &
    is handed to matplotlib, which raises on the artist rather than on the call."""
    import matplotlib
    matplotlib.use("Agg")
    fastq.plot_paired(df=_pp_frame(), title="run", out_dir=str(tmp_path), plot_suf=".png", show=False)
    made = sorted(f.name for f in (tmp_path / "run").iterdir())
    assert made == ["alignment_distribution.csv", "alignment_distribution.png",
                    "alignment_distribution_per_read.csv", "alignment_status.csv",
                    "alignment_status.png"], made


def test_plot_paired_counts_what_it_plots(tmp_path):
    import matplotlib
    matplotlib.use("Agg")
    fastq.plot_paired(df=_pp_frame(), title="run", out_dir=str(tmp_path), plot_suf=".png", show=False)
    status = io.get(pt=str(tmp_path / "run" / "alignment_status.csv"))
    assert int(status["count"].sum()) == 6, "every read is in the status plot"
    dist = io.get(pt=str(tmp_path / "run" / "alignment_distribution.csv"))
    assert int(dist["count"].sum()) == 4, "only the reads that aligned on both sides"
    # a read that is not desired & not a chimera is pooled, not named
    assert set(dist["ID"]) == {"a", "chimera", "not chimera"}, sorted(set(dist["ID"]))


def test_meta_and_region_files_are_paired_in_the_same_order(tmp_path, monkeypatch):
    """alignment_files() sorts naturally; plain sorted() does not. With names like
    MUZ228_201 & MUZ228_1201 the 2 orders disagree, so each meta file would be paired with
    another sample's region tables."""
    names = ["MUZ228_201_S1_L001_R", "MUZ228_1201_S55_L001_R"]
    assert sorted(names) != sorted(names, key=t.natural_key), "these names must sort 2 ways"
    meta_dir, r1_out, r2_out = _pr_build(tmp_path, [CR_R1, CR_R2], [CR_R1, CR_R2])
    # rename the single built sample into the 2 names above, in both regions & the meta dir
    for d in (meta_dir, r1_out, r2_out):
        src = [f for f in Path(d).iterdir()
               if any(f.name.endswith(suf) for suf in fastq.ALIGN_SUFS)][0]
        suf = next(suf for suf in fastq.ALIGN_SUFS if src.name.endswith(suf))
        for name in names:
            shutil.copy(src, Path(d) / f"{name}{suf}")
        src.unlink()
    monkeypatch.setattr(fastq, "plot_paired", lambda *a, **k: None)
    fastq.paired_regions(meta_dir=str(meta_dir), region1_dir=str(r1_out), region2_dir=str(r2_out),
                         out_dir=str(tmp_path / "paired"), plot_suf=None, show=False,
                         paired_suf=".csv")
    made = sorted(f.stem for f in (tmp_path / "paired").glob("*.csv"))
    assert made == sorted(names), made
