"""
Tests for edms.bio.nanopore

Covers:
- Sequence helpers: read_fasta, read_consensus, revcom, edit_distance, frame, cut
- parse_log(): the SAVEMONEY assignment_summary block
- Cassette: element resolution, the verdict ladder, worklist labels
- Config: path resolution, pool sort keys, design naming
- An end-to-end run over a synthetic two-pool SAVEMONEY tree, checking the
  verdicts, the empty-backbone call, the raw-read rescue scan and the
  dispositions the worklist hands the bench.

The synthetic library is deliberately shaped like an epegRNA cassette - two
variable elements either side of a constant one - because that is the layout
the single-variable-region case is a special case of; a one-element cassette is
tested alongside it to keep that path honest.
"""
import csv
import json
import os
import re
from pathlib import Path

import pytest

from edms.bio import nanopore as n


# --------------------------------------------------------------------------- #
# Fixtures: a synthetic SAVEMONEY run
# --------------------------------------------------------------------------- #
CORE = "GTTTAAGAGCTATGCTGGAAACAGCATAGCAAGTTTAAATAAGG"  # a short stand-in scaffold
BACKBONE = ("CGTTCCGTGTGCCCTTCCATAAGGATGATCAGAGCCCTCAGCCTGGTAAACCTTATGAACTGGCATCTGTCCCAAAGACG"
            "TGGCGATCGCACACCCCGCTACTAATTGTGCCTCTAGTCAGGCAACCAAGTTTACGGTCCACGCTGGAGAAGTTCCTCTA"
            "CCAACGTGCTGACGTTCGGACTGAACTGCGTAAATTTTTTGCTACACTCGCTAACGGTCGTAATGATATTCCTATGGGGT"
            "ACGTCTACGTGAACGGTTCGTGTGGGTGGGATCCGCGTTGTTTCGAATGTACTGAAGCGCTCATCCAAATCGAAACGACG"
            "TTTCCACAGACTCCACCACCGTGTTCATTTTTCTGTCGGCGCGGCAGTTTGTAATGCGCTCCTAACTGGTTGTGCGCCCC"
            "GCTCCCTCCAGTATATTCAGATGAACACGGAGTGGCCATAAAAACAACCCGTGTAGCCAGTGTGGCCGGGAGTATGACTT"
            "TACGCAGAACGCTTCTAGAGCGAATGTGTGTAAAGGTATGACCCCACACCATGTGCTGTTCAAAGGTGAAACCGCTTGTC"
            "CGTTTGAGCTTCGTACTCCGGGGTTTACCTGCAAAAAGTC")

SPACERS = {1: "ACCGTTAGCATTGACCTTGA", 2: "TTGCACCATGACCGTTAAGC",
           3: "GGACCTTAACCGGTTAACCA", 4: "CATTGCCAAGGTTACCGGTA"}
EXTS = {1: "TTGCCAAGGTTACCGGATTCAAGGTTAC", 2: "CCATTAGGCCATTAGGTTAACCGGATTC",
        3: "AGGCATCCGGTTAACCGGATTCAGGCAT", 4: "CCGGATTCAGGCATCCGGTTAACCGGAT"}


def _insert(i):
    return SPACERS[i] + CORE + EXTS[i]


def _fastq(path, seq):
    path.write_text(f"@consensus\n{seq}\n+\n{'I' * len(seq)}\n")


def _log(path, refs, counts):
    """Write a .log whose assignment_summary block holds the per-reference table."""
    total = sum(counts.values()) + 7
    lines = ["# something_else(str)", "irrelevant", "", "# assignment_summary(str)",
             f"TOTAL({total})", f"  classified   {sum(counts.values())}",
             f"  assigned   {sum(counts.values())}", "  garbage   7"]
    for ref in refs:
        lines.append(f"{ref}.fasta")
        lines.append(f"  classified   {counts[ref] + 1}")
        lines.append(f"  assigned   {counts[ref]}")
        lines.append("  not_assigned   1")
    lines += ["", "# trailing(str)", "done"]
    path.write_text("\n".join(lines))


@pytest.fixture
def run_dir(tmp_path):
    """A two-pool SAVEMONEY tree plus the sheets a run configuration points at.

    pool p1-1 holds designs 1 and 2; p1-2 holds 3 and 4.
      d1  clean
      d2  a point difference in the 3' extension
      d3  self-ligated backbone, no insert
      d4  no reads at all
    """
    root = tmp_path / "run"
    fasta = root / "fasta"
    fasta.mkdir(parents=True)
    (tmp_path / "template").mkdir()
    (tmp_path / "template" / "backbone.fasta").write_text(">bb\n" + BACKBONE + "\n")

    refs = {}
    for i in SPACERS:
        refs[f"d{i}"] = _insert(i) + BACKBONE
        (fasta / f"d{i}.fasta").write_text(f">d{i}\n{refs[f'd{i}']}\n")
    (fasta / "vector.fasta").write_text(">vector\n" + BACKBONE + BACKBONE[:40] + "\n")

    pools = {"p1-1": ["d1", "d2"], "p1-2": ["d3", "d4"]}
    counts = {"d1": 120, "d2": 110, "d3": 95, "d4": 0, "vector": 2}
    consensus = {
        "d1": refs["d1"],
        # one substitution inside the extension, at a base that is not already a T
        "d2": refs["d2"][:len(SPACERS[2]) + len(CORE) + 5] + "T"
              + refs["d2"][len(SPACERS[2]) + len(CORE) + 6:],
        "d3": BACKBONE,          # self-ligated: backbone and nothing else
        "d4": "",                # nothing assigned, so an empty sequence line
        "vector": "",
    }

    for pool, members in pools.items():
        out = root / pool / pool
        out.mkdir(parents=True)
        _log(out / f"{pool}.log", members + ["vector"], counts)
        for ref in members + ["vector"]:
            for which in ("with_prior", "without_prior"):
                _fastq(out / f"{ref}.fasta.consensus_{which}.fastq", consensus[ref])
        # raw reads: two full-length reads per member, d3's well holding d1 instead
        reads = []
        for ref in members:
            seq = consensus[ref] if ref != "d3" else refs["d1"]
            if seq:
                reads += [seq, seq]
        with open(root / pool / f"{pool}.fastq", "w") as f:
            for k, seq in enumerate(reads):
                f.write(f"@r{k}\n{seq}\n+\n{'I' * len(seq)}\n")

    # the oligo sheet and the plate sheet
    with open(tmp_path / "designs.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["ID", "Edit", "Insert"])
        for i in SPACERS:
            w.writerow([f"LIB.{i}.gene.E{i}A", f"E{i}A", _insert(i)])
    (tmp_path / "plate.csv").write_text("96-well 1,1,2\nA,1,2\nB,3,4\n")
    (tmp_path / "not_picked.csv").write_text("design,reason\nd4,red colony\n")
    return tmp_path


def _config(tmp_path, **overrides):
    cfg = {
        "name": "test library", "out_dir": "out", "prefix": "lib",
        "results_dir": "run", "fasta_dir": "run/fasta",
        "backbone": "template/backbone.fasta", "vector": "vector",
        "cassette": {
            "elements": [
                {"name": "spacer", "kind": "variable", "critical": True},
                {"name": "scaffold", "kind": "constant", "seq": CORE},
                {"name": "ext", "kind": "variable", "label": "RTT + PBS",
                 "error_label": "RTT/PBS", "critical": True},
            ],
            "windows": [
                {"name": "insert", "pad": 0},
                {"name": "flank30", "pad": 30, "verdict": "flank",
                 "error_label": "the flanking vector"},
            ],
            "n_control": 3,
            "control_anchor": 20,
        },
        "designs": {"sheet": "designs.csv", "id_col": "ID", "insert_col": "Insert",
                    "edit_col": "Edit", "id_regex": r"LIB\.(\d+)", "name_format": "d{n}"},
        "plate": {"sheet": "plate.csv", "rows": "AB", "n_cols": 2,
                  "block_regex": r"96-well\s+(\d+)", "pool_format": "p{plate}-{row_index}",
                  "not_picked": "not_picked.csv"},
        "rescue": {"anchor": "scaffold", "side": "after", "probe": "ext", "k": 20},
        "thresholds": {"min_reads": 10, "good_reads": 50, "foreign_min_reads": 2},
        "report": {"title": "test library QC"},
    }
    cfg.update(overrides)
    path = tmp_path / "config.json"
    path.write_text(json.dumps(cfg))
    return path


# --------------------------------------------------------------------------- #
# Sequence helpers
# --------------------------------------------------------------------------- #
def test_revcom_round_trips():
    assert n.revcom(n.revcom("ACGTTGCA")) == "ACGTTGCA"


def test_revcom_maps_n_to_itself():
    assert n.revcom("ACGTN") == "NACGT"


def test_read_fasta_joins_lines_and_upcases(tmp_path):
    f = tmp_path / "x.fasta"
    f.write_text(">name\nacgt\nTTgg\n")
    assert n.read_fasta(f) == "ACGTTTGG"


def test_read_consensus_returns_empty_for_missing_file(tmp_path):
    assert n.read_consensus(tmp_path / "nope.fastq") == ("", "")


def test_read_consensus_reads_sequence_and_phred(tmp_path):
    f = tmp_path / "c.fastq"
    _fastq(f, "ACGT")
    assert n.read_consensus(f) == ("ACGT", "IIII")


def test_edit_distance_is_zero_for_identical():
    assert n.edit_distance("ACGT", "ACGT") == 0


def test_edit_distance_counts_substitution_and_indel():
    assert n.edit_distance("ACGT", "AGGT") == 1
    assert n.edit_distance("ACGT", "ACT") == 1


def test_frame_rotates_to_the_insert_start():
    ref = "AAAACCCC" + "GGGGTTTT"          # insert AAAACCCC, backbone GGGGTTTT
    con = "GGTTTTAAAACCCCGG"               # the same circle, rotated
    framed, _ = n.frame(ref, con, anchor=4)
    assert framed.startswith("AAAACCCC")


def test_frame_finds_the_reverse_complement():
    ref = "AAAACCCC" + "GGGGTTTT"
    framed, _ = n.frame(n.revcom(ref), n.revcom(ref), anchor=4)
    assert framed != ""


def test_frame_returns_empty_when_unanchored():
    assert n.frame("AAAACCCCGGGGTTTT", "ACACACACACACACAC", anchor=4) == ("", "")


def test_cut_takes_a_circular_slice_reaching_back_into_the_backbone():
    seq = "AAAACCCCGGGGTTTT"
    assert n.cut(seq, -4, 4, len(seq)) == "TTTT" + "AAAA"


def test_parse_log_reads_totals_and_per_reference(tmp_path):
    f = tmp_path / "p.log"
    _log(f, ["a", "b"], {"a": 10, "b": 20})
    totals, per_ref = n.parse_log(f)
    assert totals["total"] == 37 and totals["garbage"] == 7
    assert per_ref["a.fasta"]["assigned"] == 10
    assert per_ref["b.fasta"]["assigned"] == 20


def test_parse_log_returns_empty_without_the_block(tmp_path):
    f = tmp_path / "p.log"
    f.write_text("no summary here\n")
    assert n.parse_log(f) == ({}, {})


# --------------------------------------------------------------------------- #
# Cassette
# --------------------------------------------------------------------------- #
def _cassette():
    return n.Cassette(
        elements=[n.Element("spacer", critical=True),
                  n.Element("scaffold", kind="constant", seq=CORE),
                  n.Element("ext", label="RTT + PBS", error_label="RTT/PBS", critical=True)],
        windows=[n.Window("insert"), n.Window("flank30", pad=30, verdict="flank",
                                              error_label="the flanking vector")])


def test_element_requires_a_sequence_when_constant():
    with pytest.raises(ValueError):
        n.Element("scaffold", kind="constant")


def test_element_rejects_an_unknown_kind():
    with pytest.raises(ValueError):
        n.Element("spacer", kind="sometimes")


def test_element_label_defaults_to_its_name():
    assert n.Element("spacer").label == "spacer"


def test_error_label_defaults_to_label():
    assert n.Element("ext", label="RTT + PBS").error_label == "RTT + PBS"


def test_spans_partition_the_insert():
    cas = _cassette()
    spans = cas.spans(_insert(1))
    assert spans["spacer"] == (0, len(SPACERS[1]))
    assert spans["scaffold"] == (len(SPACERS[1]), len(SPACERS[1]) + len(CORE))
    assert spans["ext"] == (len(SPACERS[1]) + len(CORE), len(_insert(1)))
    assert spans["insert"] == (0, len(_insert(1)))
    assert spans["flank30"] == (-30, len(_insert(1)) + 30)


def test_spans_return_none_when_a_constant_element_is_absent():
    assert _cassette().spans("ACGT" * 20) is None


def test_spans_handle_a_single_variable_element():
    cas = n.Cassette(elements=[n.Element("spacer", critical=True)], windows=[n.Window("insert")])
    assert cas.spans("ACGTACGT")["spacer"] == (0, 8)


def test_verdict_is_no_background_without_enough_control_windows():
    assert _cassette().verdict(["spacer"], 2) == "no_background"


def test_verdict_is_clean_when_nothing_is_above_background():
    assert _cassette().verdict([], 8) == "clean"


def test_verdict_combines_both_critical_elements():
    assert _cassette().verdict(["spacer", "ext"], 8) == "spacer+ext_error"


def test_verdict_names_a_single_critical_element():
    assert _cassette().verdict(["ext", "insert"], 8) == "ext_error"


def test_verdict_falls_back_to_a_non_critical_element():
    assert _cassette().verdict(["scaffold"], 8) == "scaffold_error"


def test_verdict_falls_back_to_the_widest_window():
    assert _cassette().verdict(["insert"], 8) == "flank_error"


def test_critical_outranks_everything_else():
    assert _cassette().verdict(["scaffold", "ext", "insert"], 8) == "ext_error"


def test_label_of_uses_the_error_label():
    assert _cassette().label_of("ext_error") == "RTT/PBS"


def test_label_of_joins_a_combined_verdict():
    assert _cassette().label_of("spacer+ext_error") == "spacer and RTT/PBS"


def test_label_of_resolves_a_window_verdict():
    assert _cassette().label_of("flank_error") == "the flanking vector"


def test_label_of_is_empty_for_a_clean_verdict():
    assert _cassette().label_of("clean") == ""


def test_element_verdicts_lists_every_failure_name():
    assert _cassette().element_verdicts == ["spacer+ext_error", "spacer_error",
                                            "scaffold_error", "ext_error"]


def test_by_name_raises_for_an_unknown_region():
    with pytest.raises(KeyError):
        _cassette().by_name("nope")


# --------------------------------------------------------------------------- #
# Config
# --------------------------------------------------------------------------- #
def test_load_config_requires_elements(tmp_path):
    (tmp_path / "c.json").write_text(json.dumps({"cassette": {"elements": []}}))
    with pytest.raises(ValueError):
        n.load_config(tmp_path / "c.json")


def test_load_config_defaults_the_windows(tmp_path):
    (tmp_path / "c.json").write_text(
        json.dumps({"cassette": {"elements": [{"name": "spacer"}]}}))
    cfg = n.load_config(tmp_path / "c.json")
    assert [w.name for w in cfg.cassette.windows] == ["insert", "flank100"]


def test_load_config_marks_the_first_element_critical_by_default(tmp_path):
    (tmp_path / "c.json").write_text(
        json.dumps({"cassette": {"elements": [{"name": "spacer"}]}}))
    assert n.load_config(tmp_path / "c.json").cassette.critical[0].name == "spacer"


def test_config_resolves_paths_against_the_config_file(run_dir):
    cfg = n.load_config(_config(run_dir))
    assert cfg.path("run/fasta") == str(run_dir / "run" / "fasta")


def test_config_leaves_an_absolute_path_alone(run_dir):
    cfg = n.load_config(_config(run_dir))
    assert cfg.path("/tmp/x") == "/tmp/x"


def test_pool_key_sorts_numerically_not_lexically(run_dir):
    cfg = n.load_config(_config(run_dir))
    assert sorted(["p1-10", "p1-2", "p2-1"], key=cfg.pool_key) == ["p1-2", "p1-10", "p2-1"]


def test_design_name_applies_the_regex_and_format(run_dir):
    cfg = n.load_config(_config(run_dir))
    assert cfg.design_name("LIB.17.gene.E1A") == "d17"


def test_design_name_is_empty_when_the_id_does_not_match(run_dir):
    cfg = n.load_config(_config(run_dir))
    assert cfg.design_name("something else") == ""


# --------------------------------------------------------------------------- #
# Pipeline
# --------------------------------------------------------------------------- #
@pytest.fixture
def done(run_dir):
    """Run every stage once and hand back (config, {stem: rows})."""
    cfg = n.load_config(_config(run_dir))
    n.run(_config(run_dir))
    out = {}
    for suffix in ("qc", "qc_by_group", "cassette_qc", "artifact", "empty",
                   "rescue", "master", "worklist"):
        path = cfg.out(f"_{suffix}.csv")
        with open(path, newline="") as f:
            out[suffix] = list(csv.DictReader(f))
    return cfg, out


def test_platemap_reads_every_well(run_dir):
    cfg = n.load_config(_config(run_dir))
    well_of, grid = n.platemap(cfg)
    assert grid == {(1, "A", 1): "d1", (1, "A", 2): "d2",
                    (1, "B", 1): "d3", (1, "B", 2): "d4"}
    assert well_of["d1"] == [(1, "A", 1)]


def test_pool_of_formats_the_pool_name(run_dir):
    cfg = n.load_config(_config(run_dir))
    assert n.pool_of(cfg, 1, "B") == "p1-2"


def _with_pools(run_dir, mixes):
    """A config whose pools come from a sheet rather than the plate row."""
    (run_dir / "repick.csv").write_text(
        "nanopore_name,plasmid_mix\n"
        + "".join(f'{pool},"{list(nums)}"\n' for pool, nums in mixes.items()))
    plate = {"sheet": "plate.csv", "rows": "AB", "n_cols": 2,
             "block_regex": r"96-well\s+(\d+)", "pool_format": "p{plate}-{row_index}",
             "not_picked": "not_picked.csv",
             "pools": {"sheet": "repick.csv"}}
    return n.load_config(_config(run_dir, plate=plate))


def test_pool_lookup_is_empty_without_a_pools_sheet(run_dir):
    cfg = n.load_config(_config(run_dir))
    assert n.pool_lookup(cfg) == {}


def test_pool_lookup_reads_the_sheet(run_dir):
    cfg = _with_pools(run_dir, {"gathered": [1, 3]})
    assert n.pool_lookup(cfg) == {"d1": "gathered", "d3": "gathered"}


def test_pool_of_prefers_the_sheet_over_the_row(run_dir):
    cfg = _with_pools(run_dir, {"gathered": [1, 3]})
    # d3 sits in row B, which the format would call p1-2
    assert n.pool_of(cfg, 1, "B", "d3") == "gathered"


def test_pool_of_falls_back_for_a_design_the_sheet_omits(run_dir):
    cfg = _with_pools(run_dir, {"gathered": [1]})
    assert n.pool_of(cfg, 1, "B", "d4") == "p1-2"


def test_master_covers_only_the_wells_a_gathered_round_sequenced(run_dir):
    cfg = _with_pools(run_dir, {"gathered": [1, 3]})
    for stage in (n.qc, n.cassette_qc, n.artifacts):
        stage(cfg)
    df = n.master(cfg)
    assert sorted(df["design"]) == ["d1", "d3"]
    assert set(df["pool"]) == {"gathered"}


TH = {"artifact_strong_phred": 40, "artifact_strong_errors": 5,
      "artifact_weak_phred": 20, "artifact_large_indel": 20}


def test_call_is_real_for_a_confident_difference():
    assert n._call([50] * 30, 8, "", 30, 0, TH) == "real"


def test_call_downgrades_a_large_uncorroborated_indel():
    # eMUZ380_4: 284 reads, phred 50, 55 bases missing, nothing to corroborate
    # it -- and re-sequencing the same DNA found a perfect insert
    assert n._call([50] * 30, 8, "", 30, -55, TH) == "uncertain"


def test_call_keeps_a_large_indel_the_no_prior_consensus_confirms():
    assert n._call([50] * 30, 8, "yes", 30, -55, TH) == "real"


def test_call_keeps_a_small_indel():
    assert n._call([50] * 30, 8, "", 30, -9, TH) == "real"


def test_call_is_an_artifact_without_quality_or_agreement():
    assert n._call([5] * 30, 8, "no", 30, 0, TH) == "likely_artifact"


def test_designs_split_the_insert_into_elements(run_dir):
    cfg = n.load_config(_config(run_dir))
    lib = n.designs(cfg)
    assert lib["d1"]["elements"]["spacer"] == SPACERS[1]
    assert lib["d1"]["elements"]["ext"] == EXTS[1]
    assert lib["d1"]["edit"] == "E1A"


def test_qc_passes_a_clean_clone(done):
    _, out = done
    row = next(r for r in out["qc"] if r["reference"] == "d1")
    assert row["verdict"] == "PASS" and row["insert_match"] == "yes"


def test_qc_calls_no_reads_when_nothing_was_assigned(done):
    _, out = done
    row = next(r for r in out["qc"] if r["reference"] == "d4")
    assert row["verdict"] == "FAIL_NO_READS"


def test_qc_flags_the_point_difference_in_the_extension(done):
    _, out = done
    row = next(r for r in out["qc"] if r["reference"] == "d2")
    assert row["insert_match"] == "no" and row["insert_diffs"] == "1"


def test_qc_marks_the_vector_rows(done):
    _, out = done
    assert all(r["verdict"].startswith("VECTOR_") for r in out["qc"] if r["is_vector"] == "True")


def test_qc_by_group_has_one_row_per_pool(done):
    _, out = done
    assert sorted(r["group_name"] for r in out["qc_by_group"]) == ["p1-1", "p1-2"]


def test_cassette_qc_scores_the_clean_clone_as_clean(done):
    _, out = done
    row = next(r for r in out["cassette_qc"] if r["reference"] == "d1")
    assert row["status"] == "scored" and row["junction_verdict"] == "clean"
    assert row["spacer_exact"] == "yes" and row["ext_exact"] == "yes"


def test_cassette_qc_puts_the_error_in_the_extension_not_the_spacer(done):
    _, out = done
    row = next(r for r in out["cassette_qc"] if r["reference"] == "d2")
    assert row["spacer_errors"] == "0" and row["ext_errors"] == "1"
    assert row["junction_verdict"] == "ext_error"


def test_cassette_qc_reports_no_consensus_for_an_absent_plasmid(done):
    _, out = done
    row = next(r for r in out["cassette_qc"] if r["reference"] == "d4")
    assert row["status"] == "no_consensus"


def test_empty_backbone_catches_the_self_ligation(done):
    _, out = done
    yes = [r["reference"] for r in out["empty"] if r["empty_backbone"] == "yes"]
    assert yes == ["d3"]


def test_rescue_finds_the_occupant_of_the_wrong_pool(done):
    _, out = done
    foreign = [r for r in out["rescue"] if r["expected_here"] == "False"]
    assert [(r["design"], r["group_name"], r["home_pool"]) for r in foreign] == \
           [("d1", "p1-2", "p1-1")]


def test_rescue_counts_reads_for_an_expected_design(done):
    _, out = done
    row = next(r for r in out["rescue"] if r["group_name"] == "p1-1" and r["design"] == "d1")
    assert int(row["reads_with_probe"]) == 2


def test_master_has_one_row_per_well(done):
    _, out = done
    assert [(r["well"], r["design"]) for r in out["master"]] == \
           [("A1", "d1"), ("A2", "d2"), ("B1", "d3"), ("B2", "d4")]


def test_master_marks_the_never_picked_well(done):
    _, out = done
    assert {r["design"]: r["picked"] for r in out["master"]} == \
           {"d1": "yes", "d2": "yes", "d3": "yes", "d4": "no"}


def test_master_carries_the_edit_through_from_the_oligo_sheet(done):
    _, out = done
    assert next(r for r in out["master"] if r["design"] == "d2")["edit"] == "E2A"


def test_worklist_confirms_the_clean_clone(done):
    _, out = done
    assert next(r for r in out["worklist"] if r["design"] == "d1")["action"] == "confirmed"


def test_worklist_sends_a_real_extension_error_to_re_pick(done):
    _, out = done
    row = next(r for r in out["worklist"] if r["design"] == "d2")
    assert row["action"] == "re-pick" and "RTT/PBS" in row["issue"]


def test_worklist_calls_the_self_ligation_an_empty_backbone(done):
    _, out = done
    row = next(r for r in out["worklist"] if r["design"] == "d3")
    assert row["action"] == "re-pick" and "empty backbone" in row["issue"]


def test_worklist_never_blames_an_unpicked_well_on_cloning(done):
    _, out = done
    row = next(r for r in out["worklist"] if r["design"] == "d4")
    assert row["action"] == "pick-again" and "never picked" in row["issue"]


def test_worklist_notes_the_foreign_occupant_of_the_pool(done):
    _, out = done
    row = next(r for r in out["worklist"] if r["design"] == "d3")
    assert "d1" in row["note"]


def test_plots_write_png_pdf_and_svg(done):
    cfg, _ = done
    for stem in ("platemap", "by_pool", "cassette"):
        for ext in ("png", "pdf", "svg"):
            assert os.path.exists(cfg.out(f"_{stem}.{ext}")), f"{stem}.{ext} missing"


def test_report_is_one_self_contained_page(done):
    cfg, out = done
    page = Path(cfg.out("_report.html")).read_text()
    assert page.startswith("<!DOCTYPE html>")
    assert page.count("<table") == page.count("</table>")
    # one clickable cell per well, and a data entry behind each
    assert len(re.findall(r'<td class="s-\w+" data-k=', page)) == len(out["master"])
    assert "const DATA = {" in page


def test_report_colours_wells_by_status_and_ticks_confidence(done):
    cfg, out = done
    page = Path(cfg.out("_report.html")).read_text()
    # every class the plate map uses is one the shared vocabulary defines, and
    # every one of those carries a colour rule, so no well can render unstyled
    used = set(re.findall(r'<td class="s-(\w+)" data-k=', page))
    assert used
    assert used <= {n._cls(k) for k, _, _, _ in n.STATUS}
    for cls in used:
        assert f"td.s-{cls}{{background:" in page
    # and each well says how sure the call is
    assert len(re.findall(r'<span class="c">', page)) == len(out["master"])
    for key in used:
        assert key in page  # the title attribute names the status in words


def test_report_legend_is_generated_from_the_status_table(done):
    cfg, _ = done
    page = Path(cfg.out("_report.html")).read_text()
    used = set(re.findall(r'<td class="s-(\w+)" data-k=', page))
    for k, _, label, _ in n.STATUS:
        shown = f"</i>{label}</span>" in page
        assert shown == (n._cls(k) in used), f"{k} legend entry out of step"
    for grade, label, _ in n.CONFIDENCE:
        assert f"{grade} &mdash; {label}" in page


def test_report_carries_the_configured_title(done):
    cfg, _ = done
    assert "test library QC" in Path(cfg.out("_report.html")).read_text()


def test_run_can_be_limited_to_named_stages(run_dir):
    cfg = n.load_config(_config(run_dir))
    n.run(_config(run_dir), stages=["qc"])
    assert os.path.exists(cfg.out("_qc.csv"))
    assert not os.path.exists(cfg.out("_master.csv"))


def test_qc_raises_when_the_results_directory_is_wrong(run_dir):
    cfg = n.load_config(_config(run_dir, results_dir="nowhere"))
    with pytest.raises(FileNotFoundError):
        n.qc(cfg)


def test_load_config_rejects_two_variable_elements_in_a_row(tmp_path):
    (tmp_path / "c.json").write_text(json.dumps({"cassette": {"elements": [
        {"name": "spacer"}, {"name": "ext"}]}}))
    with pytest.raises(ValueError, match="variable elements in a row"):
        n.load_config(tmp_path / "c.json")


def test_load_config_rejects_duplicate_region_names(tmp_path):
    (tmp_path / "c.json").write_text(json.dumps({"cassette": {
        "elements": [{"name": "insert"}],
        "windows": [{"name": "insert"}, {"name": "insert", "pad": 10}]}}))
    with pytest.raises(ValueError, match="must be unique"):
        n.load_config(tmp_path / "c.json")


def test_load_config_ignores_comment_keys(tmp_path):
    (tmp_path / "c.json").write_text(json.dumps({
        "_comment": "a note to the reader", "name": "x",
        "cassette": {"elements": [{"name": "spacer"}]}}))
    assert n.load_config(tmp_path / "c.json").name == "x"


def test_fill_substitutes_known_tokens_and_records_them():
    used = set()
    assert n._fill("{confirmed} of {total}", {"confirmed": 3, "total": 4}, used) == "3 of 4"
    assert used == {"confirmed", "total"}


def test_fill_leaves_css_braces_alone():
    assert n._fill("body{margin:0}", {"confirmed": 3}) == "body{margin:0}"


def test_report_does_not_repeat_a_table_the_narrative_placed(run_dir):
    cfg_path = _config(run_dir, report={
        "title": "t",
        "blocks": [{"slot": "findings", "title": "Self-ligations",
                    "html": "<p>here they are</p>{table_empty}"}]})
    n.run(cfg_path)
    page = Path(n.load_config(cfg_path).out("_report.html")).read_text()
    assert "Self-ligations" in page
    assert page.count("identity to backbone") == 1


def test_report_emits_the_table_when_the_narrative_does_not(run_dir):
    n.run(_config(run_dir))
    page = Path(n.load_config(_config(run_dir)).out("_report.html")).read_text()
    assert page.count("identity to backbone") == 1


# --------------------------------------------------------------------------- #
# Reference stems that are not designed plasmids
# --------------------------------------------------------------------------- #
def test_vectors_parses_a_comma_separated_string():
    assert n.Config(vector="pMUZ358_8,bMUZ358_8").vectors == {"pMUZ358_8", "bMUZ358_8"}


def test_vectors_accepts_a_list():
    assert n.Config(vector=["pMUZ358_8", "bMUZ358_8"]).vectors == {"pMUZ358_8", "bMUZ358_8"}


def test_vectors_accepts_a_single_stem():
    assert n.Config(vector="pMUZ358_8").vectors == {"pMUZ358_8"}


def test_vectors_strips_whitespace_and_empty_entries():
    assert n.Config(vector=" a , , b ").vectors == {"a", "b"}


def test_vectors_is_empty_when_unset():
    assert n.Config().vectors == set()


def _add_reference(run_dir, pool, stem, seq, reads):
    """Add one more reference to a pool of the synthetic run, as staging it would."""
    root = run_dir / "run"
    (root / "fasta" / f"{stem}.fasta").write_text(f">{stem}\n{seq}\n")
    out = root / pool / pool
    refs = sorted(p.name.split(".fasta.")[0]
                  for p in out.glob("*.consensus_with_prior.fastq"))
    counts = {r: 100 for r in refs}
    counts[stem] = reads
    _log(out / f"{pool}.log", refs + [stem], counts)
    for which in ("with_prior", "without_prior"):
        _fastq(out / f"{stem}.fasta.consensus_{which}.fastq", seq)


def test_qc_scores_neither_stem_as_a_design(run_dir):
    """Both the parental vector and the bare backbone are reported, not scored."""
    _add_reference(run_dir, "p1-1", "backbone_only", BACKBONE, 300)
    cfg = n.load_config(_config(run_dir, vector=["vector", "backbone_only"]))
    df, _ = n.qc(cfg)
    rows = {r["reference"]: r for _, r in df.iterrows()}
    assert bool(rows["backbone_only"]["is_vector"])
    assert rows["backbone_only"]["verdict"] == "VECTOR_PRESENT"
    assert bool(rows["vector"]["is_vector"])
    # the designs are untouched
    assert not bool(rows["d1"]["is_vector"]) and rows["d1"]["verdict"] == "PASS"


def test_a_staged_backbone_is_scored_as_a_design_when_it_is_not_declared(run_dir):
    """The regression the list exists to prevent: one stem declared, the other scored."""
    _add_reference(run_dir, "p1-1", "backbone_only", BACKBONE, 300)
    cfg = n.load_config(_config(run_dir, vector="vector"))
    df, _ = n.qc(cfg)
    row = df[df["reference"] == "backbone_only"].iloc[0]
    assert not bool(row["is_vector"])
    assert not row["verdict"].startswith("VECTOR_")


def test_cassette_qc_skips_every_declared_stem(run_dir):
    _add_reference(run_dir, "p1-1", "backbone_only", BACKBONE, 300)
    cfg = n.load_config(_config(run_dir, vector=["vector", "backbone_only"]))
    n.qc(cfg)
    df = n.cassette_qc(cfg)
    assert set(df["reference"]) & {"vector", "backbone_only"} == set()


def test_empty_backbone_skips_every_declared_stem(run_dir):
    """A staged backbone reference is not itself a self-ligation candidate."""
    _add_reference(run_dir, "p1-1", "backbone_only", BACKBONE, 300)
    cfg = n.load_config(_config(run_dir, vector=["vector", "backbone_only"]))
    df = n.empty_backbone(cfg)
    assert "backbone_only" not in set(df["reference"])
    # and the real self-ligation is still caught, which is what this test guards
    assert set(df[df["empty_backbone"] == "yes"]["reference"]) == {"d3"}


def test_rescue_does_not_treat_a_declared_stem_as_a_design_in_play(run_dir):
    _add_reference(run_dir, "p1-1", "backbone_only", BACKBONE, 300)
    cfg = n.load_config(_config(run_dir, vector=["vector", "backbone_only"]))
    df = n.rescue(cfg)
    assert "backbone_only" not in set(df["design"])


# --------------------------------------------------------------------------- #
# Staging
# --------------------------------------------------------------------------- #
@pytest.fixture
def staged(run_dir, tmp_path):
    """A nanopore sheet and a plasmid directory for stage() to build from."""
    (run_dir / "nanopore.csv").write_text(
        "nanopore_name,plasmid_mix\np1-1,\"[1,2,]\"\np1-2,\"[3,4,]\"\n")
    plasmids = run_dir / "plasmids"
    plasmids.mkdir()
    for i in SPACERS:
        (plasmids / f"d{i}.fasta").write_text(f">d{i}\n{_insert(i) + BACKBONE}\n")
    (run_dir / "template" / "parental.fasta").write_text(">parental\n" + BACKBONE * 2 + "\n")
    return run_dir


def _stage_config(staged, extra, out):
    return _config(staged, stage={
        "sheet": "nanopore.csv", "pool_col": "nanopore_name", "mix_col": "plasmid_mix",
        "plasmids": "plasmids", "extra": extra,
        "prefix": "/n/data/lib/", "out": str(out)})


def test_stage_writes_one_row_per_reference_per_pool(staged, tmp_path):
    out = tmp_path / "src1"
    cfg = n.load_config(_stage_config(staged, ["template/backbone.fasta"], out))
    df = n.stage(cfg, copy_fastq=False)
    assert len(df) == 2 * (2 + 1)
    assert sorted(df["group_name"].unique()) == ["p1-1", "p1-2"]


def test_stage_gives_every_pool_each_extra_reference(staged, tmp_path):
    out = tmp_path / "src2"
    cfg = n.load_config(_stage_config(
        staged, ["template/backbone.fasta", "template/parental.fasta"], out))
    df = n.stage(cfg, copy_fastq=False)
    for pool in ("p1-1", "p1-2"):
        refs = {Path(r).stem for r in df[df["group_name"] == pool]["ref_fname"]}
        assert {"backbone", "parental"} <= refs


def test_stage_bakes_the_cluster_prefix_into_the_paths(staged, tmp_path):
    out = tmp_path / "src3"
    cfg = n.load_config(_stage_config(staged, [], out))
    df = n.stage(cfg, copy_fastq=False)
    assert df["ref_fname"].iloc[0] == "/n/data/lib/fasta/d1.fasta"
    assert df["fastq_fname"].iloc[0] == "/n/data/lib/fastq/p1-1.fastq.gz"


def test_stage_copies_each_referenced_fasta(staged, tmp_path):
    out = tmp_path / "src4"
    cfg = n.load_config(_stage_config(staged, ["template/backbone.fasta"], out))
    n.stage(cfg, copy_fastq=False)
    staged_fastas = {p.name for p in (out / "fasta").glob("*.fasta")}
    assert staged_fastas == {"d1.fasta", "d2.fasta", "d3.fasta", "d4.fasta", "backbone.fasta"}


def test_stage_requires_a_stage_block(run_dir):
    cfg = n.load_config(_config(run_dir))
    with pytest.raises(ValueError, match="stage"):
        n.stage(cfg)


def test_stage_is_not_part_of_run(staged, tmp_path):
    """Staging happens before sequencing, so run() must not perform it."""
    out = tmp_path / "src5"
    cfg_path = _stage_config(staged, ["template/backbone.fasta"], out)
    n.run(cfg_path)
    assert not out.exists()


# --------------------------------------------------------------------------- #
# Staging a pool that holds more than one library
# --------------------------------------------------------------------------- #
@pytest.fixture
def mixed(staged, tmp_path):
    """A second library beside the first, and a sheet whose pools draw on both."""
    other = tmp_path / "other_plasmids"
    other.mkdir()
    for i in SPACERS:
        (other / f"x{i}.fasta").write_text(f">x{i}\n{_insert(i) + BACKBONE}\n")
    (staged / "nanopore.csv").write_text(
        "nanopore_name,plasmid_mix\n"
        'p1-1,"[1,2,]"\n'
        'p1-2,"[3,x4,]"\n')
    return staged, other


def _mixed_config(staged, other, out, **stage_extra):
    block = {
        "sheet": "nanopore.csv", "pool_col": "nanopore_name", "mix_col": "plasmid_mix",
        "plasmids": "plasmids", "extra": [],
        "libraries": {"x": {"plasmids": str(other), "name_format": "x{n}"}},
        "prefix": "/n/data/lib/", "out": str(out)}
    block.update(stage_extra)
    return _config(staged, stage=block)


def _refs(df, pool):
    return {Path(r).stem for r in df[df["group_name"] == pool]["ref_fname"]}


def test_stage_draws_a_prefixed_entry_from_its_own_library(mixed, tmp_path):
    """A letter in front of a mix entry names the library it came from."""
    staged, other = mixed
    out = tmp_path / "mix1"
    df = n.stage(n.load_config(_mixed_config(staged, other, out)), copy_fastq=False)
    assert _refs(df, "p1-1") == {"d1", "d2"}
    assert _refs(df, "p1-2") == {"d3", "x4"}
    assert (out / "fasta" / "x4.fasta").read_text() == (other / "x4.fasta").read_text()


def test_stage_reads_a_colony_suffix_as_the_same_plasmid(mixed, tmp_path):
    """Two colonies of one design are one sequence, so they are one reference."""
    staged, other = mixed
    (staged / "nanopore.csv").write_text(
        'nanopore_name,plasmid_mix\np1-1,"[1,2,]"\np1-2,"[3c2,x4c1,]"\n')
    out = tmp_path / "mix2"
    df = n.stage(n.load_config(_mixed_config(staged, other, out)), copy_fastq=False)
    assert _refs(df, "p1-2") == {"d3", "x4"}


def test_stage_does_not_read_a_colony_suffix_as_another_design(mixed, tmp_path):
    """`705c1` is one design, not 705 and 1; a digit scan would make it two."""
    staged, other = mixed
    (staged / "nanopore.csv").write_text(
        'nanopore_name,plasmid_mix\np1-1,"[1c1,]"\n')
    out = tmp_path / "mix3"
    df = n.stage(n.load_config(_mixed_config(staged, other, out)), copy_fastq=False)
    assert _refs(df, "p1-1") == {"d1"}
    assert len(df) == 1


def test_stage_stops_on_a_mix_entry_it_cannot_read(mixed, tmp_path):
    """Staging the wrong reference silently is worse than not staging at all."""
    staged, other = mixed
    (staged / "nanopore.csv").write_text(
        'nanopore_name,plasmid_mix\np1-1,"[1,well 2 spoiled,]"\n')
    out = tmp_path / "mix4"
    cfg = n.load_config(_mixed_config(staged, other, out))
    with pytest.raises(ValueError, match="well 2 spoiled"):
        n.stage(cfg, copy_fastq=False)


def test_stage_stops_on_a_library_it_does_not_know(mixed, tmp_path):
    staged, other = mixed
    (staged / "nanopore.csv").write_text(
        'nanopore_name,plasmid_mix\np1-1,"[1,z2,]"\n')
    out = tmp_path / "mix5"
    cfg = n.load_config(_mixed_config(staged, other, out))
    with pytest.raises(ValueError, match="stage.libraries"):
        n.stage(cfg, copy_fastq=False)


def test_stage_renames_an_aliased_entry(mixed, tmp_path):
    """A design the bench counts by sheet position, not by its own number."""
    staged, other = mixed
    (staged / "nanopore.csv").write_text(
        'nanopore_name,plasmid_mix\np1-1,"[1,x9c2,]"\n')
    out = tmp_path / "mix6"
    cfg = n.load_config(_mixed_config(staged, other, out, aliases={"x9": "x4"}))
    df = n.stage(cfg, copy_fastq=False)
    assert _refs(df, "p1-1") == {"d1", "x4"}


def test_stage_gives_an_extra_only_to_the_pools_it_names(mixed, tmp_path):
    """A pool that cannot hold the other library's backbone is not given it."""
    staged, other = mixed
    out = tmp_path / "mix7"
    cfg = n.load_config(_mixed_config(
        staged, other, out,
        extra=["template/backbone.fasta"],
        extra_by_pool={"p1-2": ["template/parental.fasta"]}))
    df = n.stage(cfg, copy_fastq=False)
    assert "parental" not in _refs(df, "p1-1")
    assert "parental" in _refs(df, "p1-2")
    assert {"backbone"} <= _refs(df, "p1-1") and {"backbone"} <= _refs(df, "p1-2")


def test_stage_stops_when_one_pool_names_a_reference_twice(mixed, tmp_path):
    """Two identical references in a pool cannot be told apart by any caller."""
    staged, other = mixed
    (staged / "nanopore.csv").write_text(
        'nanopore_name,plasmid_mix\np1-1,"[1,1c2,]"\n')
    out = tmp_path / "mix8"
    cfg = n.load_config(_mixed_config(staged, other, out))
    with pytest.raises(ValueError, match="twice"):
        n.stage(cfg, copy_fastq=False)


# --------------------------------------------------------------------------- #
# Scoring a pool that holds more than one library
# --------------------------------------------------------------------------- #
# 40 bp longer than BACKBONE, the way two vectors of one series differ: close
# enough that every reference still anchors, far enough that using the wrong
# one moves the insert boundary well into the vector.
BACKBONE2 = BACKBONE[:400] + "ACGTTGCAACGTTGCAACGTTGCAACGTTGCAACGTTGCA" + BACKBONE[400:]
NSPACERS = {1: "TTACCGGTTAACCGGTTAAC", 2: "GGTTAACCGGTTAACCGGTT"}

# a second library: its own backbone, a bare-spacer cassette, its own sheet
NLIB = {
    "match": "^n",
    "backbone": "template/backbone2.fasta",
    "cassette": {
        "elements": [{"name": "spacer", "kind": "variable", "critical": True}],
        "windows": [{"name": "insert", "pad": 0},
                    {"name": "flank30", "pad": 30, "verdict": "flank"}],
        "n_control": 3, "control_anchor": 20,
    },
    "designs": {"sheet": "ngRNA.csv", "id_regex": r"NLIB\.(\d+)", "name_format": "n{n}"},
}


@pytest.fixture
def two_lib(run_dir):
    """The first library's run with a second library's plasmids in pool p1-1.

    n1 and n2 are built on a backbone 40 bp longer than the first library's and
    their insert is a bare spacer, so the run's own backbone would put the
    insert boundary 40 bp into the vector and the run's own cassette would look
    for a scaffold that is not there.
    """
    (run_dir / "template" / "backbone2.fasta").write_text(">bb2\n" + BACKBONE2 + "\n")
    fasta = run_dir / "run" / "fasta"
    refs = {}
    for i, spacer in NSPACERS.items():
        refs[f"n{i}"] = spacer + BACKBONE2
        (fasta / f"n{i}.fasta").write_text(f">n{i}\n{refs[f'n{i}']}\n")

    out = run_dir / "run" / "p1-1" / "p1-1"
    _log(out / "p1-1.log", ["d1", "d2", "n1", "n2", "vector"],
         {"d1": 120, "d2": 110, "n1": 80, "n2": 70, "vector": 2})
    for i in NSPACERS:
        for which in ("with_prior", "without_prior"):
            _fastq(out / f"n{i}.fasta.consensus_{which}.fastq", refs[f"n{i}"])

    with open(run_dir / "ngRNA.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["ID", "Edit", "Insert"])
        for i, spacer in NSPACERS.items():
            w.writerow([f"NLIB.{i}.gene.spacer", "", spacer])
    return run_dir


def _two_lib_cfg(two_lib, **overrides):
    return n.load_config(_config(two_lib, libraries={"ngRNA": NLIB}, **overrides))


def _row(rows, reference, pool="p1-1"):
    return next(r for r in rows if r["reference"] == reference and r["group_name"] == pool)


def _read(cfg, suffix):
    with open(cfg.out(f"_{suffix}.csv"), newline="") as f:
        return list(csv.DictReader(f))


def test_library_of_matches_a_reference_to_its_library(two_lib):
    cfg = _two_lib_cfg(two_lib)
    assert cfg.library_of("n1").name == "ngRNA"


def test_library_of_falls_back_to_the_runs_own_library(two_lib):
    cfg = _two_lib_cfg(two_lib)
    assert cfg.library_of("d1").name == ""
    assert cfg.library_of("d1").backbone == "template/backbone.fasta"


def test_backbone_seq_follows_the_reference_not_the_run(two_lib):
    cfg = _two_lib_cfg(two_lib)
    assert len(cfg.backbone_seq("n1")) == len(BACKBONE2)
    assert len(cfg.backbone_seq("d1")) == len(BACKBONE)


def test_qc_takes_the_insert_boundary_from_the_right_backbone(two_lib):
    cfg = _two_lib_cfg(two_lib)
    n.qc(cfg)
    row = _row(_read(cfg, "qc"), "n1")
    assert row["expected_insert"] == NSPACERS[1]
    assert row["insert_match"] == "yes" and row["verdict"] == "PASS"


def test_qc_on_the_runs_backbone_would_read_vector_as_insert(two_lib):
    """Without the library block the same reference is scored 40 bp too wide."""
    cfg = n.load_config(_config(two_lib))
    n.qc(cfg)
    row = _row(_read(cfg, "qc"), "n1")
    assert len(row["expected_insert"]) == len(NSPACERS[1]) + 40


def test_qc_still_scores_the_runs_own_library(two_lib):
    cfg = _two_lib_cfg(two_lib)
    n.qc(cfg)
    assert _row(_read(cfg, "qc"), "d1")["expected_insert"] == _insert(1)


def test_cassette_qc_scores_a_second_library_with_its_own_cassette(two_lib):
    cfg = _two_lib_cfg(two_lib)
    n.qc(cfg)
    row = _row(n.cassette_qc(cfg).to_dict("records"), "n1")
    assert row["status"] == "scored"
    assert row["insert_len"] == len(NSPACERS[1])
    assert row["spacer_len"] == len(NSPACERS[1])
    assert row["spacer_errors"] == 0


def test_cassette_qc_cannot_score_a_second_library_on_the_runs_cassette(two_lib):
    """The run's cassette needs a scaffold the second library does not have."""
    cfg = n.load_config(_config(two_lib))
    n.qc(cfg)
    row = _row(n.cassette_qc(cfg).to_dict("records"), "n1")
    assert row["status"] == "no_scaffold_in_design"


def test_cassette_qc_keeps_every_librarys_columns(two_lib):
    cfg = _two_lib_cfg(two_lib)
    n.qc(cfg)
    n.cassette_qc(cfg)
    cols = _read(cfg, "cassette_qc")[0].keys()
    for name in ("spacer_errors", "scaffold_errors", "ext_errors", "flank30_errors"):
        assert name in cols


def test_designs_read_each_library_from_its_own_sheet(two_lib):
    lib = n.designs(_two_lib_cfg(two_lib))
    assert lib["d1"]["elements"]["ext"] == EXTS[1]
    assert lib["n1"]["elements"] == {"spacer": NSPACERS[1],
                                     "insert": NSPACERS[1], "flank30": NSPACERS[1]}
    assert lib["n1"]["oligo_id"] == "NLIB.1.gene.spacer"


def test_a_library_without_a_sheet_contributes_no_designs(two_lib):
    spec = {k: v for k, v in NLIB.items() if k != "designs"}
    cfg = n.load_config(_config(two_lib, libraries={"ngRNA": spec}))
    assert "n1" not in n.designs(cfg)


def test_load_config_names_the_library_whose_cassette_is_empty(two_lib):
    spec = {**NLIB, "cassette": {"windows": []}}
    with pytest.raises(ValueError, match=r"libraries\.ngRNA\.cassette\.elements"):
        n.load_config(_config(two_lib, libraries={"ngRNA": spec}))


def test_a_library_inherits_what_it_does_not_override(two_lib):
    cfg = n.load_config(_config(two_lib, libraries={"ngRNA": {"match": "^n"}}))
    lib = cfg.library_of("n1")
    assert lib.backbone == "template/backbone.fasta"
    assert [e.name for e in lib.cassette.elements] == ["spacer", "scaffold", "ext"]


# --------------------------------------------------------------------------- #
# Reading a planner cell that names its library
# --------------------------------------------------------------------------- #
def _sheet_cfg(run_dir, plate_text, **stage_extra):
    (run_dir / "plate2.csv").write_text(plate_text)
    stage = {"libraries": {"n": {"name_format": "n{n}"}}, "default_library": ""}
    stage.update(stage_extra)
    plate = {"sheet": "plate2.csv", "rows": "AB", "n_cols": 2,
             "block_regex": r"96-well\s+(\d+)", "pool_format": "p{plate}-{row_index}"}
    return n.load_config(_config(run_dir, plate=plate, stage=stage))


def test_platemap_reads_a_cell_that_names_its_library(run_dir):
    cfg = _sheet_cfg(run_dir, "96-well 1,1,2\nA,1,n2\nB,3,4\n")
    assert n.platemap(cfg)[1][(1, "A", 2)] == "n2"


def test_platemap_reads_a_colony_suffix_as_one_design(run_dir):
    cfg = _sheet_cfg(run_dir, "96-well 1,1,2\nA,1,2c2\nB,3,4\n")
    grid = n.platemap(cfg)[1]
    assert grid[(1, "A", 2)] == "d2"
    assert n.platemap(cfg)[0]["d2"] == [(1, "A", 2)]


def test_platemap_skips_a_cell_that_names_no_design(run_dir):
    cfg = _sheet_cfg(run_dir, "96-well 1,1,2\nA,1,#REF!\nB,3,4\n")
    assert (1, "A", 2) not in n.platemap(cfg)[1]


def test_platemap_applies_an_alias(run_dir):
    cfg = _sheet_cfg(run_dir, "96-well 1,1,2\nA,1,705\nB,3,4\n",
                     aliases={"705": "d2"})
    assert n.platemap(cfg)[1][(1, "A", 2)] == "d2"


def test_pool_lookup_reads_an_entry_that_names_its_library(run_dir):
    (run_dir / "repick.csv").write_text(
        'nanopore_name,plasmid_mix\ngathered,"[1,n2,]"\n')
    plate = {"sheet": "plate.csv", "rows": "AB", "n_cols": 2,
             "block_regex": r"96-well\s+(\d+)", "pool_format": "p{plate}-{row_index}",
             "pools": {"sheet": "repick.csv"}}
    cfg = n.load_config(_config(run_dir, plate=plate,
                                stage={"libraries": {"n": {"name_format": "n{n}"}},
                                       "default_library": ""}))
    assert n.pool_lookup(cfg) == {"d1": "gathered", "n2": "gathered"}


def test_pool_lookup_does_not_split_a_colony_suffix_into_two_designs(run_dir):
    """A bare digit scan reads 'd1c2' as designs 1 and 2."""
    (run_dir / "repick.csv").write_text(
        'nanopore_name,plasmid_mix\ngathered,"[1c2,]"\n')
    plate = {"sheet": "plate.csv", "rows": "AB", "n_cols": 2,
             "block_regex": r"96-well\s+(\d+)", "pool_format": "p{plate}-{row_index}",
             "pools": {"sheet": "repick.csv"}}
    cfg = n.load_config(_config(run_dir, plate=plate))
    assert n.pool_lookup(cfg) == {"d1": "gathered"}


def test_empty_backbone_does_not_call_a_full_length_short_insert(two_lib):
    """A 20 nt spacer is inside a flat +/-60 bp of its own backbone."""
    cfg = _two_lib_cfg(two_lib)
    rows = n.empty_backbone(cfg).to_dict("records")
    assert not [r for r in rows if r["reference"].startswith("n")]


def test_empty_backbone_still_calls_a_self_ligated_short_insert(two_lib):
    """n2's consensus is its backbone and nothing else."""
    out = two_lib / "run" / "p1-1" / "p1-1"
    for which in ("with_prior", "without_prior"):
        _fastq(out / f"n2.fasta.consensus_{which}.fastq", BACKBONE2)
    row = _row(n.empty_backbone(_two_lib_cfg(two_lib)).to_dict("records"), "n2")
    assert row["empty_backbone"] == "yes" and row["len_delta"] == -len(NSPACERS[2])


def test_well_label_is_the_number_alone_on_a_one_library_run(run_dir):
    cfg = n.load_config(_config(run_dir))
    assert n.well_label(cfg, "eMUZ380_384") == "384"


def test_well_label_keeps_the_library_letter_on_a_mixed_run(two_lib):
    cfg = _two_lib_cfg(two_lib)
    assert n.well_label(cfg, "nMUZ380_199") == "n199"
    assert n.well_label(cfg, "eMUZ380_199") == "e199"


# --------------------------------------------------------------------------- #
# An extra 5' G, the identity of a swapped well, and how sure a call is
# --------------------------------------------------------------------------- #
def test_an_extra_5g_is_a_mismatch_until_the_run_accepts_it():
    ref = _insert(1) + BACKBONE
    con = "G" + ref                      # the insert cloned one G longer
    strict = n._compare(ref, con, len(_insert(1)), 30)
    assert strict["insert_match"] == "no"
    assert strict["insert_diffs"] == "indel(+1)"
    loose = n._compare(ref, con, len(_insert(1)), 30, accept_extra_5g=True)
    assert loose["insert_match"] == "extra_5g"
    assert loose["insert_diffs"] == "extra 5' G"
    assert loose["observed_insert"] == "G" + _insert(1)


def test_accepting_an_extra_5g_does_not_excuse_any_other_difference():
    ref = _insert(1) + BACKBONE
    # a G at the 5' end and a substitution further in is still a failure
    bad = "G" + _insert(1)[:-3] + "AAA" + BACKBONE
    out = n._compare(ref, bad, len(_insert(1)), 30, accept_extra_5g=True)
    assert out["insert_match"] == "no"


def test_an_accepted_extra_5g_reads_as_confirmed_through_the_run(run_dir):
    out = run_dir / "run" / "p1-1" / "p1-1"
    for which in ("with_prior", "without_prior"):
        _fastq(out / f"d1.fasta.consensus_{which}.fastq", "G" + _insert(1) + BACKBONE)
    cfg = n.load_config(_config(run_dir, accept_extra_5g=True))
    n.run(_config(run_dir, accept_extra_5g=True), stages=["qc"])
    with open(cfg.out("_qc.csv"), newline="") as f:
        row = {r["reference"]: r for r in csv.DictReader(f)}["d1"]
    assert row["insert_match"] == "extra_5g"
    assert row["verdict"].startswith("PASS")
    assert row["verdict"] == "PASS(EXTRA_5G)"   # flagged, never silently lost
    assert n.bucket(dict(row, picked="yes", junction_verdict="clean",
                         pool="p1-1", design="d1"), cfg.cassette, set()) == "PASS(+5'G)"


def test_identify_names_the_design_a_swapped_well_actually_holds(run_dir):
    # d2's well holds d1's plasmid, exactly: a swap, not a sequencing error
    out = run_dir / "run" / "p1-1" / "p1-1"
    for which in ("with_prior", "without_prior"):
        _fastq(out / f"d2.fasta.consensus_{which}.fastq", _insert(1) + BACKBONE)
    cfg = n.load_config(_config(run_dir))
    n.run(_config(run_dir), stages=["qc", "identify"])
    with open(cfg.out("_identity.csv"), newline="") as f:
        rows = {r["reference"]: r for r in csv.DictReader(f)}
    assert rows["d2"]["kind"] == "swap"
    assert rows["d2"]["holds"] == "d1"
    assert rows["d2"]["nearest_dist"] == "0"
    assert rows["d2"]["offset"] == "-1"       # the design one below it on the plate


def test_identify_calls_a_point_error_its_own_design_not_a_swap(run_dir):
    # the stock fixture's d2 differs from its design by one base
    cfg = n.load_config(_config(run_dir))
    n.run(_config(run_dir), stages=["qc", "identify"])
    with open(cfg.out("_identity.csv"), newline="") as f:
        rows = {r["reference"]: r for r in csv.DictReader(f)}
    assert rows["d2"]["kind"] == "own design, with errors"
    assert rows["d2"]["holds"] == ""
    assert rows["d2"]["own_dist"] == "1"


def test_a_named_swap_and_an_unnamed_one_are_different_statuses(run_dir):
    cfg = n.load_config(_config(run_dir))
    row = {"picked": "yes", "verdict": "FAIL_WRONG_INSERT", "junction_verdict": "spacer",
           "pool": "p1-1", "design": "d2"}
    assert n.bucket(row, cfg.cassette, set()) == "WRONG_INSERT"
    assert n.bucket(dict(row, holds="d1"), cfg.cassette, set()) == "SWAPPED"


@pytest.mark.parametrize("assigned,artifact,want", [
    (120, "", "high"),          # deep and uncontested
    (30, "", "medium"),         # callable, but thin
    (5, "", "low"),             # below the calling floor
    (120, "uncertain", "medium"),   # deep, but the artifact check would not settle it
    (30, "uncertain", "low"),       # thin and unsettled
])
def test_confidence_grades_on_depth_and_whether_a_difference_was_settled(
        run_dir, assigned, artifact, want):
    cfg = n.load_config(_config(run_dir))
    assert n.confidence({"assigned": assigned, "artifact_call": artifact},
                        cfg.thresholds) == want


def test_every_status_has_a_colour_a_label_and_a_css_rule():
    keys = [k for k, _, _, _ in n.STATUS]
    assert len(keys) == len(set(keys))
    css = n.css_status()
    for key, colour, label, rule in n.STATUS:
        assert colour.startswith("#") and label
        # a colour on a plate map is a claim about a plasmid, so every one of
        # them carries the rule that put a well there, not just a short label
        assert len(rule) > len(label) and rule.rstrip().endswith(".")
        assert f"td.s-{n._cls(key)}{{background:{colour}}}" in css
    assert set(n.CMAP) == set(keys) == set(n.SLABEL) == set(n.SRULE)


def test_a_well_no_colony_went_into_is_never_called_a_swap(run_dir):
    # d4 is the fixture's never-picked well.  Give its reference a consensus that
    # matches d1 exactly: in a pool that is bleed-through, not a mislabelled clone.
    out = run_dir / "run" / "p1-2" / "p1-2"
    for which in ("with_prior", "without_prior"):
        _fastq(out / f"d4.fasta.consensus_{which}.fastq", _insert(1) + BACKBONE)
    cfg = n.load_config(_config(run_dir))
    n.run(_config(run_dir), stages=["qc", "identify"])
    with open(cfg.out("_identity.csv"), newline="") as f:
        rows = {r["reference"]: r for r in csv.DictReader(f)}
    assert rows["d4"]["kind"] == "pool-mate read into an empty well"
    assert rows["d4"]["holds"] == ""       # nothing is in it to be mislabelled
    assert rows["d4"]["nearest"] == "d1"   # but say where the reads came from


def test_an_unknown_verdict_is_never_counted_as_a_pass(run_dir):
    # a design on the plate sheet that no pool ever staged gets NOT_IN_RUN, and
    # falling through to PASS would claim a plasmid that was never sequenced
    cfg = n.load_config(_config(run_dir))
    row = {"picked": "yes", "verdict": "NOT_IN_RUN", "junction_verdict": "",
           "pool": "p1-1", "design": "d9"}
    assert n.bucket(row, cfg.cassette, set()) == "CHECK_MANUALLY"
    assert n.bucket(dict(row, verdict="PASS"), cfg.cassette, set()) == "PASS"


def test_the_worklist_says_to_keep_a_well_that_holds_another_design(run_dir):
    out = run_dir / "run" / "p1-1" / "p1-1"
    for which in ("with_prior", "without_prior"):
        _fastq(out / f"d2.fasta.consensus_{which}.fastq", _insert(1) + BACKBONE)
    cfg = n.load_config(_config(run_dir))
    n.run(_config(run_dir))
    with open(cfg.out("_worklist.csv"), newline="") as f:
        row = [r for r in csv.DictReader(f) if r["design"] == "d2"][0]
    # not "error in spacer": that would send the bench back to the same colony
    assert "holds d1" in row["issue"]
    assert "keep and relabel" in row["issue"]


# --------------------------------------------------------------------------- #
# combine(): several runs, one answer per design
# --------------------------------------------------------------------------- #
def _combine_config(tmp_path, **extra):
    tmp_path = Path(tmp_path)
    spec = {"name": "test project", "out_dir": "out", "prefix": "proj",
            "combine": {"runs": [{"config": "config.json", "label": "run one"}],
                        "rows": "AB", "n_cols": 2, **extra}}
    path = tmp_path / "combine.json"
    path.write_text(json.dumps(spec))
    return str(path)


def test_combine_answers_once_per_design_over_the_whole_library(done):
    cfg, _ = done
    n.run(_combine_config(cfg.base))
    out = n.load_config(_combine_config(cfg.base))
    with open(out.out("_by_design.csv"), newline="") as f:
        rows = {r["design"]: r for r in csv.DictReader(f)}
    # the denominator is the oligo sheet, so every design is present
    assert set(rows) == {"d1", "d2", "d3", "d4"}
    assert rows["d1"]["status"] == "PASS"
    assert rows["d4"]["status"] == "NOT_PICKED"
    assert rows["d1"]["run"] == "run one"
    assert rows["d1"]["source_well"]            # it says where to pipette from


def test_combine_writes_the_plates_to_build_and_the_library_as_it_stands(done):
    cfg, _ = done
    n.run(_combine_config(cfg.base))
    out = n.load_config(_combine_config(cfg.base))
    built = Path(out.out("_generated.html")).read_text()
    every = Path(out.out("_attempted.html")).read_text()

    def wells(page):
        return re.findall(r'<td class="s-(\w+)" data-k="([^"]+)"', page)

    # the plates to build hold only what was confirmed
    assert {s for s, _ in wells(built)} == {"pass"}
    assert len(wells(built)) == 1
    # the other page holds the whole library, failures in place
    assert len(wells(every)) == 4
    assert {s for s, _ in wells(every)} > {"pass"}
    # and each page's key names only the colours that page draws
    for page in (built, every):
        drawn = {s for s, _ in wells(page)}
        for key, _, label, _ in n.STATUS:
            assert (f"</i>{label}</span>" in page) == (n._cls(key) in drawn)


def test_combine_needs_runs_to_combine(tmp_path):
    (tmp_path / "bare.json").write_text(json.dumps(
        {"name": "x", "out_dir": "out", "prefix": "x", "combine": {"runs": []},
         "cassette": {"elements": [{"name": "spacer", "kind": "variable"}]}}))
    with pytest.raises(ValueError, match="combine.runs"):
        n.combine(n.load_config(tmp_path / "bare.json"))


# --------------------------------------------------------------------------- #
# What the colours and the ticks mean, said on the page itself
# --------------------------------------------------------------------------- #
def test_definitions_quote_the_run_s_own_cut_offs_not_the_defaults():
    # a run that moves a threshold has to publish the one it used, or the rule
    # printed beside a colour is a rule no well was actually judged by
    d = n.definitions({"min_reads": 4, "good_reads": 40, "amb_frac": 0.25,
                       "backbone_identity": 0.97}, anchor=25)
    rules = {k: r for k, _, _, r in d["status"]}
    assert "40 reads" in rules["PASS"] and "25 bp" in rules["PASS"]
    assert "25%" in rules["PASS"]
    assert "4 and 40 reads" in rules["PASS(flagged)"]
    assert "4 reads" in rules["LOW_READS"]
    assert "97.0%" in rules["EMPTY_BACKBONE"]
    # and the confidence grades quote the same numbers
    conf = {g: r for g, _, r in d["confidence"]}
    assert "40 reads" in conf["high"] and "4 reads" in conf["low"]


def test_every_page_carries_the_rule_behind_each_colour_it_draws(done):
    cfg, _ = done
    page = Path(cfg.out("_report.html")).read_text()
    drawn = set(re.findall(r'<td class="s-(\w+)" data-k=', page))
    rules = n.definitions(cfg.thresholds, anchor=cfg.cassette.anchor)["status"]
    for key, _, _, rule in rules:
        # the rule is on the page exactly when that colour is on the plate map
        assert (rule in page) == (n._cls(key) in drawn), key
    # and the tick is explained rather than left as decoration
    assert "Drawn as three dots." in page
    assert "how much evidence stands behind" in page


def test_the_tick_is_drawn_from_the_confidence_not_hard_coded(done):
    cfg, _ = done
    page = Path(cfg.out("_report.html")).read_text()
    # one CSS rule per grade, drawn as the dots the legend promises: a CSS hex
    # escape here is also a Python octal escape, and the page renders a digit
    for grade, dots in (("high", "\u2022" * 3), ("medium", "\u2022" * 2),
                        ("low", "\u2022")):
        assert f".dots.d-{grade}::before{{content:'{dots}'}}" in page


# --------------------------------------------------------------------------- #
# How sure we are of the design a swapped well turned out to hold
# --------------------------------------------------------------------------- #
def test_two_nearest_reports_the_runner_up_behind_an_exact_hit():
    pool = {"AAAACCCCGGGG": "d1", "AAAACCCCGGGT": "d2", "TTTTTTTTTTTT": "d3"}
    hit, dist, margin = n._two_nearest("AAAACCCCGGGG", pool)
    assert (hit, dist) == ("d1", 0)
    assert margin == 1          # d2 is one base behind, so the call is not clean


def test_two_nearest_says_nothing_sits_behind_a_lone_member():
    hit, dist, margin = n._two_nearest("AAAACCCCGGGG", {"AAAACCCCGGGG": "d1"})
    assert (hit, dist, margin) == ("d1", 0, None)


@pytest.mark.parametrize("reads,margin,want", [
    (500, 9, "high"),            # deep, and nothing else comes close
    (500, None, "high"),         # nothing else in the library to compete
    (500, 1, "medium"),          # deep, but a second design fits just as well
    (20, 9, "medium"),           # unambiguous, but thin
    (3, 9, "low"),               # exact match, too few reads to act on
])
def test_a_swap_is_graded_on_depth_and_on_what_else_could_fit(reads, margin, want):
    th = {"min_reads": 10, "good_reads": 100}
    assert n.hold_confidence(reads, margin, th) == want


def test_identify_grades_the_identity_it_hands_the_bench(run_dir):
    # d2's well holds d1's plasmid exactly, on the fixture's read depth
    out = run_dir / "run" / "p1-1" / "p1-1"
    for which in ("with_prior", "without_prior"):
        _fastq(out / f"d2.fasta.consensus_{which}.fastq", _insert(1) + BACKBONE)
    cfg = n.load_config(_config(run_dir))
    n.run(_config(run_dir), stages=["qc", "identify"])
    with open(cfg.out("_identity.csv"), newline="") as f:
        rows = {r["reference"]: r for r in csv.DictReader(f)}
    assert rows["d2"]["holds"] == "d1"
    assert rows["d2"]["holds_confidence"] in {"high", "medium", "low"}
    assert rows["d2"]["runner_up"]          # how far the next design sits


def test_a_well_that_holds_nothing_is_graded_not_at_all(run_dir):
    # the stock fixture's d2 is its own design with one base wrong, not a swap.
    # Grading that would put a number on an identity nobody claimed.
    cfg = n.load_config(_config(run_dir))
    n.run(_config(run_dir), stages=["qc", "identify"])
    with open(cfg.out("_identity.csv"), newline="") as f:
        rows = {r["reference"]: r for r in csv.DictReader(f)}
    assert rows["d2"]["holds"] == ""
    assert rows["d2"]["holds_confidence"] == ""


# --------------------------------------------------------------------------- #
# The read evidence behind a call, linked from the well
# --------------------------------------------------------------------------- #
def _draw_maps(run_dir):
    '''one alignment map per reference per pool, as savemoney leaves them'''
    made = []
    for pool in ("p1-1", "p1-2"):
        d = Path(run_dir) / "run" / pool / pool
        for ref in ("d1", "d2", "d3", "d4"):
            f = d / f"{ref}.fasta.gif"
            if d.exists():
                f.write_bytes(b"GIF89a")
                made.append(f)
    return made


def test_a_map_is_linked_only_where_one_is_actually_on_disk(run_dir):
    gif = "run/{pool}/{pool}/{design}.fasta.gif"
    cfg = n.load_config(_config(run_dir, gif=gif))
    # nothing drawn yet, so nothing to link: a link to a missing file would
    # claim evidence that cannot be looked at
    assert n.gif_path(cfg, "p1-1", "d1") == ""
    _draw_maps(run_dir)
    assert n.gif_path(cfg, "p1-1", "d1").endswith("run/p1-1/p1-1/d1.fasta.gif")
    assert n.gif_path(cfg, "p1-1", "nosuch") == ""
    assert n.gif_path(cfg, "", "d1") == ""


def test_the_report_shows_each_well_s_alignment_map(run_dir):
    _draw_maps(run_dir)
    cfg_path = _config(run_dir, gif="run/{pool}/{pool}/{design}.fasta.gif")
    cfg = n.load_config(cfg_path)
    n.run(cfg_path)
    page = Path(cfg.out("_report.html")).read_text()
    # the map is shown, not merely named, and reached relative to the page
    assert 'class="map"' in page
    assert "run/p1-1/p1-1/d1.fasta.gif" in page
    assert "mapsHtml(d)" in page and 'id="lb"' not in page  # built at load time
    # a well with no map says so rather than showing an empty frame
    assert "no map found on disk" in page


def test_a_run_with_no_maps_still_builds_its_page(done):
    cfg, _ = done
    page = Path(cfg.out("_report.html")).read_text()
    assert "<h1>" in page and "mapsHtml" in page
    assert ".fasta.gif" not in page


def test_the_combined_page_reaches_maps_across_runs(run_dir):
    _draw_maps(run_dir)
    cfg_path = _config(run_dir, gif="run/{pool}/{pool}/{design}.fasta.gif")
    n.run(cfg_path)
    combo = _combine_config(Path(run_dir))
    n.run(combo)
    out = n.load_config(combo)
    for which in ("_generated.html", "_attempted.html"):
        page = Path(out.out(which)).read_text()
        assert 'class="map"' in page
        # the combined page sits a directory up from the run, and says so
        assert "../run/p1-1/p1-1/d1.fasta.gif" in page
    # and each map is labelled with the run it came from and how deep that well
    # was read, so a design tried twice can be read run against run
    every = Path(out.out("_attempted.html")).read_text()
    assert re.search(r'run one \\u00b7 mix p1-\d \\u00b7 \d+ reads \\u00b7 \w+', every)


def test_a_path_with_an_ampersand_in_it_is_escaped_not_pasted():
    # MUZ380 keeps a run under `epegRNAs_&_ngRNAs`; a bare & inside an href
    # starts an HTML entity and the link silently points somewhere else
    assert n._urlquote("epegRNAs_&_ngRNAs/out/d1.gif") == \
        "epegRNAs_%26_ngRNAs/out/d1.gif"
    assert n._urlquote("plain/path/d1.gif") == "plain/path/d1.gif"


@pytest.mark.parametrize("runs,grade,want", [
    (["a"], "medium", "medium"),        # one run: the grade stands as graded
    (["a", "b"], "medium", "high"),     # two runs agreeing beat read depth
    (["a", "b"], "low", "medium"),      # corroboration lifts one step, not two
    (["a", "b"], "high", "high"),       # and never past the top of the scale
    (["a", "a"], "medium", "medium"),   # the same run twice is not agreement
])
def test_separate_runs_naming_the_same_design_strengthen_a_swap(runs, grade, want):
    got = [{"run": r, "holds": "d9", "holds_confidence": grade} for r in runs]
    assert n._agreed_hold(got, got[0]) == want


def test_a_well_that_holds_nothing_is_never_lifted():
    got = [{"run": "a", "holds": "", "holds_confidence": ""}]
    assert n._agreed_hold(got, got[0]) == ""
    # nor one the runs disagree about: those are two findings, not one
    got = [{"run": "a", "holds": "d9", "holds_confidence": "medium"},
           {"run": "b", "holds": "d7", "holds_confidence": "medium"}]
    assert n._agreed_hold(got, got[0]) == "medium"
