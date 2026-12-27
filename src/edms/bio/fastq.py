'''
Module: fastq.py
Author: Marc Zepeda
Created: 2024-08-05
Description: Fastq processing and analysis 

Usage:
[Supporting methods]
- fuzzy_substring_search: retuns a dataframe containing all substrings in 'text' that resemble 'pattern' within the Levenshtein 'max_distance'.
- _iter_fastq_files: Yield paths to .fastq and .fastq.gz files under `root` (recursive).
- _natural_sorted_paths: Natural-sort file paths using t.natural_key on a stable, readable key.
- _iter_signature_dirs: Yield paths to signature directories (e.g. 'Signature') under `root` (recursive).

[Input/Output]
- revcom_fastqs(): write reverse complement of fastqs to a new directory
- unzip_fastqs(): Unzip gzipped fastqs and write to a new directory
- comb_fastqs(): Combines one or more (un)compressed fastqs files into a single (un)compressed fastq file
- split_fastqs_by_expected_errors(): split fastq files by expected errors

[Nanopore]
- savemoney(): create savemoney samples.csv for nanopore mixed WPS

[Quantify epeg/ngRNA or Signature abundance]
- [Motif search: mU6, ..., & target sequence flanks]
    - count_motif(): returns a dataframe with the sequence motif location per read and abundance for every fastq file in a directory
    - plot_motif(): generate plots highlighting motif mismatches, locations, and sequences
- [Region/read alignments: spacer, ..., & ngRNA-epegRNA]
    - mismatch_alignments(): compute & save mismatch number and position per alignment; enables checkpoints
    - perform_alignments(): perform alignments on fastq reads using PairwiseAligner and compute mismatches using mismatch_alignments()
    - plot_alignments(): generate line & distribution plots from fastq alignments dictionary
    - count_region(): align read region from fastq directory to the annotated library with mismatches; plot and return fastq alignments dictionary
    - count_alignments(): align reads from fastq directory to annotated library with mismatches; plot and return fastq alignments dictionary
    - plot_paired(): generate stacked bar plots from paired_regions() dataframe
    - paired_regions(): quantify, plot, & return (un)paired regions that aligned to the annotated library
- [Signature]
    - _signature_phred_summary() Return min/median/max Phred+33 qualities for bases changed in `signature`.
    - _check_signature_frame(): Raise if the reference library Signatures were not computed against ref_seq
    - _nick_index_value(): Convert a stored nick index into an int (or None if missing)
    - _signature_event_boundaries(): Return the range of inter-nucleotide boundaries that a Signature event touches
    - _cut_site_outcome(): Return the (id, edit) cut site outcome labels for a Signature with indels/substitutions at a pegRNA cut site
    - _cut_site_rows(): Return '{edit} (ngRNA) indels' & '{edit} (ngRNA) non-indels' rows for each pegRNA in the fastq reference library
    - _aggregate_edit_outcomes(): Return WT, Not WT, Edit, (Edit indels, Edit non-indels, Edit ngRNA indels, & Edit ngRNA non-indels) aggregate rows
    - _signature_text: a per-read table with its Python objects written as the text a .csv holds
- _save_signature: write 1 per-read Signature file & leave no same-name file in another format
- signature_suffix(): the suffix count_signatures() writes its per-read Signature files with
- signature_files(): the Signature files of a directory, whatever format they were written in
- signature_name(): the fastq name a Signature file was written for
- signature_convert(): rewrite 1 Signature file in another format
- signature_convert_dir(): rewrite every Signature file of a directory in another format
- count_signatures(): generate signatures from fastq read region alignments to WT sequence; count signatures, plot and return fastq signatures dataframe
    - count_signatures_dir(): count signatures from previously-generated signature dataframes; plot and return fastq signatures dataframe
    - signatures_per_sample(): reduce a count_signatures() table to 1 row per sample, read out of the signature of the pegRNA that sample was given

[Quantify edit outcomes]
- trim_filter(): trim and filter fastq sequence based on quality scores
- get_fastqs(): get fastq files from directory and store records in dataframes in a dictionary
- region(): gets DNA and AA sequence for records within flanks
- [Supporting methods for genotype()]
    - find_AA_edits(): find amino acid edits compared to wildtype sequence
    - trim(): trim the sequence to a multiple of 3.
    - format_alignment(): formats two sequences for alignment display & return the middle.
    - find_indel(): aligns two sequences and returns the indel edit.
- genotype(): assign genotypes to sequence records
- outcomes(): returns edit count & fraction per sample (tidy format)
- genotyping(): quantify edit outcomes workflow
- abundances(): quantify desired edits count & fraction per sample
- editing_per_library(): Determine editing relative library abundance

[UMI methods]
- _env(): is env variable path or name
- extract_umis(): extract UMIs using umi_tools
- trim_motifs(): trimming motifs with cutadapt
- _cutadapt_logs(): returns trim_motifs() cutadapt logs from a directory or a combined sh log file
- _parse_cutadapt_log(): parse 'Total reads processed' and 'Reads with adapters' from a cutadapt log
- trim_motifs_summary(): summarize trim_motifs() cutadapt logs as a .csv file & stacked bar plot
- make_sams(): generates alignments saved as a SAM files using bowtie2
- make_bams(): converts SAM files to BAM files using samtools
- bam_umi_tags(): copy UMI in read ID to RX tag in BAM files using fgbio
- group_umis(): group BAM files by UMI using fgbio
- consensus_umis(): generate consensus sequences from grouped UMIs using fgbio
- bam_to_fastq(): convert BAM files to fastq files using samtools
# Note: Consider adding fgbio FilterConsensusReads & fgbio ReviewConsensusVariants

[Supporting methods for plots]
- aa_props: dictionary of AA properties with citations (Generated by ChatGPT)
- edit_change(): split edit column to before, after, and amino acid number; determine aa property changes
- make_change_table(): generate HTML table of amino acid property changes
- make_label_info(): include additional info for labels including aa property changes and patient information
- add_label_info(): AA properties for conservation (change to); plus additional info from cBioPortal, UniProt, PhosphoSitePlus, PDB if specified

[Plot methods]
- cat: creates categorical graphs
- stack(): creates stacked bar plot
- vol(): creates volcano plot
- torn(): creates tornado plot
- corr(): creates correlation plot
- heat(): creates heatmap plot
'''

# Import packages
from Bio.Seq import Seq
from Bio import SeqIO, SeqUtils
from Bio.Align import PairwiseAligner
from Bio.SeqRecord import SeqRecord
import gzip
import os
import re
import datetime
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.cm as cm
import matplotlib.colors as mcolors
from matplotlib.ticker import MaxNLocator
from matplotlib.font_manager import FontProperties
import mpld3
from scipy.stats import ttest_ind
import Levenshtein
from typing import Literal, Iterable
from collections import Counter
import math
import subprocess
import itertools
import shutil
from pathlib import Path

from ..bio.signature import SNV, Indel, Signature, parse_signature_literal, signature_from_alignment, expand_signature_units, is_reference_match_with_n_extra_nt_or_less, cut_site_indexes
from ..gen import io, tidy as t, plot as p, stat as st
from ..data import uniprot, pdb, dssp
from ..utils import memory_timer, mkdir, load_resource_csv
from .. import config
from ..gen.plot import _facet_values, _facet_values, _subset_for_facet, _norm_axis_dims, _axis_dims_share, _facet_panel_dims, _is_faceted, _facet_axis_labels, _handle_panel_legend, _hide_inner_axis_labels, _make_figure_legend, _final_save_show, re_un_cap, _subplot_title, autoscale_xy

# Supporting methods
def fuzzy_substring_search(text: str, pattern: str, max_distance: int):
    """
    fuzzy_substring_search: retuns a dataframe containing all substrings in 'text' that resemble 'pattern' within the Levenshtein 'max_distance'.
    
    Parameters:
    text (str): text to search within
    pattern (str): text to search for
    max_distance (int): maximum Levenshtein distance of 'pattern' in text substring

    Dependencies: Levenshtein, pandas
    """
    # Initialize lists that will be stored in the output dataframe
    windows = []
    distances = []
    starts_i = []
    ends_i = []

    # Iterate through 'text' using windows with equal length to 'pattern'
    len_pat = len(pattern)
    for i in range(len(text) - len_pat + 1):
        window = text[i:i + len_pat]
        distance = Levenshtein.distance(window, pattern)
        if distance <= max_distance: # Save windows that resemble 'pattern' within the Levenshtein 'max_distance'
            windows.append(window)
            distances.append(distance)
            starts_i.append(int(i))
            ends_i.append(int(i + len_pat))

    # Return final dataframe
    return pd.DataFrame({'pattern': [pattern]*len(windows),
                         'window': windows,
                         'distance': distances,
                         'start_i': starts_i,
                         'end_i': ends_i})

def _iter_fastq_files(root: str) -> Iterable[str]:
    """
    _iter_fastq_files: Yield paths to .fastq and .fastq.gz files under `root` (recursive).
    
    Parameters:
    root (str): root directory to search for fastq files
    """
    for dirpath, _, filenames in os.walk(root):
        for fn in filenames:
            if fn.endswith(".fastq") or fn.endswith(".fastq.gz"):
                yield os.path.join(dirpath, fn)

def _natural_sorted_paths(paths: list[str], key_root: str | None = None) -> list[str]:
    """
    _natural_sorted_paths: Natural-sort file paths using t.natural_key on a stable, readable key.
        - if key_root is provided, sort by relpath from that root (good for recursive subdirs)
        - else, sort by basename
    
    Parameters:
    paths (list[str]): list of file paths
    key_root (str | None, optional): root directory to use for relative paths (Default: None)
    """
    if key_root is not None:
        return sorted(paths, key=lambda p: t.natural_key(os.path.relpath(p, start=key_root)))
    return sorted(paths, key=lambda p: t.natural_key(os.path.basename(p)))

def _iter_signature_dirs(root: str, signature_folder: str='Signature') -> Iterable[str]:
    """
    _iter_signature_dirs: Yield paths to signature directories (e.g. 'Signature') under `root` (recursive).
        - if `root` is itself a `signature_folder` directory, only `root` is yielded

    Parameters:
    root (str): root directory to search for signature directories
    signature_folder (str, optional): signature directory name written by count_signatures() (Default: 'Signature')
    """
    if os.path.basename(os.path.normpath(root))==signature_folder:
        yield os.path.normpath(root)
        return
    for dirpath, dirnames, _ in os.walk(root):
        for dn in dirnames:
            if dn==signature_folder:
                yield os.path.join(dirpath, dn)

# Nanopore
def savemoney(pt: str, fastq_dir: str='./fastq', fasta_dir: str='./fasta', 
              out_dir: str=None, out_file: str='samples.csv', return_df: bool=False) -> pd.DataFrame:
    '''
    savemoney(): create savemoney samples.csv for nanopore mixed WPS

    Parameters:
    pt (str): working directory when running savemoney (full path required)
    fastq_dir (str, optional): relative path to fastq directory (contains .fastq files, not .fastq.gz files; Default: './fastq')
    fasta_dir (str, optional): relative path to fasta directory (contains .fasta files; Default: './fasta')
    out_dir (str, optional):  path to output directory (Default: None)
    out_file (str, optional): name of output file (Default: 'samples.csv')
    return_df (bool, optional): return dataframe (Default: False)

    Dependencies: pandas, os
    '''
    if out_dir is None: out_dir = '.' # Save relative to the current directory
    mkdir(out_dir) # Ensure the output directory exists

    # Make unzip fastq if needed
    if any(fastq_file.endswith('.fastq.gz') for fastq_file in os.listdir(fastq_dir)):
        unzip_fastqs(in_dir=fastq_dir, out_dir=os.path.join(fastq_dir,'unzip'))
        fastq_dir = os.path.join(fastq_dir,'unzip')

    # Get fastq & fasta files
    fastq_files = [fastq_file for fastq_file in os.listdir(fastq_dir) if fastq_file.endswith(".fastq")]
    fasta_files = [fasta_file for fasta_file in os.listdir(fasta_dir) if fasta_file.endswith(".fasta")]

    # Sort files naturally
    fastq_files = sorted(fastq_files, key=t.natural_key)
    fasta_files = sorted(fasta_files, key=t.natural_key)

    # Rename fastq_dir and fasta_dir to be relative to pt
    if fastq_dir.startswith('./'):
        fastq_dir = os.path.join(pt, fastq_dir[2:])
    if fasta_dir.startswith('./'):
        fasta_dir = os.path.join(pt, fasta_dir[2:])

    # Determine number of fasta files per fastq file
    n_int = int(len(fasta_files)/len(fastq_files))
    n_rem = len(fasta_files)%len(fastq_files)
    n_ls = [n_int+1]*n_rem + [n_int]*(len(fastq_files)-n_rem)

    # Create fastq filename and group name lists
    fastq_fname_ls = []
    group_name_ls = []
    for i,n in enumerate(n_ls):
        fastq_fname_ls += [f'{os.path.join(fastq_dir, fastq_files[i])}']*n
        group_name_ls += [fastq_files[i]]*n
    
    # Create ref filename list
    ref_fname_ls = [f'{os.path.join(fasta_dir, fasta_file)}' for fasta_file in fasta_files ]

    # Create, save and return samples dataframe
    df = pd.DataFrame({'group_name':group_name_ls,
                       'fastq_fname':fastq_fname_ls,
                       'ref_fname':ref_fname_ls})
    io.save(obj=df, file=os.path.join(out_dir, out_file))
    if return_df: return df

# Input/Output
def revcom_fastqs(in_dir: str, out_dir: str= './revcom_fastqs'):
    ''' 
    revcom_fastqs(): write reverse complement of fastqs to a new directory
    
    Parameters:
    in_dir (str): directory with fastq files
    out_dir (str): new directory with reverse complement fastq files
    
    Dependencies: Bio.SeqIO, gzip, os, & Bio.Seq.Seq
    '''
    mkdir(out_dir) # Ensure the output directory exists

    for filename in os.listdir(in_dir): # Find all .fastq.gz & .fastq files in the input directory

        if filename.endswith(".fastq.gz"):
            input_fastq_gz = os.path.join(in_dir, filename)
            output_fastq_gz = os.path.join(out_dir, filename)
            print(f"Processing {filename}...")
            with gzip.open(input_fastq_gz, "rt") as infile, gzip.open(output_fastq_gz, "wt") as outfile:
                for record in SeqIO.parse(infile, "fastq"):
                    reverse_complement_seq = record.seq.reverse_complement() # Compute the reverse complement of the sequence
                    reverse_complement_record = record[:] # Create a new record with the reverse complement sequence
                    reverse_complement_record.seq = reverse_complement_seq # Write the new record to the output file
                    SeqIO.write(reverse_complement_record, outfile, "fastq")
            print(f"Saved reverse complement to {output_fastq_gz}")
        
        elif filename.endswith(".fastq"):
            input_fastq = os.path.join(in_dir, filename)
            output_fastq = os.path.join(out_dir, filename)
            print(f"Processing {filename}...")
            with open(input_fastq, "r") as infile, open(output_fastq, "w") as outfile:
                for record in SeqIO.parse(infile, "fastq"):
                    reverse_complement_seq = record.seq.reverse_complement() # Compute the reverse complement of the sequence
                    reverse_complement_record = record[:] # Create a new record with the reverse complement sequence
                    reverse_complement_record.seq = reverse_complement_seq # Write the new record to the output file
                    SeqIO.write(reverse_complement_record, outfile, "fastq")
            print(f"Saved reverse complement to {output_fastq}")

def unzip_fastqs(in_dir: str, out_dir: str= './unzip_fastqs'):
    ''' 
    unzip_fastqs(): Unzip gzipped fastqs and write to a new directory

    Parameters:
    in_dir (str): directory with compresesd fastq files
    out_dir (str): new directory with uncompressed fastq files
    
    Dependencies: gzip & os
    '''
    mkdir(out_dir) # Ensure the output directory exists

    for in_file in os.listdir(in_dir): # Find all .fastq.gz & .fastq files in the input directory
        print(f"Processing {in_file}...")
        if in_file.endswith(".fastq.gz"):
            with gzip.open(os.path.join(in_dir,in_file), 'rt') as handle:
                with open(os.path.join(out_dir,in_file.split('.fastq.gz')[0]+'.fastq'), 'wt') as out:
                    for line in handle:
                        out.write(line)

def comb_fastqs(in_dir: str, out_dir: str= './combine_fastqs', out_file: str | None = None,
                recursive: bool = False, recursive_zip: bool = True):
    ''' 
    comb_fastqs(): Combines one or more (un)compressed fastq files into a single (un)compressed fastq file.

    Parameters:
    in_dir (str): Directory with fastq files (or directory containing subdirectories when recursive=True).
    out_dir (str): Directory to write combined fastq file(s).
    out_file (str | None): Name of output fastq file (needs .fastq or .fastq.gz). Required when recursive=False.
        Ignored when recursive=True.
    recursive (bool): Recursively combine fastqs in immediate subdirectories (Default: False).
        If False, combine files directly under in_dir -> out_dir/out_file.
        If True, for each *immediate* subdirectory of in_dir, combine all fastqs found under it (recursively) and write one output named "<subdir>.fastq[.gz]" into out_dir.
    recursive_zip (bool): Gzip out files when 'recursive' is True (Default: True).
    '''
    mkdir(out_dir)  # Ensure the output directory exists

    # -------------------------
    # Non-recursive: one output
    # -------------------------
    if not recursive:
        if out_file is None:
            print("Warning: out_file not provided; defaulting to '$date$_$time$_comb.fastq'")
            out_file = f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_comb.fastq'

        out_path = os.path.join(out_dir, out_file)

        if out_file.endswith(".fastq.gz"):
            open_out = lambda p: gzip.open(p, "wt")
        elif out_file.endswith(".fastq"):
            open_out = lambda p: open(p, "wt")
        else:
            raise ValueError("out_file needs .fastq or .fastq.gz suffix")

        # Only files directly under in_dir
        in_paths = []
        for name in os.listdir(in_dir):
            pth = os.path.join(in_dir, name)
            if os.path.isfile(pth) and (name.endswith(".fastq") or name.endswith(".fastq.gz")):
                in_paths.append(pth)

        in_paths = _natural_sorted_paths(in_paths)  # natural sort by basename

        with open_out(out_path) as out:
            for in_path in in_paths:
                in_name = os.path.basename(in_path)
                print(f"Processing {in_name}...")
                if in_name.endswith(".fastq.gz"):
                    with gzip.open(in_path, "rt") as handle:
                        for line in handle:
                            out.write(line)
                else:  # .fastq
                    with open(in_path, "r") as handle:
                        for line in handle:
                            out.write(line)
        return

    # --------------------------------------------
    # Recursive: one output per immediate subfolder
    # --------------------------------------------
    for entry in sorted(os.listdir(in_dir), key=t.natural_key):
        subdir_path = os.path.join(in_dir, entry)
        if not os.path.isdir(subdir_path):
            continue

        out_fname = f"{entry}.fastq.gz" if recursive_zip else f"{entry}.fastq"
        out_path = os.path.join(out_dir, out_fname)

        print(f"Creating combined file for subdirectory '{entry}' -> {out_fname}")

        fastq_paths = list(_iter_fastq_files(subdir_path))
        if not fastq_paths:
            print(f"  no fastq files found under {subdir_path}; skipping.")
            continue

        # natural sort by relpath within the subdir for stable, intuitive ordering
        fastq_paths = _natural_sorted_paths(fastq_paths, key_root=subdir_path)

        if recursive_zip:
            open_out = lambda p: gzip.open(p, "wt")
        else:
            open_out = lambda p: open(p, "wt")

        with open_out(out_path) as out:
            for in_path in fastq_paths:
                rel = os.path.relpath(in_path, start=subdir_path)
                print(f"  adding {rel} ...")
                if in_path.endswith(".fastq.gz"):
                    with gzip.open(in_path, "rt") as handle:
                        for line in handle:
                            out.write(line)
                else:  # .fastq
                    with open(in_path, "r") as handle:
                        for line in handle:
                            out.write(line)

def split_fastqs_by_expected_errors(
    indir: str | Path,
    out_dir=None,
    threshold=1.0,
    recursive=False,
    write_gzip=True,
):
    """
    split_fastqs_by_expected_errors(): Search for FASTQ files in a directory and individually split each one by expected errors. 
    Each FASTQ gets its own output subdirectory named after the original FASTQ file without suffix.
    
    Parameters:
    indir: str | Path
        Input directory containing FASTQ files
    out_dir: str | Path, optional
        Output directory
    threshold: float, optional
        Expected errors threshold for splitting reads (Default: 1.0)
    recursive: bool, optional
        Recursively split fastqs in immediate subdirectories (Default: False)
    write_gzip: bool, optional
        Whether to gzip output FASTQ file(s) (Default: True)

    Supports: .fastq, .fq, .fastq.gz, .fq.gz
    """
    # Supporting methods
    def strip_fastq_suffix(path):
        """
        Remove FASTQ-related suffixes from filename.
        """
        name = Path(path).name

        for suffix in [".fastq.gz", ".fq.gz", ".fastq", ".fq"]:
            if name.endswith(suffix):
                return name[: -len(suffix)]

        return Path(path).stem


    def fastq_open(path, mode="rt"):
        """
        Open plain or gzipped FASTQ.
        """
        path = str(path)

        if path.endswith(".gz"):
            return gzip.open(path, mode)

        return open(path, mode)


    def split_fastq_by_expected_errors(
        fastq_path,
        output_ee0,
        output_eeplus,
        threshold=1.0,
    ):
        """
        Split one FASTQ file into two FASTQ files based on expected errors.

        Reads with expected_errors < threshold go to output_ee0.
        Reads with expected_errors >= threshold go to output_eeplus.
        """
        n_total = 0
        n_ee0 = 0
        n_eeplus = 0

        mkdir(os.path.dirname(output_ee0))
        mkdir(os.path.dirname(output_eeplus))

        with fastq_open(fastq_path, "rt") as fin, \
            fastq_open(output_ee0, "wt") as fout_ee0, \
            fastq_open(output_eeplus, "wt") as fout_eeplus:

            while True:
                header = fin.readline()
                if not header:
                    break

                seq = fin.readline()
                plus = fin.readline()
                qual = fin.readline()

                if not qual:
                    raise ValueError(f"Incomplete FASTQ record in {fastq_path}")

                n_total += 1

                q = np.fromiter(
                    (ord(c) - 33 for c in qual.rstrip()),
                    dtype=float,
                )

                expected_errors = np.sum(10 ** (-q / 10))
                record = header + seq + plus + qual

                if expected_errors < threshold:
                    fout_ee0.write(record)
                    n_ee0 += 1
                else:
                    fout_eeplus.write(record)
                    n_eeplus += 1

                if n_total % 10000 == 0:
                    print(
                        f"{Path(fastq_path).name}: processed {n_total} reads | "
                        f"{n_ee0} EE < {threshold} | "
                        f"{n_eeplus} EE >= {threshold}",
                        end="\r",
                    )

        print()

        summary = pd.DataFrame({
            "fastq": [str(fastq_path)],
            "total_reads": [n_total],
            "reads_expected_errors_lt_threshold": [n_ee0],
            "reads_expected_errors_ge_threshold": [n_eeplus],
            "threshold": [threshold],
            "percent_lt_threshold": [
                100 * n_ee0 / n_total if n_total else 0
            ],
            "percent_ge_threshold": [
                100 * n_eeplus / n_total if n_total else 0
            ],
            "output_ee0": [str(output_ee0)],
            "output_eeplus": [str(output_eeplus)],
        })

        summary.to_csv(
            os.path.join(os.path.dirname(output_ee0), "split_fastq_summary.csv"),
            index=False,
        )

        print(summary.to_string(index=False))

        return summary


    indir = Path(indir)

    if out_dir is None:
        out_dir = indir / "split_fastqs_by_expected_errors"
    else:
        out_dir = Path(out_dir)

    patterns = ["*.fastq", "*.fq", "*.fastq.gz", "*.fq.gz"]

    fastq_files = []
    for pattern in patterns:
        if recursive:
            fastq_files.extend(indir.rglob(pattern))
        else:
            fastq_files.extend(indir.glob(pattern))

    fastq_files = sorted(set(fastq_files))

    if len(fastq_files) == 0:
        raise FileNotFoundError(f"No FASTQ files found in {indir}")

    summaries = []

    for fastq_path in fastq_files:
        fastq_name = strip_fastq_suffix(fastq_path)
        sample_dir = out_dir / fastq_name

        suffix = ".fastq.gz" if write_gzip else ".fastq"

        output_ee0 = sample_dir / f"{fastq_name}_EE_lt_{threshold}{suffix}"
        output_eeplus = sample_dir / f"{fastq_name}_EE_ge_{threshold}{suffix}"

        summary = split_fastq_by_expected_errors(
            fastq_path=fastq_path,
            output_ee0=output_ee0,
            output_eeplus=output_eeplus,
            threshold=threshold,
        )

        summaries.append(summary)

    summary_all = pd.concat(summaries, ignore_index=True)

    mkdir(out_dir)

    summary_all.to_csv(
        out_dir / "split_fastqs_summary_all.csv",
        index=False,
    )

    return summary_all

# Quantify epeg/ngRNA abundance
### Motif search: mU6,...
def count_motif(fastq_dir: str, pattern: str, out_dir: str, motif: str="motif", 
                max_distance:int=0, max_reads:int=0, meta: pd.DataFrame | str=None,
                return_df:bool=False, sh: bool=False) -> pd.DataFrame:
    ''' 
    count_motif(): returns a dataframe with the sequence motif location with mismatches per read for every fastq file in a directory

    Parameters:
    fastq_dir (str): path to fastq directory
    pattern (str): search for this sequence motif
    out_dir (str): path to save directory
    motif (str, optional): motif name (Default: 'motif')
    max_distance (int, optional): max Levenstein distance for seq in fastq read (Default: 0)
    meta (DataFrame | str, optional): meta dataframe (or file path) must have 'fastq_file' column (Default: None)
    return_df (bool, optional): return dataframe (Default: False)
    sh (bool, optional): combine output log files into a single file in working directory (Default: False)

    Dependencies: pandas, gzip, os, Bio, fuzzy_substring_search() & memory_timer()
    '''
    # Initialize timer; memory & stats reporting
    memory_timer(reset=True)
    memories = []
    stats = []

    # Create a dataframe to store motif abundance
    df = pd.DataFrame(columns=['fastq_file','read','motif','pattern','window','start_i','end_i','distance'])
    for fastq_file in os.listdir(fastq_dir): # Find all .fastq.gz & .fastq files in the fastq directory
        
        print(f"Processing {fastq_file}...") # Keep track of sequence motifs & reads
        has_motif = 0
        missing_motif = 0
        reads = pd.DataFrame() 

        if fastq_file.endswith(".fastq.gz"): # Compressed fastq
            fastq_name = fastq_file[:-len(".fastq.gz")] # Get fastq name
            with gzip.open(os.path.join(fastq_dir,fastq_file), 'rt') as handle:
                for r,record in enumerate(SeqIO.parse(handle, "fastq")): # Parse reads
                    
                    # Find all substrings that resemble 'pattern' within the Levenshtein 'max_distance'.
                    read = fuzzy_substring_search(text=str(record.seq),pattern=pattern,max_distance=max_distance)
                    
                    # Retain the substring with the smallest Levenshtein distance to 'pattern'. 
                    if len(read)==0: # No substring
                        missing_motif += 1
                        read.loc[0] = [pattern, "N"*len(pattern), -1, -1, -1]
                    else: # Found substring(s)
                        has_motif += 1
                        read = read[read['distance']==min(read['distance'])] # Smallest Levenshtein distance
                        read = read.iloc[:1] # Isolate first instance 
                    read['read'] = [r+1] # Add read index
                    reads = pd.concat([reads,read]).reset_index(drop=True)

                    # Processing status and down sample to reduce computation
                    if len(reads)%10000==0: 
                        print(f"Processed {len(reads)} reads")
                    if (len(reads)+1>max_reads) & (max_reads!=0): 
                        break
                 
        elif fastq_file.endswith(".fastq"): # Uncompressed fastq
            fastq_name = fastq_file[:-len(".fastq")] # Get fastq name
            with open(os.path.join(fastq_dir,fastq_file), 'r') as handle:
                for r,record in enumerate(SeqIO.parse(handle, "fastq")): # Parse reads 

                    # Find all substrings that resemble 'pattern' within the Levenshtein 'max_distance'.
                    read = fuzzy_substring_search(text=str(record.seq),pattern=pattern,max_distance=max_distance)
                    
                    # Retain the substring with the smallest Levenshtein distance to 'pattern'. 
                    if len(read)==0: # No substring
                        missing_motif += 1
                        read.loc[0] = [pattern, "N"*len(pattern), -1, -1, -1]
                    else: # Found substring(s)
                        has_motif += 1
                        read = read[read['distance']==min(read['distance'])] # Smallest Levenshtein distance
                        read = read.iloc[:1] # Isolate first instance 
                    read['read'] = [r+1] # Add read index
                    reads = pd.concat([reads,read]).reset_index(drop=True)

                    # Processing status and down sample to reduce computation
                    if len(reads)%10000==0: 
                        print(f"Processed {len(reads)} reads")
                    if (len(reads)+1>max_reads) & (max_reads!=0): 
                        break
        
        else: # Not a fastq file
            print("Not a fastq file")
            continue         
        
        # Update memories & stats: # of reads with(out) the region
        print(f'{fastq_name}:\t{len(reads)} reads\t=>\t{has_motif} has motif;\t{missing_motif} missing motif')
        stats.append((fastq_name,len(reads),has_motif,missing_motif))
        memories.append(memory_timer(task=f"{fastq_file} (motif)"))
        
        # Append metadata...
        reads['fastq_file'] = [fastq_file]*len(reads)
        reads['motif'] = [motif]*len(reads)
         
        if meta is not None: # ...and merge with meta
            if type(meta)==str: # Get from file path if needed
                meta = io.get(pt=meta)
            
            if 'fastq_file' not in list(meta.columns): # Check for 'fastq_file' column
                print(f"Warning: Did not merge with meta.\nmeta needs 'fastq_file' column.\nDetected columns: {list(meta.columns)}")
            else: # Merge on 'fastq_file' column
                reads = pd.merge(left=meta,right=reads,on='fastq_file')

        # Improve dataframe column formatting 
        reads = reads.astype({'start_i': int,'end_i': int,'read': int,'distance':int})
        reads['mismatches'] = [f">{max_distance}" if d==-1 else int(d) for d in reads['distance']]
        reads['location'] = [(start_i,end_i) if start_i!=-1 else "Absent" for (start_i,end_i) in t.zip_cols(df=reads,cols=['start_i','end_i'])]

        # Save & append fastq dataframe to final dataframe
        print('Save & append fastq dataframe to final dataframe')
        io.save(obj=reads, file=os.path.join(out_dir,motif, f'{fastq_name}.csv')) # Save checkpoint
        df = pd.concat([df,reads]).reset_index(drop=True) # save to final dataframe
    
    # Save & return
    memories.append(memory_timer(task='count_motif()'))
    io.save(obj=pd.DataFrame(stats, columns=['file','reads','reads_w_motif','reads_wo_motif']),
            file=os.path.join(out_dir,f'.count_{motif}', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_stats.csv'))
    io.save(obj=pd.DataFrame(memories, columns=['Task','Memory, MB','Time, s']),
            file=os.path.join(out_dir,f'.count_{motif}', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_memories.csv'))
    io.save(obj=df, file=os.path.join(out_dir, f'{motif}.csv'))
    if sh == True: io.combine(in_dir=os.path.join(out_dir,f'.count_{motif}'), out_dir=f'./count_{motif}', out_file=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}.log', suffixes=['.csv'])
    if return_df: return df # Return dataframe (optional)

def plot_motif(df: pd.DataFrame | str, out_dir: str=None, plot_suf='.all',numeric: str='count',
               id_col: str='fastq_file', id_axis: str='fastq', stack_figsize: tuple=(7,3), heat_figsize: tuple=None,
               cutoff_frac:float=0.01, return_df:bool=False, show:bool=True) -> tuple[pd.DataFrame]:
    '''
    plot_motif(): generate plots highlighting motif mismatches, locations, and sequences
    
    Parameters:
    df (dataframe | str): count_motif() dataframe (or file path)
    out_dir (str, optional): output directory
    plot_suf (str, optional): plot type suffix with '.' (Default: '.all' => .png, .pdf, & .svg)
    numeric (str, optional): 'count' or 'fraction' can be the numeric column for plots (Default: 'count')
    id_col (str, optional): id column name (Default: 'fastq_file')
    id_axis (str, optional): replace id column name on plots (Default: 'fastq')
    stack_figsize (tuple, optional): stacked bar plot figure size (Default: (7,3))
    heat_figsize (tuple, optional): heatmap figure size (Default: None)
    cutoff_frac (float, optional): y-axis values needs be greater than (e.g. 0.01) fraction
    return_df (bool, optional): return dataframe (Default: False)
    show (bool, optional): show plots (Default: True)

    Dependencies: count_motifs(), plot
    '''
    if out_dir is None: out_dir = '.' # Save relative to the current directory

    # Get dataframe from file path if needed
    if type(df)==str:
        df = io.get(pt=df)
    else:
        df = df.copy()
    
    # Check numeric column
    if numeric not in ['count','fraction']:
        raise(ValueError(f"numeric can only be 'count' or 'fraction'; not {numeric}"))

    # Get value_counts() dataframes...
    # ...remove unwanted columns
    mismatches_cols = [c for c in list(df.columns) if c not in ['read','window','start_i','end_i','location']]
    locations_cols = [c for c in list(df.columns) if c not in ['read','window','distance','mismatches']]
    windows_cols = [c for c in list(df.columns) if c not in ['read','start_i','end_i','distance','mismatches','location']]

    # ...generate dataframes
    df_mismatches = df[mismatches_cols].value_counts().reset_index()
    df_locations = df[locations_cols].value_counts().reset_index()
    df_windows = df[windows_cols].value_counts().reset_index()
    
    # ...save (optional)
    if out_dir is not None:
        io.save(obj=df_mismatches, file=os.path.join(out_dir, f"mismatches.csv"))
        io.save(obj=df_locations, file=os.path.join(out_dir, f"locations.csv"))
        io.save(obj=df_windows, file=os.path.join(out_dir, f"windows.csv"))

    # ...define cut() based on cutoff_frac
    def cut(df_vc: pd.DataFrame, col: str, off: bool=True):
        '''
        cut(): apply cutoff_fraction to value_counts() dataframe grouped by id

        Parameters:
        df_vc (dataframe): value_counts() dataframe
        col (str): column name that will be overwritten with cutoff_frac
        off (bool, optional): apply cutoff (Default: True)
        '''
        df_vc_cutoff = pd.DataFrame() # Initialize output dataframe
        for id in list(df_vc[id_col].value_counts().keys()): # Iterate through ids
            # Group by id and calculate fraction
            df_vc_id = df_vc[df_vc[id_col]==id]
            df_vc_id['fraction'] = df_vc_id['count']/sum(df_vc_id['count'])
            df_vc_id['percent'] = df_vc_id['fraction']*100
            if off: # Apply cutoff_fract
                # Append greater than cutoff_frac
                df_vc_cutoff = pd.concat([df_vc_cutoff,df_vc_id[df_vc_id['fraction']>=cutoff_frac]]).reset_index(drop=True)
                # Group less than cutoff_frac and append
                df_vc_id_other = df_vc_id[df_vc_id['fraction']<cutoff_frac].reset_index(drop=True)
                if df_vc_id_other.empty==False:
                    df_vc_id_other['count']=sum(df_vc_id_other['count'])
                    df_vc_id_other['fraction']=sum(df_vc_id_other['fraction'])
                    df_vc_id_other['percent']=df_vc_id_other['fraction']*100
                    df_vc_id_other[col]=f'<{cutoff_frac*100}%'
                    df_vc_cutoff = pd.concat([df_vc_cutoff,df_vc_id_other.iloc[:1]]).reset_index(drop=True)
            else: # Do not apply cutoff_fract
                df_vc_cutoff = pd.concat([df_vc_cutoff,df_vc_id]).reset_index(drop=True)  

        # Return output dataframe
        return df_vc_cutoff
    
    #...apply cut()
    df_mismatches = cut(df_vc=df_mismatches,col='mismatches',off=False)
    df_locations = cut(df_vc=df_locations,col='location')
    df_windows = cut(df_vc=df_windows,col='window')

    # Adjust heat_figsize if not specified
    if heat_figsize is None:
        heat_figsize = (len(df_windows[id_col].unique()),len(df_windows['window'].unique()))

    # Plots
    if numeric=='count':
        p.stack(df=df_mismatches,x=id_col,y=numeric,cols='mismatches', y_axis='Reads',
                title=f"{df.iloc[0]['motif']}: {df.iloc[0]['pattern']}", x_axis=id_axis,
                vertical=False,figsize=stack_figsize,palette_or_cmap='tab20',
                file=os.path.join(out_dir, f"mismatches{plot_suf}"),show=show)
        
        p.stack(df=df_locations,x=id_col,y=numeric,cols='location', y_axis='Reads',
                title=f"{df.iloc[0]['motif']}: {df.iloc[0]['pattern']}", x_axis=id_axis,
                vertical=False,figsize=stack_figsize,palette_or_cmap='tab20',
                file=os.path.join(out_dir, f"locations{plot_suf}"),show=show)
        
        p.heat(df=df_windows,x=id_col,y='window',vars='motif',vals=numeric,x_axis=id_axis,y_ticks_font='Courier New',
               figsize=heat_figsize,x_ticks_rot=45,title=f"{df.iloc[0]['motif']}: {df.iloc[0]['pattern']}",sq=False,
               file=os.path.join(out_dir, f"windows{plot_suf}"),show=show)
    
    else: # fraction
        p.stack(df=df_mismatches,x=id_col,y=numeric,cols='mismatches', y_axis='Reads fraction',
                title=f"{df.iloc[0]['motif']}: {df.iloc[0]['pattern']}", x_axis=id_axis,
                vertical=False,figsize=stack_figsize,palette_or_cmap='tab20',
                file=os.path.join(out_dir, f"mismatches{plot_suf}"),show=show)
        
        p.stack(df=df_locations,x=id_col,y=numeric,cols='location', y_axis='Reads fraction',
                title=f"{df.iloc[0]['motif']}: {df.iloc[0]['pattern']}", x_axis=id_axis,
                vertical=False,figsize=stack_figsize,palette_or_cmap='tab20',
                file=os.path.join(out_dir, f"locations{plot_suf}"),show=show)
        
        p.heat(df=df_windows,x=id_col,y='window',vars='motif',vals=numeric,x_axis=id_axis,y_ticks_font='Courier New',
               figsize=heat_figsize,x_ticks_rot=45,title=f"{df.iloc[0]['motif']}: {df.iloc[0]['pattern']}",sq=False,
               file=os.path.join(out_dir, f"windows{plot_suf}"),vals_dims=(0,1),show=show)
    
    # Return value_counts() dataframes (optional)
    if return_df: return (df_mismatches,df_locations,df_windows)

### Region/read alignments: spacer,..., & ngRNA-epegRNA
ALIGN_PART_DIR = '.part'
ALIGN_SUFS = ('.parquet', '.csv', '.csv.gz')
COUNT_REGION_STATS_COLS = ['file', 'reads_total', 'reads_processed',
                           'reads_w_region', 'reads_wo_motif5', 'reads_wo_motif3', 'reads_w_motif_overlap',
                           'reads_processed_fraction', 'reads_w_region_fraction',
                           'reads_processed_percent', 'reads_w_region_percent']
COUNT_ALIGNMENTS_STATS_COLS = ['file', 'reads_total',
                               'reads_processed', 'reads_empty', 'reads_nonempty', 'reads_aligned',
                               'reads_processed_fraction', 'reads_empty_fraction', 'reads_nonempty_fraction', 'reads_aligned_fraction',
                               'reads_processed_percent', 'reads_empty_percent', 'reads_nonempty_percent', 'reads_aligned_percent']
ALIGN_STATS_PROGRESS = '.stats_progress.csv'
ALIGN_UPTO_COL = 'reads_aligned_upto'

def align_suffix(align_suf: str='.parquet', show: bool=True) -> str:
    """
    align_suffix(): the suffix count_region()/count_alignments() write their tables with

    Parameters:
    align_suf (str, optional): '.parquet' (Default), '.csv' (human-readable) or '.csv.gz'
    show (bool, optional): print the fallback when one is needed (Default: True)

    Note: '.parquet' falls back to '.csv.gz' where pyarrow is not installed, which keeps most of
          the storage saving; nothing else changes.
    """
    if align_suf not in ALIGN_SUFS:
        raise ValueError(f"align_suf={align_suf!r} needs to be one of {list(ALIGN_SUFS)}")
    if align_suf=='.parquet':
        try:
            import pyarrow # noqa: F401
        except ImportError:
            if show:
                print("Warning: pyarrow is not installed, so the alignment tables are written as "
                      "'.csv.gz' instead of '.parquet'. `pip install pyarrow` for the faster format.")
            return '.csv.gz'
    return align_suf

def _alignment_text(df: pd.DataFrame) -> pd.DataFrame:
    """
    _alignment_text(): the table with the objects a binary writer cannot take written as text

    mismatch_pos & mismatch_pos_per_alignment are keyed by position, & arrow will not write a dict
    whose keys are numbers, so they go out as the text a .csv would have held & come back through
    literal_eval. reads_aligned is deliberately NOT converted: it is a list of read indexes, which
    arrow stores as a real list column. That is where the saving is -- on a 4,000 reference library
    at 2M reads, 17.6 MB of csv becomes 6.0 MB, & reading it back drops from 2.6 s to 0.1 s,
    because nothing has to be parsed out of text.

    Parameters:
    df (dataframe): table to write
    """
    out = df.copy()
    for col in out.columns:
        if out[col].dtype!=object:
            continue
        if any(isinstance(value,dict) for value in out[col]):
            out[col] = [value if value is None else str(value) for value in out[col]]
        elif any(isinstance(value,tuple) for value in out[col]): # align_dims
            out[col] = [value if value is None else str(value) for value in out[col]]
    return out

def alignment_files(dir: str) -> list:
    """
    alignment_files(): the alignment tables of a directory, 1 per fastq name

    A directory may hold the same sample in more than 1 format if it was run twice with different
    align_suf. The newest wins, as it does for Signature files.

    Parameters:
    dir (str): directory holding the tables
    """
    by_name = {}
    for fn in sorted(os.listdir(dir)):
        for suf in ALIGN_SUFS:
            if fn.endswith(suf) and fn!=ALIGN_STATS_PROGRESS:
                name = fn[:-len(suf)]
                pt = os.path.join(dir, fn)
                if name not in by_name or os.path.getmtime(pt) > os.path.getmtime(by_name[name]):
                    if name in by_name:
                        print(f'Warning: {name} is in this directory in more than 1 format; using the newest')
                    by_name[name] = pt
                break
    return [by_name[name] for name in sorted(by_name, key=t.natural_key)]

def alignment_name(pt: str) -> str:
    """
    alignment_name(): the fastq name an alignment table belongs to, without its suffix

    Parameters:
    pt (str): alignment table path
    """
    fn = os.path.basename(pt)
    for suf in ALIGN_SUFS:
        if fn.endswith(suf):
            return fn[:-len(suf)]
    return os.path.splitext(fn)[0]

def _align_pt(out_dir: str, fastq_name: str) -> str:
    """
    _align_pt(): this fastq file's finished table, whatever format it was written in

    Parameters:
    out_dir (str): count_region()/count_alignments() output directory
    fastq_name (str): fastq name (no suffix)
    """
    for suf in ALIGN_SUFS:
        pt = os.path.join(out_dir, f'{fastq_name}{suf}')
        if os.path.exists(pt):
            return pt
    return None

def _align_part_dir(out_dir: str) -> str:
    """_align_part_dir(): where a run that is still going keeps its working files"""
    return os.path.join(out_dir, ALIGN_PART_DIR)

def _align_part_pt(out_dir: str, fastq_name: str, align_suf: str='.csv') -> str:
    """
    _align_part_pt(): the checkpoint of a fastq file that has not been aligned all the way

    Parameters:
    out_dir (str): count_region()/count_alignments() output directory
    fastq_name (str): fastq name (no suffix)
    align_suf (str, optional): format the run is writing (Default: '.csv')
    """
    return os.path.join(_align_part_dir(out_dir), f'{fastq_name}{align_suf}')

def _align_part_found(out_dir: str, fastq_name: str) -> str:
    """_align_part_found(): this fastq file's checkpoint, whatever format it was written in"""
    for suf in ALIGN_SUFS:
        pt = _align_part_pt(out_dir=out_dir, fastq_name=fastq_name, align_suf=suf)
        if os.path.exists(pt):
            return pt
    return None

def align_done(out_dir: str, fastq_name: str) -> bool:
    """
    align_done(): has this fastq file already been aligned all the way through?

    The checkpoint used to be written to the finished file's own path, so a table in out_dir could
    be either a sample that finished or a sample that was killed half way. They are kept apart now:
    a checkpoint lives in the part directory & the finished table is moved into place in 1 step, so
    a table in out_dir is proof the pass ran to the end.

    Parameters:
    out_dir (str): count_region()/count_alignments() output directory
    fastq_name (str): fastq name (no suffix)
    """
    return _align_pt(out_dir=out_dir, fastq_name=fastq_name) is not None

def align_part_clear(out_dir: str, fastq_name: str):
    """
    align_part_clear(): throw away a fastq file's checkpoint

    Parameters:
    out_dir (str): count_region()/count_alignments() output directory
    fastq_name (str): fastq name (no suffix)
    """
    for suf in ALIGN_SUFS:
        pt = _align_part_pt(out_dir=out_dir, fastq_name=fastq_name, align_suf=suf)
        if os.path.exists(pt):
            os.remove(pt)

def _restore_alignment_state(out_dir: str, fastq_name: str, align_col: str) -> tuple:
    """
    _restore_alignment_state(): pick an alignment pass up from its checkpoint

    Everything the pass accumulates is in the checkpoint already -- the count per reference, the
    read indexes behind it, the uncovered positions & their total -- so a killed run does not have
    to align those reads again. What is NOT in the table is how far the pass had got, because
    reads_processed counts the reads the stream had handed over, which is 1 ahead of the reads the
    alignment had finished with. That index is written into the checkpoint as its own column.

    Returns (dc_alignments, dc_aligned_reads, dc_mismatch_num, dc_mismatch_pos, start_s), or None
    when there is no checkpoint to pick up.

    Parameters:
    out_dir (str): count_region()/count_alignments() output directory
    fastq_name (str): fastq name (no suffix)
    align_col (str): align column name in the annotated reference library
    """
    pt = _align_part_found(out_dir=out_dir, fastq_name=fastq_name)
    if pt is None:
        return None
    df = io.get(pt=pt, literal_eval=True)
    for col in [align_col, 'alignments', 'reads_aligned', 'mismatch_num', 'mismatch_pos', ALIGN_UPTO_COL]:
        if col not in df.columns:
            print(f'Warning: {os.path.basename(pt)} has no {col} column; starting {fastq_name} over')
            return None
    dc_alignments = {ref:int(n) for ref,n in zip(df[align_col], df['alignments'])}
    dc_aligned_reads = {ref:list(reads) for ref,reads in zip(df[align_col], df['reads_aligned'])}
    dc_mismatch_num = {ref:int(n) for ref,n in zip(df[align_col], df['mismatch_num'])}
    dc_mismatch_pos = {ref:Counter({int(pos):int(n) for pos,n in (counts or {}).items()})
                       for ref,counts in zip(df[align_col], df['mismatch_pos'])}
    return dc_alignments, dc_aligned_reads, dc_mismatch_num, dc_mismatch_pos, int(df[ALIGN_UPTO_COL].iloc[0])

def _align_stats_pt(out_dir: str) -> str:
    """_align_stats_pt(): where the stats rows of samples that finished are kept between runs"""
    return os.path.join(_align_part_dir(out_dir), ALIGN_STATS_PROGRESS)

def _align_stats_read(out_dir: str, columns: list) -> list:
    """
    _align_stats_read(): the stats rows of samples earlier runs finished

    A resumed run skips the samples it already did, so their counts never pass through it again.
    They are kept here instead, & go into the stats file with this run's own.

    Parameters:
    out_dir (str): count_region()/count_alignments() output directory
    columns (list): stats columns, in order
    """
    pt = _align_stats_pt(out_dir)
    if not os.path.exists(pt):
        return []
    df = io.get(pt=pt)
    if [col for col in columns if col not in df.columns]:
        print(f'Warning: {ALIGN_STATS_PROGRESS} does not match these stats; its rows are left out')
        return []
    return [tuple(row) for row in df[columns].itertuples(index=False, name=None)]

def _align_stats_append(out_dir: str, columns: list, row: tuple):
    """
    _align_stats_append(): keep 1 finished sample's stats row for a run that picks up after this one

    Parameters:
    out_dir (str): count_region()/count_alignments() output directory
    columns (list): stats columns, in order
    row (tuple): the finished sample's row
    """
    # A sample gets 1 row, not 1 per time it was run: a finished table that was deleted by hand
    # leaves the progress row behind, & that sample is aligned again on the next run.
    rows = [kept for kept in _align_stats_read(out_dir=out_dir, columns=columns) if kept[0]!=row[0]]
    rows.append(row)
    os.makedirs(_align_part_dir(out_dir), exist_ok=True)
    io.save(obj=pd.DataFrame(rows, columns=columns), file=_align_stats_pt(out_dir))

def _align_start(out_dir: str, resume: bool):
    """
    _align_start(): a clean slate when resume is off, & nothing to do when it is on

    The stats rows themselves are not carried in memory: every sample that finishes writes its row
    to the progress file, & the stats file is written from that at the end. 1 place holds them, so
    a sample cannot end up with a row from this run & a row from an earlier one.

    Parameters:
    out_dir (str): count_region()/count_alignments() output directory
    resume (bool): pick earlier runs up, rather than starting every sample over
    """
    if resume:
        return
    part_dir = _align_part_dir(out_dir) # resume off means start over, so nothing is carried
    if os.path.isdir(part_dir):
        print(f'resume=False: clearing {ALIGN_PART_DIR}, so every sample is aligned again')
        shutil.rmtree(part_dir)

def _align_skip(out_dir: str, fastq_name: str, resume: bool) -> bool:
    """
    _align_skip(): has an earlier run already finished this fastq file?

    Parameters:
    out_dir (str): count_region()/count_alignments() output directory
    fastq_name (str): fastq name (no suffix)
    resume (bool): pick earlier runs up, rather than starting every sample over
    """
    if resume and align_done(out_dir=out_dir, fastq_name=fastq_name):
        print(f'{fastq_name} was already aligned all the way through; skipping it')
        return True
    return False

def mismatch_alignments(align_col: str, out_dir: str, fastq_name: str,
                        fastq_df_ref: pd.DataFrame, dc_alignments: dict, dc_aligned_reads: dict,
                        dc_alignments_mismatch_pos: dict, dc_alignments_mismatch_num: dict, 
                        return_df: bool=False, exact: bool=False, part_at: int=None,
                        align_suf: str='.csv') -> pd.DataFrame:
    '''
    mismatch_alignments(): Compute & save mismatch number and position per alignment; enables checkpoints

    Parameters:
    align_col (str): align column name in the annotated library reference file
    out_dir (str): directory for output files
    fastq_name (str): name of fastq file
    fastq_df_ref (dataframe): annotated reference library dataframe
    dc_alignments (dict): dictionary of alignments
    dc_aligned_reads (dict): dictionary of aligned reads
    dc_alignments_mismatch_pos (dict): dictionary of Counters, 1 per reference, of how many times
                                       each reference position went uncovered
    dc_alignments_mismatch_num (dict): dictionary of mismatch numbers
    return_df (bool, optional): return dataframe (Default: False)
    exact (bool): perform exact matching only
    part_at (int, optional): reads whose alignment is finished; given one, this is a checkpoint &
                             goes to the part directory carrying that index, rather than the
                             finished table (Default: None => the finished table)
    align_suf (str, optional): format to write (Default: '.csv')
    
    Dependencies: count_region(), count_alignments(), perform_alignments(), pandas, tidy
    '''
    # Merge alignment dictionaries into a fastq dataframe
    print('Merge alignment dictionaries into a fastq dataframe')
    df_alignments = pd.DataFrame(dc_alignments.items(),columns=[align_col,'alignments'])
    df_aligned_reads = pd.DataFrame(dc_aligned_reads.items(),columns=[align_col,'reads_aligned'])
    df_alignments_mismatch_num = pd.DataFrame(dc_alignments_mismatch_num.items(),columns=[align_col,'mismatch_num'])
    df_alignments_mismatch_pos = pd.DataFrame([(ref,dict(counts)) for ref,counts in dc_alignments_mismatch_pos.items()],
                                              columns=[align_col,'mismatch_pos'])
    df_fastq = pd.merge(left=fastq_df_ref,right=df_alignments,on=align_col)
    df_fastq['alignments_fraction'] = [alignments/reads_processed for (alignments,reads_processed) in t.zip_cols(df=df_fastq,cols=['alignments','reads_processed'])]
    df_fastq['alignments_percent'] = [frac*100 for frac in df_fastq['alignments_fraction']]
    df_fastq = pd.merge(left=df_fastq,right=df_aligned_reads,on=align_col)
    df_fastq = pd.merge(left=df_fastq,right=df_alignments_mismatch_num,on=align_col)
    df_fastq = pd.merge(left=df_fastq,right=df_alignments_mismatch_pos,on=align_col)
    
    # Calculate mismatch num & position per alignment
    if not exact:
        print('Calculate mismatch num & position per alignment')
        mismatch_num_per_alignment_ls = []
        mismatch_pos_per_alignment_ls = []
        for (ref,mismatch_pos,mismatch_num,alignments) in t.zip_cols(df=df_fastq,cols=[align_col,'mismatch_pos','mismatch_num','alignments']):
            if alignments==0:
                mismatch_num_per_alignment_ls.append(0)
                mismatch_pos_per_alignment_ls.append({pos:0 for pos in range(1,len(ref)+1)})
            else:
                mismatch_num_per_alignment_ls.append(mismatch_num/alignments)
                mismatch_pos_per_alignment_ls.append({pos:mismatch_pos.get(pos,0)/alignments for pos in range(1,len(ref)+1)})
        df_fastq['mismatch_num_per_alignment'] = mismatch_num_per_alignment_ls
        df_fastq['mismatch_pos_per_alignment'] = mismatch_pos_per_alignment_ls
    
    # Save & return fastq dataframe. Either way it is written in the part directory & moved into
    # place, so neither file is ever seen half written.
    print('Save & return fastq dataframe')
    part_dir = _align_part_dir(out_dir)
    os.makedirs(part_dir, exist_ok=True)
    if part_at is not None: # A checkpoint, carrying how far the pass got
        df_fastq = df_fastq.copy()
        df_fastq[ALIGN_UPTO_COL] = [part_at]*len(df_fastq)
        pt = _align_part_pt(out_dir=out_dir, fastq_name=fastq_name, align_suf=align_suf)
    else: # The finished table; a file at this path means the pass ran to the end
        pt = os.path.join(out_dir, f'{fastq_name}{align_suf}')
    tmp = os.path.join(part_dir, f'{fastq_name}.writing{align_suf}')
    io.save(obj=_alignment_text(df_fastq), file=tmp)
    os.makedirs(os.path.dirname(pt), exist_ok=True)
    os.replace(tmp, pt)
    if part_at is None: # The checkpoint is spent, & so is the same sample in another format
        align_part_clear(out_dir=out_dir, fastq_name=fastq_name)
        for suf in ALIGN_SUFS:
            stale = os.path.join(out_dir, f'{fastq_name}{suf}')
            if suf!=align_suf and os.path.exists(stale):
                os.remove(stale)
                print(f'Removed {os.path.basename(stale)}: {fastq_name} is written as {align_suf} now')
    if return_df: return df_fastq

def perform_alignments(align_col: str, out_dir: str, fastq_name: str, fastq_df_ref: pd.DataFrame,
                       aligner: PairwiseAligner, seqs, memories: list, align_ckpt: int, exact: bool,
                       tally: dict=None, align_dims: tuple=(0,0), resume: bool=True,
                       align_suf: str='.csv') -> pd.DataFrame:
    '''
    perform_alignments(): perform alignments on fastq reads using PairwiseAligner and compute mismatches using mismatch_alignments()

    Parameters:
    align_col (str): align column name in the annotated library reference file
    out_dir (str): directory for output files
    fastq_name (str): name of fastq file
    fastq_df_ref (dataframe): annotated reference library dataframe
    aligner (PairwiseAligner): pairwise aligner object
    seqs (iterable): sequences to align, 1 at a time; a generator is the point, since a list of
                     them is the whole fastq file in memory
    memories (list): list of memory timers
    align_ckpt (int): alignment checkpoint interval
    exact (bool): perform exact matching only
    tally (dict, optional): counters the sequence stream updates as it is read; given one, the read
                            totals are written onto the table here, once they are known (Default:
                            None => the caller has already written them)
    align_dims (tuple, optional): (start_i, end_i) the run is aligning (Default: (0,0) => all)
    resume (bool, optional): pick up from a checkpoint this fastq file already has, rather than
                             aligning it from the 1st read again (Default: True)
    align_suf (str, optional): format to write the table & its checkpoints with (Default: '.csv')
    
    Dependencies: Bio.SeqIO, gzip, os, pandas, Bio.Seq.Seq, Bio.PairwiseAligner, count_region(), count_alignments(), perform_alignments(), io, tidy
    '''
    print('Perform alignments')
    dc_alignments = {ref:0 for ref in fastq_df_ref[align_col]}
    dc_aligned_reads = {ref:[] for ref in fastq_df_ref[align_col]}
    dc_alignments_mismatch_num = {ref:0 for ref in fastq_df_ref[align_col]}
    # A count per reference position rather than every position of every read: the list this used
    # to be was the only thing here that grew without bound, since a read the alignment could not
    # cover adds 1 entry per position it missed & nothing ever takes them out again. Its only use
    # was as a histogram over the reference, which is what it now holds.
    dc_alignments_mismatch_pos = {ref:Counter() for ref in fastq_df_ref[align_col]}

    # Pick up where a killed run left off, if it left anything
    start_s = 0
    if resume:
        restored = _restore_alignment_state(out_dir=out_dir, fastq_name=fastq_name, align_col=align_col)
        if restored is not None:
            dc_alignments, dc_aligned_reads, dc_alignments_mismatch_num, dc_alignments_mismatch_pos, start_s = restored
            print(f'Resuming {fastq_name} from read {start_s+1}')

    # The file is no longer read before this loop, so how many reads there are is not known yet.
    # The reads before start_s are still parsed -- the stream has to run past them to reach the
    # rest, & the counts of the whole file are rebuilt as it does -- but they are not aligned again.
    for s,seq in enumerate(seqs): # Iterate though sequences
        if s<start_s:
            continue
        if s==start_s: # Initial alignment status
            print(f'{s+1} reads in')
        elif s%align_ckpt==0: # Alignment status; save checkpoint
            print(f'{s+1} reads in')
            if tally is not None: # the counts as they stand, so the checkpoint is self-consistent
                _attach_read_totals(fastq_df_ref=fastq_df_ref, tally=tally, align_dims=align_dims)
            mismatch_alignments(align_col=align_col, out_dir=out_dir, fastq_name=fastq_name, fastq_df_ref=fastq_df_ref,
                                dc_alignments=dc_alignments, dc_aligned_reads=dc_aligned_reads,
                                dc_alignments_mismatch_pos=dc_alignments_mismatch_pos, dc_alignments_mismatch_num=dc_alignments_mismatch_num, exact=exact,
                                part_at=s, align_suf=align_suf) # reads 0..s-1 are done; read s has not been aligned yet
            memories.append(memory_timer(task=f"{fastq_name} (align {s+1} reads in)"))

        if seq is None: # Missing region or empty read
            continue

        found_exact = False 
        for i,ref in enumerate(fastq_df_ref[align_col]): # Iterate though reference sequences (exact matches)
            if str(ref) == str(seq[0:len(ref)]): # Exact match
                aligned_i = aligner.align(ref.upper(), seq[0:len(ref)].upper())[0].aligned[0] # trim ngs sequence to reference sequence & align
                ref_i = fastq_df_ref.iloc[i][align_col]
                dc_alignments[ref_i] = dc_alignments[ref_i]+1
                dc_aligned_reads[ref_i].append(s)

                found_exact = True
                break

        if not exact: # Allow non-exact matches
            if not found_exact: # No exact match found; perform alignments
                seq_alignments_scores = []
                seq_alignments_aligned = []

                for ref in fastq_df_ref[align_col]: # Iterate though reference sequences
                    seq_alignment = aligner.align(ref.upper(), seq[0:len(ref)].upper()) # trim ngs sequence to reference sequence & align
                    seq_alignments_scores.append(seq_alignment[0].score) # Save highest alignment score
                    seq_alignments_aligned.append(seq_alignment[0].aligned[0]) # Save alignment matches

                # Isolate maximum score alignment
                i = seq_alignments_scores.index(max(seq_alignments_scores))
                ref_i = fastq_df_ref.iloc[i][align_col]
                aligned_i = seq_alignments_aligned[i]
                dc_alignments[ref_i] = dc_alignments[ref_i]+1
                dc_aligned_reads[ref_i].append(s)
        
        else: # Exact matches only
            if not found_exact: # No exact match found; skip
                continue

        # Find & quantify mismatches (Change zero-indexed to one-indexed)
        mismatch_pos = []
        if len(aligned_i) == 1: 
            (a1,b1) = aligned_i[0]
            if (a1==0)&(b1==len(ref_i)-1): mismatch_pos.extend([])
            elif a1==0: mismatch_pos.extend([k+1 for k in range(b1+1,len(ref_i))])
            elif b1==len(ref_i)-1: mismatch_pos.extend([k+1 for k in range(0,a1-1)])
            else: mismatch_pos.extend([j+1 for j in range(0,a1-1)] + [k+1 for k in range(b1+1,len(ref_i))])
        else:
            for j in range(len(aligned_i)-1):
                (a1,b1) = aligned_i[j]
                (a2,b2) = aligned_i[j+1]
                if (j==0)&(a1!=0): mismatch_pos.extend([k+1 for k in range(0,a1-1)])
                if (j==len(aligned_i)-2)&(b2!=len(ref_i)-1): mismatch_pos.extend([k+1 for k in range(b2+1,len(ref_i))])
                mismatch_pos.extend([k+1 for k in range(b1+1,a2-1)])
        dc_alignments_mismatch_num[ref_i] = dc_alignments_mismatch_num[ref_i] + len(mismatch_pos)
        dc_alignments_mismatch_pos[ref_i].update(mismatch_pos)

    # The pass is over, so the read totals are final
    if tally is not None:
        _attach_read_totals(fastq_df_ref=fastq_df_ref, tally=tally, align_dims=align_dims)

    # Perform mismatch alignments and return fastq dataframe
    return mismatch_alignments(align_col=align_col, out_dir=out_dir, fastq_name=fastq_name, fastq_df_ref=fastq_df_ref,
                               dc_alignments=dc_alignments, dc_aligned_reads=dc_aligned_reads,
                               dc_alignments_mismatch_pos=dc_alignments_mismatch_pos, dc_alignments_mismatch_num=dc_alignments_mismatch_num, exact=exact,
                               return_df=True, align_suf=align_suf)
    
def plot_alignments(fastq_alignments: dict | str, align_col: str, id_col: str,
                    out_dir: str, plot_suf: str='.all', show:bool=False, exact:bool=False, **plot_kwargs):
    ''' 
    plot_alignments(): generate line & distribution plots from fastq alignments dictionary
    
    Parameters:
    fastq_alignments (dict | str): fastq alignments dictionary from count_region() or count_alignments()
    align_col (str): align column name in the annotated library reference file
    id_col (str): id column name in the annotated library reference file
    fastq_dir (str): directory with fastq files
    out_dir (str): directory for output files
    plot_suf (str, optional): plot type suffix with '.' (Default: '.all' => .png, .pdf, & .svg)
    show (bool, optional): show plots (Default: False)
    exact (bool, optional): perform exact matching only (Default: False)
    **plot_kwargs (optional): plot key word arguments

    Dependencies: pandas & plot
    '''
    # Get dictionary from directory path if needed
    if type(fastq_alignments)==str: 
        fastq_alignments = io.get_dir(fastq_alignments, literal_eval=True)
    
    for fastq_name,df_fastq in fastq_alignments.items(): # Iterate through dictionary
        
        # Plot mismatch position per alignment
        if not exact:
            print('Plot mismatch position per alignment')
            
            out_dir_fastq_name = os.path.join(out_dir,fastq_name)
            df_fastq_plot = pd.DataFrame()
            for align,id,mismatch_pos_per_alignment in t.zip_cols(df=df_fastq,cols=[align_col,id_col,'mismatch_pos_per_alignment']):
                df_fastq_plot_align = pd.DataFrame({align_col:[align]*len(mismatch_pos_per_alignment), # Obtain individual alignments
                                                    id_col:[id]*len(mismatch_pos_per_alignment),
                                                    'mismatch_pos':list(mismatch_pos_per_alignment.keys()),
                                                    'mismatch_pos_per_alignment':list(mismatch_pos_per_alignment.values())})

                p.scat(graph='line',df=df_fastq_plot_align,x='mismatch_pos',y='mismatch_pos_per_alignment', # Plot mismatches for each alignment
                    title=f'{fastq_name} {id}',x_axis='Alignment Position',y_axis='Mismatches/Alignment',y_axis_dims=(0,1),
                    file=os.path.join(out_dir_fastq_name, f'{id.replace(".","_")}{plot_suf}'),
                    show=show,**plot_kwargs)
                
                df_fastq_plot = pd.concat(objs=[df_fastq_plot,df_fastq_plot_align]).reset_index(drop=True) # Group alignment mismatches

            p.scat(graph='line',df=df_fastq_plot,x='mismatch_pos',y='mismatch_pos_per_alignment',cols=id_col, # Plot mismatches for each alignment
                title=f'{fastq_name}',x_axis='Alignment Position',y_axis='Mismatches/Alignment',y_axis_dims=(0,1),
                file=os.path.join(out_dir_fastq_name, f'alignment_mismatches{plot_suf}'),legend_ncol=int(math.ceil(len(df_fastq_plot[id_col].value_counts())/20)),
                show=show,**plot_kwargs)

        p.dist(graph='hist',df=df_fastq,x='alignments',x_axis_dims=(0,max(df_fastq['alignments'])),
               title=f'{fastq_name}',file=os.path.join(out_dir_fastq_name, f'alignments{plot_suf}'),
               show=show,**plot_kwargs)

def count_region(df_ref: pd.DataFrame | str, align_col: str, id_col: str,
                 fastq_dir: str, df_motif5: pd.DataFrame | str, df_motif3: pd.DataFrame | str,
                 out_dir: str, fastq_col: str=None, match_score: float = 2, mismatch_score: float = -1, 
                 open_gap_score: float = -10, extend_gap_score: float = -0.1, align_dims: tuple=(0,0),
                 align_ckpt: int=10000, plot_suf: str=None, show: bool=False, return_dc: bool=False, exact: bool=False,
                 resume: bool=True, align_suf: str='.parquet', sh: bool=False,
                 **plot_kwargs) -> dict[pd.DataFrame]:
    ''' 
    count_region(): align read region from fastq directory to the annotated library with mismatches; plot and return fastq alignments dictionary

    Parameters:
    df_ref (dataframe | str): annotated reference library dataframe (or file path)
    align_col (str): align column name in the annotated reference library
    id_col (str): id column name in the annotated reference library
    fastq_dir (str): directory with fastq files
    df_motif5 (dataframe | str): 5' motif dataframe (or file path)
    df_motif3 (dataframe | str): 3' motif dataframe (or file path)
    out_dir (str): directory for output files
    fastq_col (str, optional): fastq column name in the annotated reference library (Default: None)
    match_score (float, optional): match score for pairwise alignment (Default: 2)
    mismatch_score (float, optional): mismatch score for pairwise alignment (Default: -1)
    open_gap_score (float, optional): open gap score for pairwise alignment (Default: -10)
    extend_gap_score (float, optional): extend gap score for pairwise alignment (Default: -0.1)
    align_dims (tuple, optional): (start_i, end_i) alignments per fastq file to save compute (Default: None)
    align_ckpt (int, optional): save checkpoints for alignments (Default: 10000)
    plot_suf (str, optional): plot file suffix (Default: None => no plot, '.all' => .png, .pdf, & .svg)
    show (bool, optional): show plots (Default: False)
    return_dc (bool, optional): return fastqs dictionary (Default: False)
    exact (bool, optional): perform exact matching only (Default: False)
    resume (bool, optional): carry on from what earlier runs finished -- skip a fastq file that was
                             aligned all the way through, & pick a killed one up from its
                             checkpoint (Default: True)
    align_suf (str, optional): '.parquet' (Default), '.csv' (human-readable) or '.csv.gz'. parquet
                               holds reads_aligned as a real list of read indexes rather than text,
                               which is where its size & speed come from (Default: '.parquet')
    sh (bool, optional): combine output log files into a single file in working directory (Default: False)
    **plot_kwargs (optional): plot key word arguments

    Dependencies: Bio.SeqIO, gzip, os, pandas, Bio.Seq.Seq, Bio.PairwiseAligner, mismatch_alignments(), perform_alignments(), plot_alignments(), memory_timer(), io, tidy
    '''
    # Initialize timer
    memory_timer(reset=True)

    # Intialize the aligner
    aligner = PairwiseAligner()
    aligner.mode = 'global'  # Use 'local' for local alignment
    aligner.match_score = match_score  # Score for a match
    aligner.mismatch_score = mismatch_score  # Penalty for a mismatch; applied to both strands
    aligner.open_gap_score = open_gap_score  # Penalty for opening a gap; applied to both strands
    aligner.extend_gap_score = extend_gap_score  # Penalty for extending a gap; applied to both strands

    # Get dataframes from file path if needed
    if type(df_ref)==str: 
        df_ref = io.get(df_ref)
    if type(df_motif5)==str: 
        df_motif5 = io.get(df_motif5)
    if type(df_motif3)==str: 
        df_motif3 = io.get(df_motif3)
    
    # Check dataframe for alignment, id, & fastq columns
    if align_col not in df_ref.columns.tolist():
        raise Exception(f'Missing alignment column: {align_col}') 
    if id_col not in df_ref.columns.tolist():
        raise Exception(f'Missing id column: {id_col}')
    if fastq_col is not None:
        if fastq_col not in df_ref.columns.tolist():
            raise Exception(f'Missing fastq column: {fastq_col}')
    df_ref[align_col] = df_ref[align_col].str.upper() 

    # Check for fastq_file, start_i and end_i columns
    if 'fastq_file' not in df_motif5.columns.tolist():
        raise Exception('Missing column in df_motif5: fastq_file') 
    if 'end_i' not in df_motif5.columns.tolist():
        raise Exception('Missing column in df_motif5: end_i') 
    if 'fastq_file' not in df_motif3.columns.tolist():
        raise Exception('Missing column in df_motif3: fastq_file') 
    if 'start_i' not in df_motif3.columns.tolist():
        raise Exception('Missing column in df_motif3: start_i') 

    # Check if align_dims is a tuple of length 2 with start_i greater than end_i
    if align_dims is None:
        align_dims=(0,0)
    elif not isinstance(align_dims, tuple) or len(align_dims) != 2:
        raise ValueError(f"align_dims={align_dims} was not a tuple of length 2")
    else:
        if align_dims[0]<0 or align_dims[1]<0:
            raise ValueError(f"align_dims={align_dims} needs to be greater than 0")
        if align_dims[1]<align_dims[0]:
            raise ValueError(f"align_dims={align_dims} needs to be in the form (start_i, end_i)")

    # Check if align_ckpt is a positive integer
    if not isinstance(align_ckpt, int) or align_ckpt <= 0:
        raise ValueError(f"align_ckpt={align_ckpt} needs to be a positive integer")
    
    align_suf = align_suffix(align_suf) # falls back to .csv.gz where pyarrow is not installed

    # Memory & stats reporting. Each sample writes its stats row to the part directory as it
    # finishes & the stats file is written from there, so a run that skipped samples an earlier
    # one did still reports every sample.
    memories = []
    _align_start(out_dir=out_dir, resume=resume)

    # Make fastqs dictionary
    if return_dc: fastqs = dict()
    for fastq_file in os.listdir(fastq_dir): # Iterate through fastq files
        
        print(f"Processing {fastq_file}...") # Get reads
        if fastq_file.endswith(".fastq.gz"): # Compressed fastq
            fastq_name = fastq_file[:-len(".fastq.gz")] # Get fastq name
        elif fastq_file.endswith(".fastq"): # Uncompressed fastq
            fastq_name = fastq_file[:-len(".fastq")] # Get fastq name
        else: # Not a fastq file
            print("Not a fastq file")
            continue
        if _align_skip(out_dir=out_dir, fastq_name=fastq_name, resume=resume): # Done by an earlier run
            if return_dc: fastqs[fastq_name] = io.get(pt=_align_pt(out_dir=out_dir, fastq_name=fastq_name), literal_eval=True)
            continue
        fastq_motif5 = df_motif5[df_motif5['fastq_file']==fastq_file].reset_index(drop=True) # Isolate fastq motif5 info
        fastq_motif3 = df_motif3[df_motif3['fastq_file']==fastq_file].reset_index(drop=True) # Isolate fastq motif3 info
        if fastq_col is not None: fastq_df_ref = df_ref[df_ref[fastq_col]==fastq_file].reset_index(drop=True) # Isolate fastq reference library info (if needed)
        else: fastq_df_ref = df_ref.copy()

        # Read & align a region at a time, rather than every region of the file before the 1st
        # alignment: what is held is now a read, not a sample.
        tally = _read_tally()
        seqs = (region for region,_ in # the quality scores are count_signatures' business, not ours
                _iter_fastq_regions(fastq_dir=fastq_dir, fastq_file=fastq_file, tally=tally, align_dims=align_dims,
                                    fastq_motif5=fastq_motif5, fastq_motif3=fastq_motif3))

        # Perform alignments, compute mismatches, & append to fastq dataframe to dictionary
        df_fastq = perform_alignments(align_col=align_col, out_dir=out_dir, fastq_name=fastq_name, fastq_df_ref=fastq_df_ref,
                                      aligner=aligner, seqs=seqs, memories=memories, align_ckpt=align_ckpt, exact=exact,
                                      tally=tally, align_dims=align_dims, resume=resume, align_suf=align_suf)
        if return_dc: fastqs[fastq_name]=df_fastq

        # Now the pass is over, the read counts are known
        reads = tally['reads']
        processed_reads = tally['processed']
        print(f'{fastq_name}:\t{processed_reads} reads\t=>\t{tally["regions"]} reads;\t{tally["missing5"]} missing motif5;\t{tally["missing3"]} missing motif3;\t{tally["overlap53"]} motif overlaps')
        row = (fastq_name, reads, processed_reads,
               tally['regions'], tally['missing5'], tally['missing3'], tally['overlap53'],
               processed_reads/reads, tally['regions']/processed_reads,
               processed_reads/reads*100, tally['regions']/processed_reads*100)
        _align_stats_append(out_dir=out_dir, columns=COUNT_REGION_STATS_COLS, row=row) # & for a later run
        memories.append(memory_timer(task=f"{fastq_name} (region/aligned)"))

        # Plot mismatch position per alignment
        if plot_suf is not None: 
            plot_alignments(fastq_alignments={fastq_name:df_fastq}, align_col=align_col, id_col=id_col,
                            out_dir=out_dir, plot_suf=plot_suf, show=show, exact=exact, **plot_kwargs)
        
    # Save and return
    memories.append(memory_timer(task='count_region()'))
    io.save(obj=pd.DataFrame(_align_stats_read(out_dir=out_dir, columns=COUNT_REGION_STATS_COLS), columns=COUNT_REGION_STATS_COLS),
            file=os.path.join(out_dir,'.count_region', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_stats.csv'))
    io.save(obj=pd.DataFrame(memories, columns=['Task','Memory, MB','Time, s']),
            file=os.path.join(out_dir,'.count_region', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_memories.csv'))
    if sh == True: io.combine(in_dir=os.path.join(out_dir,'.count_region'), out_dir='./count_region', out_file=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}.log', suffixes=['.csv'])
    if return_dc: return fastqs

def count_alignments(df_ref: pd.DataFrame | str, align_col: str, id_col: str,
                     fastq_dir: str, out_dir: str, fastq_col: str=None, match_score: float = 2, mismatch_score: float = -1, 
                     open_gap_score: float = -10, extend_gap_score: float = -0.1, align_dims: tuple=(0,0),
                     align_ckpt: int=10000, plot_suf: str=None, show: bool=False, return_dc: bool=False, exact: bool=False,
                     resume: bool=True, align_suf: str='.parquet', sh: bool=False,
                     **plot_kwargs) -> dict[pd.DataFrame]:
    ''' 
    count_alignments(): align reads from fastq directory to annotated library with mismatches; plot and return fastq alignments dictionary
    
    Parameters:
    df_ref (dataframe | str): annotated reference library dataframe (or file path)
    align_col (str): align column name in the annotated reference library
    id_col (str): id column name in the annotated reference library
    fastq_dir (str): directory with fastq files
    out_dir (str): directory for output files
    fastq_col (str, optional): fastq column name in the annotated reference library (Default: None)
    match_score (float, optional): match score for pairwise alignment (Default: 2)
    mismatch_score (float, optional): mismatch score for pairwise alignment (Default: -1)
    open_gap_score (float, optional): open gap score for pairwise alignment (Default: -10)
    extend_gap_score (float, optional): extend gap score for pairwise alignment (Default: -0.1)
    align_dims (tuple, optional): (start_i, end_i) alignments per fastq file to save compute (Default: None)
    align_ckpt (int, optional): save checkpoints for alignments (Default: 10000)
    plot_suf (str, optional): plot file suffix (Default: None => no plot, '.all' => .png, .pdf, & .svg)
    show (bool, optional): show plots (Default: False)
    return_dc (bool, optional): return fastqs dictionary (Default: False)
    exact (bool, optional): perform exact matching only (Default: False)
    resume (bool, optional): carry on from what earlier runs finished -- skip a fastq file that was
                             aligned all the way through, & pick a killed one up from its
                             checkpoint (Default: True)
    align_suf (str, optional): '.parquet' (Default), '.csv' (human-readable) or '.csv.gz'. parquet
                               holds reads_aligned as a real list of read indexes rather than text,
                               which is where its size & speed come from (Default: '.parquet')
    sh (bool, optional): combine output log files into a single file in working directory (Default: False)
    **plot_kwargs (optional): plot key word arguments

    Dependencies: Bio.SeqIO, gzip, os, pandas, Bio.Seq.Seq, Bio.PairwiseAligner, mismatch_alignments(), perform_alignments(), plot_alignments(), memory_timer(), io, tidy
    '''
    # Initialize timer
    memory_timer(reset=True)

    # Intialize the aligner
    aligner = PairwiseAligner()
    aligner.mode = 'global'  # Use 'local' for local alignment
    aligner.match_score = match_score  # Score for a match
    aligner.mismatch_score = mismatch_score  # Penalty for a mismatch; applied to both strands
    aligner.open_gap_score = open_gap_score  # Penalty for opening a gap; applied to both strands
    aligner.extend_gap_score = extend_gap_score  # Penalty for extending a gap; applied to both strands

    # Get dataframe from file path if needed
    if type(df_ref)==str: 
        df_ref = io.get(df_ref)
    
    # Check dataframe for alignment and id columns
    if align_col not in df_ref.columns.tolist():
        raise Exception(f'Missing alignment column: {align_col}') 
    if id_col not in df_ref.columns.tolist():
        raise Exception(f'Missing id column: {id_col}')
    if fastq_col is not None:
        if fastq_col not in df_ref.columns.tolist():
            raise Exception(f'Missing fastq column: {fastq_col}')
    df_ref[align_col] = df_ref[align_col].str.upper() 
    
    align_suf = align_suffix(align_suf) # falls back to .csv.gz where pyarrow is not installed

    # Memory & stats reporting. Each sample writes its stats row to the part directory as it
    # finishes & the stats file is written from there, so a run that skipped samples an earlier
    # one did still reports every sample.
    memories = []
    _align_start(out_dir=out_dir, resume=resume)

    # Make fastqs dictionary
    if return_dc: fastqs = dict()
    for fastq_file in os.listdir(fastq_dir): # Iterate through fastq files
        
        print(f"Processing {fastq_file}...") # Get reads
        if fastq_file.endswith(".fastq.gz"): # Compressed fastq
            fastq_name = fastq_file[:-len(".fastq.gz")] # Get fastq name
        elif fastq_file.endswith(".fastq"): # Uncompressed fastq
            fastq_name = fastq_file[:-len(".fastq")] # Get fastq name
        else: # Not a fastq file
            print("Not a fastq file")
            continue
        if _align_skip(out_dir=out_dir, fastq_name=fastq_name, resume=resume): # Done by an earlier run
            if return_dc: fastqs[fastq_name] = io.get(pt=_align_pt(out_dir=out_dir, fastq_name=fastq_name), literal_eval=True)
            continue
        if fastq_col is not None: fastq_df_ref = df_ref[df_ref[fastq_col]==fastq_file].reset_index(drop=True) # Isolate fastq reference library info (if needed)
        else: fastq_df_ref = df_ref.copy()

        # Read & align a read at a time. No motifs here, so the region is the whole read -- which
        # is why holding the file was worse here than in count_region().
        tally = _read_tally()
        seqs = (region for region,_ in # the quality scores are count_signatures' business, not ours
                _iter_fastq_regions(fastq_dir=fastq_dir, fastq_file=fastq_file, tally=tally,
                                    align_dims=align_dims, empty_as_missing=True))

        # Perform alignments, compute mismatches, & append to fastq dataframe to dictionary
        df_fastq = perform_alignments(align_col=align_col, out_dir=out_dir, fastq_name=fastq_name, fastq_df_ref=fastq_df_ref,
                                      aligner=aligner, seqs=seqs, memories=memories, align_ckpt=align_ckpt, exact=exact,
                                      tally=tally, align_dims=align_dims, resume=resume, align_suf=align_suf)
        if return_dc: fastqs[fastq_name]=df_fastq

        # Now the pass is over, the read counts are known
        reads = tally['reads']
        processed_reads = tally['processed']
        empty_reads = tally['empty']
        nonempty_reads = processed_reads - empty_reads
        aligned_reads = df_fastq['alignments'].sum()
        print(f'{fastq_name}:\t{reads} reads;\t {processed_reads} processed reads;\t {nonempty_reads} nonempty reads;\t{empty_reads} empty reads')
        print(f'{fastq_name}:\t{reads} reads;\t {processed_reads} processed reads;\t {aligned_reads} aligned reads')
        memories.append(memory_timer(task=f"{fastq_name} (reads/aligned)"))
        row = (fastq_name, reads,
               processed_reads, empty_reads, nonempty_reads, aligned_reads,
               processed_reads/reads, empty_reads/processed_reads, nonempty_reads/processed_reads, aligned_reads/processed_reads,
               processed_reads/reads*100, empty_reads/processed_reads*100, nonempty_reads/processed_reads*100, aligned_reads/processed_reads*100)
        _align_stats_append(out_dir=out_dir, columns=COUNT_ALIGNMENTS_STATS_COLS, row=row) # & for a later run

        # Plot mismatch position per alignment
        if plot_suf is not None: 
            plot_alignments(fastq_alignments={fastq_name:df_fastq}, align_col=align_col, id_col=id_col,
                            out_dir=out_dir, plot_suf=plot_suf, show=show, exact=exact, **plot_kwargs)

    # Save and return
    memories.append(memory_timer(task='count_alignments()'))
    io.save(obj=pd.DataFrame(_align_stats_read(out_dir=out_dir, columns=COUNT_ALIGNMENTS_STATS_COLS), columns=COUNT_ALIGNMENTS_STATS_COLS),
            file=os.path.join(out_dir,'.count_alignments', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_stats.csv'))
    io.save(obj=pd.DataFrame(memories, columns=['Task','Memory, MB','Time, s']),
            file=os.path.join(out_dir,'.count_alignments', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_memories.csv'))
    if sh == True: io.combine(in_dir=os.path.join(out_dir,'.count_alignments'), out_dir='./count_alignments', out_file=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}.log', suffixes=['.csv'])
    if return_dc: return fastqs

def _fill_paired_alignments(paired_regions_file_df: pd.DataFrame, region_file_df: pd.DataFrame,
                            alignment_col: str, reads_aligned_col: str, reads_processed: int,
                            region_name: str, file_name: str) -> pd.DataFrame:
    """
    _fill_paired_alignments(): write each read's alignment onto that read's row

    reads_aligned holds the read's own index, counted from 0 as count_region() counted it, & row 0
    of the paired table is that read. This used to be a Python loop writing at .at[read-1], which
    was wrong by 1 row & slow: a sample of 2M reads meant 2M .at calls. The indexes go in in one
    go per reference instead.

    A read index at or past reads_processed cannot be placed & is reported rather than silently
    dropped: it means the region table & the read count it carries do not belong together.

    Parameters:
    paired_regions_file_df (dataframe): the paired table, 1 row per read, changed in place
    region_file_df (dataframe): this region's table, 1 row per reference
    alignment_col (str): this region's alignment column
    reads_aligned_col (str): reads_aligned column name
    reads_processed (int): reads in the paired table
    region_name (str): 'region 1' or 'region 2', for the warning
    file_name (str): sample name, for the warning
    """
    values = np.array(paired_regions_file_df[alignment_col], dtype=object)
    out_of_range = 0
    for alignment, reads_aligned in t.zip_cols(df=region_file_df, cols=[alignment_col, reads_aligned_col]):
        if reads_aligned is None or len(reads_aligned)==0:
            continue
        idx = np.asarray(reads_aligned, dtype=np.int64)
        keep = (idx>=0) & (idx<reads_processed)
        out_of_range += int((~keep).sum())
        values[idx[keep]] = alignment
    if out_of_range>0:
        print(f'Warning: {file_name} {region_name} has {out_of_range} read indexes outside its '
              f'{reads_processed} processed reads; they were left out')
    paired_regions_file_df[alignment_col] = values
    return paired_regions_file_df

def plot_paired(df: pd.DataFrame | str, title: str, out_dir: str,  
                id_col: str='ID', desired_col: str='desired', y: Literal['count','fraction']='count',
                plot_suf: str='.all', show: bool=False, **plot_kwargs):
    ''' 
    plot_paired(): generate stacked bar plots from paired_regions() dataframe
    
    Parameters:
    df (dataframe | str): dataframe from paired_regions() or file path
    title (str): plot title and file name
    out_dir (str): directory for output files
    id_col (str, optional): id column name in the paired region file (Default: 'ID')
    desired_col (str, optional): desired column name in the paired region file (Default: 'desired')
    y (str, optional): y axis for plots (Default: 'count', Options: 'count' & 'fraction')
    plot_suf (str, optional): plot type suffix with '.' (Default: '.all' => .png, .pdf, & .svg)
    show (bool, optional): show plots (Default: False)
    **plot_kwargs (optional): plot key word arguments

    Dependencies: pandas & plot
    '''
    # Get dataframe from file path if needed
    if type(df)==str: 
        df = io.get(df, literal_eval=True)

    # Create, save & plot alignment status
    paired_regions_alignment_status_df = df[[desired_col,'alignment_status']].value_counts().reset_index()
    paired_regions_alignment_status_df_sum = sum(paired_regions_alignment_status_df['count'])
    paired_regions_alignment_status_df['fraction'] = [count/paired_regions_alignment_status_df_sum for count in paired_regions_alignment_status_df['count']]
    paired_regions_alignment_status_df['percent'] = [frac*100 for frac in paired_regions_alignment_status_df['fraction']]
    
    io.save(obj=paired_regions_alignment_status_df, file=os.path.join(out_dir, title, 'alignment_status.csv'))
    
    p.stack(df=paired_regions_alignment_status_df,x='alignment_status',y=y,
            cols=desired_col,cols_order=[True,False],vertical=False,figsize=(6,2),
            title=title,file=os.path.join(out_dir, title, f'alignment_status{plot_suf}'),show=show,**plot_kwargs)

    # Create, save & plot alignment distribution
    paired_regions_alignment_distribution_df = df[df['alignment_status']=='region 1 & 2'].copy() # a slice of df, & the next thing done is to write a column
    desired_ID = []
    for id,desired in t.zip_cols(df=paired_regions_alignment_distribution_df,cols=[id_col,desired_col]):
        if desired==True or id=='chimera': desired_ID.append(id)
        else: desired_ID.append('not chimera')
    paired_regions_alignment_distribution_df[id_col] = desired_ID

    io.save(obj=paired_regions_alignment_distribution_df, file=os.path.join(out_dir, title, 'alignment_distribution_per_read.csv'))

    paired_regions_alignment_distribution_df = paired_regions_alignment_distribution_df[[id_col,desired_col]].value_counts().reset_index()
    paired_regions_alignment_distribution_df_sum = sum(paired_regions_alignment_distribution_df['count'])
    paired_regions_alignment_distribution_df['fraction'] = [count/paired_regions_alignment_distribution_df_sum for count in paired_regions_alignment_distribution_df['count']]
    paired_regions_alignment_distribution_df['percent'] = [frac*100 for frac in paired_regions_alignment_distribution_df['fraction']]
    
    io.save(obj=paired_regions_alignment_distribution_df, file=os.path.join(out_dir, title, 'alignment_distribution.csv'))

    p.stack(df=paired_regions_alignment_distribution_df,
            x=desired_col,y=y,cols=id_col,palette_or_cmap='Spectral',x_order=[True,False],vertical=False,
            cols_order=list(paired_regions_alignment_distribution_df[id_col]),
            legend_ncol=4,legend_bbox_to_anchor=(0,-.3),figsize=(10,2),
            title=title,file=os.path.join(out_dir, title, f'alignment_distribution{plot_suf}'),show=show,**plot_kwargs)

def paired_regions(meta_dir: str, region1_dir: str, region2_dir: str, out_dir: str, 
                   id_col: str='ID', desired_col: str='desired', 
                   region1_alignment_col: str='r1_alignment', region2_alignment_col: str='r2_alignment', 
                   reads_aligned_col: str='reads_aligned', reads_processed_col: str='reads_processed',
                   y: Literal['count','fraction']='count', plot_suf: str='.all', show: bool=False, return_dc: bool=False,
                   resume: bool=True, paired_suf: str='.parquet', sh: bool=False,
                   **plot_kwargs) -> dict[pd.DataFrame]:
    '''
    paired_regions(): quantify, plot, & return (un)paired regions that aligned to the annotated library

    Parameters:
    meta_dir (str): directory with meta files
    region1_dir (str): directory with region 1 files
    region2_dir (str): directory with region 2 files
    out_dir (str): directory for output files
    id_col (str): id column name in the region & meta files
    desired_col (str): desired column name in the meta files
    region1_alignment_col (str): region 1 alignment column name in the region & meta files
    region2_alignment_col (str): region 2 alignment column name in the region & meta files
    reads_aligned_col (str, optional): reads_aligned column name in the region files (Default: 'reads_aligned')
    reads_processed_col (str, optional): reads_processed column name in the region files (Default: 'reads_processed')
    y (str, optional): y axis for plots (Default: 'count'; Options: 'count' & 'fraction')
    plot_suf (str, optional): plot type suffix with '.' (Default: '.all' => .png, .pdf, & .svg)
    show (bool, optional): show plots (Default: False)
    return_dc (bool, optional): return (un)paired regions dataframe (Default: False)
    resume (bool, optional): skip a sample whose paired table is already written (Default: True)
    paired_suf (str, optional): '.parquet' (Default), '.csv' or '.csv.gz' for the paired tables
    sh (bool, optional): combine output log files into a single file in working directory (Default: False)
    **plot_kwargs (optional): plot key word arguments

    Dependencies: os, pandas, io, plot, & plot_paired()

    Note: plot_suf=None writes no plots.
    '''
    # Initialize timer; memory reporting
    memory_timer(reset=True)
    memories = []

    # Get meta, region 1 and 2 file names. The region tables are named by fastq name here, not by
    # file name, because count_region() may have written them as .parquet, .csv or .csv.gz; the
    # pairing works off the names either way, since it only ever compares their common prefix.
    #
    # All 3 are sorted the same way. alignment_files() sorts naturally, so the meta names have to
    # as well: plain sorted() puts MUZ228_1201 before MUZ228_201 & natural_key puts it after, which
    # pairs each meta file with the wrong sample's region tables.
    meta_file_names = sorted(io.sorted_file_names(dir=meta_dir), key=t.natural_key)
    region1_file_names = [alignment_name(pt) for pt in alignment_files(dir=region1_dir)]
    region2_file_names = [alignment_name(pt) for pt in alignment_files(dir=region2_dir)]

    # Check that files are correctly paired...
    if (len(region1_file_names)!=len(region2_file_names)) & (len(meta_file_names)!=len(region2_file_names)): # Equal # of files
        raise Exception(f'Unequal # of files in meta & region directories:\nmeta_dir: {meta_dir}\nregion1_dir: {region1_dir}\nregion2_dir: {region2_dir}')
    
    # ...and obtain mismatch indices (if applicable)
    file_name_mismatch_ls = [] # Allowed mismatch R"1" & R"2"

    # Compare region file names
    for region1_file_name,region2_file_name in zip(region1_file_names,region2_file_names):
        if len(region1_file_name)!=len(region2_file_name):
            raise ValueError(f"Mispaired files in region directories:\nregion1_dir: {region1_file_name}\nregion2_dir: {region2_file_name}\nFile names are different lengths")
        
        file_name_mismatch = [i for i,(a,b) in enumerate(zip(region1_file_name, region2_file_name)) if a!=b]
        if len(file_name_mismatch)>1:
            raise Exception(f'Mispaired files in region directories:\nregion1_dir: {region1_file_name}\nregion2_dir: {region2_file_name}\nFile names contain more than 1 mismatch')
        elif len(file_name_mismatch)==1:
            file_name_mismatch_ls.extend(file_name_mismatch)
        else:
            file_name_mismatch_ls.append(len(region1_file_name))
    
    # Compare with meta file names
    for i,(meta_file_name,region1_file_name,region2_file_name) in enumerate(zip(meta_file_names,region1_file_names,region2_file_names)):
        if meta_file_name[0:file_name_mismatch_ls[i]]!=region1_file_name[0:file_name_mismatch_ls[i]]:
            raise ValueError(f"Mispaired files in meta & region 1 directories:\nmeta_dir: {meta_file_name}\nregion1_dir: {region1_file_name}\nFile names are different lengths")
        elif meta_file_name[0:file_name_mismatch_ls[i]]!=region2_file_name[0:file_name_mismatch_ls[i]]:
            raise ValueError(f"Mispaired files in meta & region 2 directories:\nrmeta_dir: {meta_file_name}\nregion2_dir: {region2_file_name}\nFile names are different lengths")
    
    # Parse paired regions
    paired_suf = align_suffix(paired_suf) # falls back to .csv.gz where pyarrow is not installed
    paired_regions_dc = dict()
    for i,(meta_file_name,region1_file_name,region2_file_name) in enumerate(zip(meta_file_names,region1_file_names,region2_file_names)):
        
        # A sample an earlier run finished is not done again
        paired_name = alignment_name(meta_file_name)
        done_pt = _align_pt(out_dir=out_dir, fastq_name=paired_name) if os.path.isdir(out_dir) else None
        if resume and done_pt is not None:
            print(f'{paired_name} was already paired; skipping it')
            if return_dc: paired_regions_dc[meta_file_name] = io.get(pt=done_pt, literal_eval=True)
            continue

        # Get regions dataframe
        region1_file_df = io.get(_align_pt(out_dir=region1_dir, fastq_name=region1_file_name),literal_eval=True)[[region1_alignment_col,reads_processed_col,reads_aligned_col]]
        region2_file_df = io.get(_align_pt(out_dir=region2_dir, fastq_name=region2_file_name),literal_eval=True)[[region2_alignment_col,reads_processed_col,reads_aligned_col]]
        meta_file_df = io.get(os.path.join(meta_dir,meta_file_name),literal_eval=True)

        # Create empty paired regions dataframe
        reads_processed = int(region1_file_df.iloc[0][reads_processed_col])
        paired_regions_file_df = pd.DataFrame({'read': np.arange(1, reads_processed + 1),
                                                region1_alignment_col: [None] * reads_processed,
                                                region2_alignment_col: [None] * reads_processed})

        # Fill in paired regions dataframe. reads_aligned holds the read's own index, counted from
        # 0, & row 0 of this table is that read -- it used to be written at .at[read-1], which put
        # read 0 in a row pandas created at index -1 & wrote every other read 1 row early.
        paired_regions_file_df = _fill_paired_alignments(
            paired_regions_file_df=paired_regions_file_df, region_file_df=region1_file_df,
            alignment_col=region1_alignment_col, reads_aligned_col=reads_aligned_col,
            reads_processed=reads_processed, region_name='region 1', file_name=meta_file_name)
        del region1_file_df # Save memory

        paired_regions_file_df = _fill_paired_alignments(
            paired_regions_file_df=paired_regions_file_df, region_file_df=region2_file_df,
            alignment_col=region2_alignment_col, reads_aligned_col=reads_aligned_col,
            reads_processed=reads_processed, region_name='region 2', file_name=meta_file_name)
        del region2_file_df # Save memory

        # Check for paired regions, off the columns the caller named rather than 2 fixed names
        r1_there = paired_regions_file_df[region1_alignment_col].notna().to_numpy()
        r2_there = paired_regions_file_df[region2_alignment_col].notna().to_numpy()
        paired_regions_file_df['alignment_status'] = np.select(
            [r1_there & r2_there, r1_there, r2_there],
            ['region 1 & 2', 'region 1', 'region 2'], default='neither')
        
        # Combine paired regions dataframe with meta dataframe
        paired_regions_file_df = pd.merge(left=meta_file_df,right=paired_regions_file_df,how='right',on=[region1_alignment_col,region2_alignment_col])
        del meta_file_df # Save memory

        # Fill NA values
        paired_regions_file_df[desired_col] = paired_regions_file_df[desired_col].fillna(False)
        paired_regions_file_df[id_col] = paired_regions_file_df[id_col].fillna("chimera")

        # Memory reporting, save, & plot
        memories.append(memory_timer(task=meta_file_name[0:file_name_mismatch_ls[i]]))
        io.save(obj=_alignment_text(paired_regions_file_df),
                file=os.path.join(out_dir, f'{paired_name}{paired_suf}'))
        if plot_suf is not None: # None means no plots, as it does everywhere else
            plot_paired(df=paired_regions_file_df, title=meta_file_name[0:file_name_mismatch_ls[i]], out_dir=out_dir,
                        id_col=id_col, desired_col=desired_col, y=y, plot_suf=plot_suf, show=show, **plot_kwargs)
        if return_dc: paired_regions_dc[meta_file_name] = paired_regions_file_df
    
    # Save & return
    memories.append(memory_timer(task='paired_regions()'))
    io.save(obj=pd.DataFrame(memories, columns=['Task','Memory, MB','Time, s']),
            file=os.path.join(out_dir,'.paired_regions', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_memories.csv'))
    if sh == True: io.combine(in_dir=os.path.join(out_dir,'.paired_regions'), out_dir='./paired_regions', out_file=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}.log', suffixes=['.csv'])
    if return_dc: return paired_regions_dc  

### Signature
def _signature_event_query_positions(signature, alignment, read_quals, include_insertions=True, include_deletions=True):
    """
    _signature_event_query_positions(): Return the read (query) positions each Signature event changed.

    Returns 2 lists, parallel to `signature.snvs` & `signature.indels`: each entry holds the
    query indexes that event touched, so an event can be scored on its own quality rather
    than on a summary over the whole Signature.

    SNVs use the read base aligned to the reference position.
    Insertions use the inserted read bases.
    Deletions use the read bases immediately 3' of the deleted ref bases (there is no read
    base aligned to a deleted reference base).
    """
    ref_blocks = alignment.aligned[0]
    query_blocks = alignment.aligned[1]

    snv_positions = []
    for snv in signature.snvs:
        hits = []
        for (rs, re), (qs, qe) in zip(ref_blocks, query_blocks):
            if rs <= snv.pos < re:
                hits.append(qs + (snv.pos - rs))
                break
        snv_positions.append(hits)

    indel_positions = []
    for indel in signature.indels:
        hits = []
        # Insertions: inserted query bases between aligned blocks
        if include_insertions and indel.ins and indel.dellen == 0:
            for i in range(1, len(ref_blocks)):
                prev_re = ref_blocks[i - 1][1]
                curr_rs = ref_blocks[i][0]
                prev_qe = query_blocks[i - 1][1]
                curr_qs = query_blocks[i][0]

                if curr_rs == prev_re and curr_rs == indel.pos:
                    hits.extend(range(prev_qe, curr_qs))
                    break

        # Deletions: score read bases immediately 3' of deleted ref bases
        elif include_deletions and indel.dellen > 0:
            del_start = indel.pos
            del_end = indel.pos + indel.dellen

            for i in range(1, len(ref_blocks)):
                prev_re = ref_blocks[i - 1][1]
                curr_rs = ref_blocks[i][0]
                curr_qs = query_blocks[i][0]

                # Reference advanced, query did not: deletion in read
                if prev_re == del_start and curr_rs == del_end:
                    hits.extend(range(curr_qs, min(curr_qs + indel.dellen, len(read_quals))))
                    break

        indel_positions.append(list(hits))

    return snv_positions, indel_positions

def _signature_event_quals(signature, alignment, read_quals, include_insertions=True, include_deletions=True):
    """
    _signature_event_quals(): Return the Phred+33 quality of each Signature event.

    1 value per SNV & per indel, in the order they appear in `signature`. An event spanning
    several read bases (an insertion, a deletion) takes the WORST of them, so a threshold
    never keeps an event on the strength of its better half. An event whose bases fall off
    the end of the read, or that could not be placed on the alignment, is given nan & is
    treated as unfilterable (kept at every threshold), since there is no evidence to drop it on.

    Parameters:
    signature (Signature): read Signature
    alignment: PairwiseAligner Alignment the Signature came from
    read_quals (list): Phred+33 qualities of the read
    include_insertions (bool, optional): score inserted bases (Default: True)
    include_deletions (bool, optional): score the bases 3' of a deletion (Default: True)
    """
    snv_positions, indel_positions = _signature_event_query_positions(
        signature=signature, alignment=alignment, read_quals=read_quals,
        include_insertions=include_insertions, include_deletions=include_deletions)

    def worst(positions):
        vals = [read_quals[i] for i in positions if i < len(read_quals)]
        return float(min(vals)) if vals else float('nan')

    return [worst(p) for p in snv_positions], [worst(p) for p in indel_positions]

def _filter_signature_by_phred(signature, snv_quals, indel_quals, min_phred: float):
    """
    _filter_signature_by_phred(): Drop the Signature events whose read bases are below `min_phred`.

    A dropped event is read as reference at that position, which is the same call `qmask` makes
    upstream in get_fastqs(): a base the instrument says it is unsure of should not be the reason
    a read is held apart from WT or from its edit. Events with a nan quality are kept, since
    nothing is known about them.

    Parameters:
    signature (Signature): read Signature
    snv_quals (list): per-SNV quality, from _signature_event_quals()
    indel_quals (list): per-indel quality, from _signature_event_quals()
    min_phred (float): keep events at or above this Phred+33 score; 0 keeps everything
    """
    if not min_phred:
        return signature

    def keep(q):
        return q != q or q >= min_phred      # q != q is True only for nan

    return Signature(
        snvs=tuple(snv for snv, q in zip(signature.snvs, snv_quals) if keep(q)),
        indels=tuple(indel for indel, q in zip(signature.indels, indel_quals) if keep(q)),
    )

def _signature_phred_summary(signature, alignment, read_quals, include_insertions=True, include_deletions=True):
    """
    _signature_phred_summary() Return min/median/max Phred+33 qualities for bases changed in `signature`.

    SNVs use the read base aligned to the reference position.
    Insertions use inserted read bases.
    Deletions read bases immediately 3' of deleted ref bases (i.e. where the read advanced but the reference did not) since there is no read base aligned to the deleted reference base.
    """
    snv_positions, indel_positions = _signature_event_query_positions(
        signature=signature, alignment=alignment, read_quals=read_quals,
        include_insertions=include_insertions, include_deletions=include_deletions)

    query_positions = [i for positions in (snv_positions + indel_positions) for i in positions]

    if len(query_positions) == 0:
        return np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan

    vals = [read_quals[i] for i in query_positions if i < len(read_quals)]

    if len(vals) == 0:
        return np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan

    return min(vals), float(np.median(vals)), float(np.mean(vals)), max(vals), min(read_quals), float(np.median(read_quals)), float(np.mean(read_quals)), max(read_quals)

def _signature_lookup(fastq_df_ref: pd.DataFrame, id_col: str, edit_col: str, signature_col: str) -> dict:
    """
    _signature_lookup(): Map each reference library Signature to its (edit, id), first row wins.

    The exact-match search is otherwise a scan of the whole reference library per read, which is
    paid again for every Phred threshold. The 'WT' & 'Not WT' rows are skipped: they are appended
    copies of row 0 & carry its Signature, so they can never win the scan they are left out of.

    Parameters:
    fastq_df_ref (dataframe): reference library for this fastq file
    id_col (str): id column name
    edit_col (str): edit column name
    signature_col (str): Signature column name
    """
    lookup = {}
    for edit, id, id_signature in t.zip_cols(df=fastq_df_ref, cols=[edit_col, id_col, signature_col]):
        if id in ('WT', 'Not WT') or not isinstance(id_signature, Signature):
            continue
        lookup.setdefault(id_signature, (edit, id))
    return lookup

def _classify_signature(signature, lookup: dict, fastq_df_ref: pd.DataFrame, id_col: str, edit_col: str,
                        signature_col: str, cut_sites: list, ref_seq: str, cut_window: int, n_extra_nt: int) -> tuple:
    """
    _classify_signature(): Assign a read Signature to (id, edit, exact_match).

    The same ladder count_signatures() has always walked -- exact match, then near match when
    n_extra_nt is set, then a cut site outcome, then 'Not WT' -- pulled out so it can be walked
    again per Phred threshold on a filtered Signature.

    Parameters:
    signature (Signature): read Signature, already filtered to the threshold being scored
    lookup (dict): Signature -> (edit, id), from _signature_lookup()
    fastq_df_ref (dataframe): reference library for this fastq file
    id_col, edit_col, signature_col (str): column names
    cut_sites (list): (id, edit, signature, cut_site, prefix) tuples
    ref_seq (str): reference sequence
    cut_window (int): nt either side of a cut site that counts as a cut site outcome
    n_extra_nt (int): extra nucleotide differences allowed for a near match
    """
    # WT: an empty Signature, whether it started empty or lost its last event to the threshold
    if not signature.snvs and not signature.indels:
        return 'WT', 'WT', 'WT'

    # Edit: exact Signature match in the reference library
    hit = lookup.get(signature)
    if hit is not None:
        edit, id = hit
        return id, edit, id

    # Cut site outcome: indels/substitutions at a pegRNA cut site (other than the intended edit)
    cut_site_outcome = _cut_site_outcome(signature=signature, cut_sites=cut_sites, ref_seq=ref_seq,
                                         cut_window=cut_window) if len(cut_sites) > 0 else None
    cut_site_id, cut_site_edit = cut_site_outcome if cut_site_outcome is not None else ("Not WT", "Not WT")

    # Edit: near match (n extra nt) in the reference library
    if n_extra_nt > 0:
        signature_units = expand_signature_units(signature)
        for edit, id, id_signature_units in t.zip_cols(
                df=fastq_df_ref[(fastq_df_ref[id_col] != 'WT') & (fastq_df_ref[id_col] != 'Not WT')],
                cols=[edit_col, id_col, f"{signature_col}_units"]):
            if is_reference_match_with_n_extra_nt_or_less(query=signature_units,
                                                          reference=id_signature_units,
                                                          n_extra_nt=n_extra_nt):
                return id, edit, cut_site_id

    return cut_site_id, cut_site_edit, cut_site_id

def _check_signature_frame(fastq_df_ref: pd.DataFrame, id_col: str, signature_ref_col: str, ref_seq: str):
    '''
    _check_signature_frame(): Raise if the reference library Signatures were not computed against ref_seq (i.e., a different reference frame)

    Parameters:
    fastq_df_ref (dataframe): fastq reference library dataframe (pegRNA rows only)
    id_col (str): id column name in the annotated reference library
    signature_ref_col (str): Signature reference sequence column name written by edms.bio.pe.pegRNA_signature()
    ref_seq (str): reference sequence for the read alignments
    '''
    for id, signature_ref in t.zip_cols(df=fastq_df_ref, cols=[id_col, signature_ref_col]):
        if not isinstance(signature_ref, str) or signature_ref.upper() == ref_seq.upper():
            continue
        
        # Describe the frame shift if one sequence contains the other (e.g., different flank lengths)
        if signature_ref.upper() in ref_seq.upper():
            hint = f"{signature_ref_col} = ref_seq[{ref_seq.upper().find(signature_ref.upper())}:{ref_seq.upper().find(signature_ref.upper())+len(signature_ref)}]"
        elif ref_seq.upper() in signature_ref.upper():
            hint = f"ref_seq = {signature_ref_col}[{signature_ref.upper().find(ref_seq.upper())}:{signature_ref.upper().find(ref_seq.upper())+len(ref_seq)}]"
        else:
            hint = "the sequences do not contain one another"
        raise ValueError(f"{id} Signature was computed against a different reference sequence than ref_seq ({hint}).\n"
                         f"{signature_ref_col} ({len(signature_ref)} nt): {signature_ref}\nref_seq ({len(ref_seq)} nt): {ref_seq}\n"
                         f"Use the same sequence (e.g., matching flank5_length/flank3_length in edms.bio.pe.pegRNA_signature()) so Signature positions share a reference frame.")

def _nick_index_value(nick) -> int | None:
    '''
    _nick_index_value(): Convert a stored nick index into an int (or None if missing)

    Parameters:
    nick (int | float | str): nick index from the annotated reference library
    '''
    try:
        nick = float(nick)
    except (TypeError, ValueError):
        return None
    return None if np.isnan(nick) else int(nick)

def _signature_event_boundaries(event: SNV | Indel, ref_seq: str) -> tuple[int, int]:
    '''
    _signature_event_boundaries(): Return the (lo, hi) range of inter-nucleotide boundaries that a Signature event touches,
                                   where boundary i is between ref_seq[i-1] & ref_seq[i]. Indels are left-aligned, so the range
                                   is extended 3' across equivalent positions in repeat contexts.

    Parameters:
    event (SNV | Indel): Signature event
    ref_seq (str): reference sequence
    '''
    if isinstance(event, SNV): # Substitution: boundaries on either side of the base
        return event.pos, event.pos+1

    if event.dellen > 0: # Deletion: boundaries on either side of the deleted bases
        shift = 0
        while event.pos+event.dellen+shift < len(ref_seq) and ref_seq[event.pos+shift] == ref_seq[event.pos+event.dellen+shift]:
            shift += 1
        return event.pos, event.pos+event.dellen+shift

    # Insertion: boundary where the inserted bases are placed
    shift = 0
    while event.pos+shift < len(ref_seq) and ref_seq[event.pos+shift] == event.ins[shift%len(event.ins)]:
        shift += 1
    return event.pos, event.pos+shift

def _cut_site_outcome(signature: Signature, cut_sites: list[tuple], ref_seq: str, cut_window: int=0) -> tuple[str, str] | None:
    '''
    _cut_site_outcome(): Return the (id, edit) cut site outcome labels for a Signature with indels/substitutions that overlap or
                         are directly adjacent to a pegRNA cut site ('{edit} indels' or '{edit} non-indels') or ngRNA nick site 
                         ('{edit} ngRNA indels' or '{edit} ngRNA non-indels'), excluding the intended edit's own indels/substitutions.
                         Indels take priority over substitutions; then cut sites take priority in cut_sites order (pegRNA first). 
                         Returns None if no cut site outcome is found.

    Parameters:
    signature (Signature): read Signature
    cut_sites (list[tuple]): (id, edit, intended Signature, cut site index, label prefix: '' (pegRNA) or 'ngRNA ') for each cut site
    ref_seq (str): reference sequence
    cut_window (int, optional): # of additional nucleotides from the cut site to search (Default: 0 => overlap or directly adjacent)
    '''
    ref_seq = ref_seq.upper()
    non_indels = None
    for id, edit, id_signature, cut_site, prefix in cut_sites: # Iterate through cut sites
        intended = set()
        if isinstance(id_signature, Signature):
            intended = set(id_signature.snvs) | set(id_signature.indels)

        for event in list(signature.indels)+list(signature.snvs): # Indels first; non-intended events that touch the cut site
            if event in intended:
                continue
            lo, hi = _signature_event_boundaries(event=event, ref_seq=ref_seq)
            if max(0, lo-cut_site, cut_site-hi) <= cut_window:
                if isinstance(event, Indel):
                    return f'{id} {prefix}indels', f'{edit} {prefix}indels'
                if non_indels is None:
                    non_indels = (f'{id} {prefix}non-indels', f'{edit} {prefix}non-indels')
                break # Only indels can outrank a substitution for this cut site

    return non_indels

def _cut_site_rows(fastq_df_ref: pd.DataFrame, id_col: str, edit_col: str, previous_cols: list, ngRNA: bool=False) -> tuple[pd.DataFrame, dict]:
    '''
    _cut_site_rows(): Return '{edit} indels' & '{edit} non-indels' (& '{edit} ngRNA indels' & '{edit} ngRNA non-indels') rows for 
                      each pegRNA in the fastq reference library, with the fastq metadata columns (not in previous_cols) like the 
                      WT & Not WT rows, and a dictionary of cut site outcome ids to outcomes (e.g., 'p1 ngRNA indels' -> 'ngRNA indels')

    Parameters:
    fastq_df_ref (dataframe): fastq reference library dataframe (pegRNA rows only)
    id_col (str): id column name in the annotated reference library
    edit_col (str): edit column name in the annotated reference library
    previous_cols (list): reference library columns that are not copied
    ngRNA (bool, optional): include ngRNA nick site outcome rows (Default: False)
    '''
    outcomes = ['indels', 'non-indels', 'ngRNA indels', 'ngRNA non-indels'] if ngRNA else ['indels', 'non-indels']
    ids, edits, cut_site_outcomes = [], [], {}
    for id, edit in t.zip_cols(df=fastq_df_ref, cols=[id_col, edit_col]):
        for outcome in outcomes:
            ids.append(f'{id} {outcome}')
            edits.append(f'{edit} {outcome}')
            cut_site_outcomes[f'{id} {outcome}'] = outcome

    cut_site_df = pd.concat([fastq_df_ref.iloc[0:1][[col for col in fastq_df_ref.columns if col not in previous_cols]]]*len(ids), ignore_index=True)
    cut_site_df[id_col] = ids
    cut_site_df[edit_col] = edits
    return cut_site_df, cut_site_outcomes

def _count_fractions(fastq_df_ref_by: pd.DataFrame, fastq_name: str) -> pd.DataFrame:
    '''
    _count_fractions(): Compute 'fraction' & 'percent' columns from the 'count' column

    Parameters:
    fastq_df_ref_by (dataframe): counts merged with fastq reference library dataframe
    fastq_name (str): fastq file name (used for the no assigned reads warning)

    Dependencies: pandas

    Note: fractions & percents are 0 when no reads were assigned (e.g., empty fastq file or no reads spanning the region)
    '''
    total_count = sum(fastq_df_ref_by['count'])
    if total_count == 0:
        print(f"Warning: {fastq_name} has 0 assigned reads; fractions & percents were set to 0.")
        fastq_df_ref_by['fraction'] = [0.0]*len(fastq_df_ref_by)
    else:
        fastq_df_ref_by['fraction'] = [cts/total_count for cts in fastq_df_ref_by['count']]
    fastq_df_ref_by['percent'] = [frac*100 for frac in fastq_df_ref_by['fraction']]
    return fastq_df_ref_by

def _aggregate_edit_outcomes(fastq_df_ref_by: pd.DataFrame, id_col: str, edit_col: str, cut_site_outcomes: dict, edit_row: dict) -> pd.DataFrame:
    '''
    _aggregate_edit_outcomes(): Return WT, Not WT, Edit, (Edit indels, Edit non-indels, Edit ngRNA indels, & Edit ngRNA non-indels) aggregate rows

    Parameters:
    fastq_df_ref_by (dataframe): counts merged with fastq reference library dataframe
    id_col (str): id column name in the annotated reference library
    edit_col (str): edit column name in the annotated reference library
    cut_site_outcomes (dict): cut site outcome ids to outcomes (aggregated separately from the edits)
    edit_row (dict): additional columns for the aggregate rows (e.g., fastq_file)
    '''
    totals = {'Edit': [0,0]}
    for outcome in dict.fromkeys(cut_site_outcomes.values()): # Unique outcomes in order
        totals[f'Edit {outcome}'] = [0,0]
    for id,edit,count,fraction in t.zip_cols(df=fastq_df_ref_by,cols=[id_col,edit_col,'count','fraction']):
        if edit=='WT' or edit=='Not WT':
            continue
        if id in cut_site_outcomes:
            agg = f'Edit {cut_site_outcomes[id]}'
        else:
            agg = 'Edit'
        totals[agg][0] += count
        totals[agg][1] += fraction

    fastq_df_ref_by_agg = fastq_df_ref_by[fastq_df_ref_by[id_col].isin(['WT','Not WT'])].reset_index(drop=True)
    totals_df = pd.DataFrame({id_col: list(totals.keys()),
                              edit_col: list(totals.keys()),
                              'count': [cts for cts,_ in totals.values()],
                              'fraction': [fracs for _,fracs in totals.values()],
                              'percent': [fracs*100 for _,fracs in totals.values()],
                              **{col: val*len(totals) for col,val in edit_row.items()}})

    # Carry the columns that hold 1 value for the whole fastq file (reads_total, reads_processed,
    # align_dims, fastq_file, signature_folder, & every meta column) onto the aggregate rows, which
    # the WT & Not WT rows already have but edit_row only names a couple of. A column of the
    # reference library (or a per genotype Phred statistic) holds more than 1 value & is left out,
    # so an aggregate row stays empty where no single value describes it.
    for col in fastq_df_ref_by.columns:
        if col in totals_df.columns:
            continue
        if fastq_df_ref_by[col].astype(str).nunique(dropna=False)==1:
            totals_df[col] = [fastq_df_ref_by[col].iloc[0]]*len(totals_df)

    return pd.concat([fastq_df_ref_by_agg, totals_df], ignore_index=True)

# Signature file format
# The per-read Signature table is ~99% of what a run writes & nothing reads it by eye: on a 165
# sample run it was 633 MB of .csv, 45 MB of .parquet. Parquet also writes ~8x & reads ~10x faster,
# which matters because checkpointing rewrites the whole growing file every align_ckpt reads.
SIGNATURE_SUFS = ('.parquet', '.csv', '.csv.gz')

def signature_suffix(signature_suf: str='.parquet', show: bool=True) -> str:
    '''
    signature_suffix(): the suffix count_signatures() writes its per-read Signature files with

    Parameters:
    signature_suf (str, optional): '.parquet' (Default), '.csv' (human-readable) or '.csv.gz'
    show (bool, optional): print the fallback when one is needed (Default: True)

    Note: '.parquet' falls back to '.csv.gz' where pyarrow is not installed, which keeps most of
          the storage saving; nothing else changes.
    '''
    if signature_suf not in SIGNATURE_SUFS:
        raise ValueError(f"signature_suf={signature_suf!r} needs to be one of {list(SIGNATURE_SUFS)}")
    if signature_suf=='.parquet':
        try:
            import pyarrow # noqa: F401
        except ImportError:
            if show:
                print("Warning: pyarrow is not installed, so the Signature files are written as "
                      "'.csv.gz' instead of '.parquet'. `pip install pyarrow` for the faster format.")
            return '.csv.gz'
    return signature_suf

def _signature_text(df: pd.DataFrame) -> pd.DataFrame:
    """
    _signature_text: a per-read table with its Python objects written as the text a .csv holds.

    The table carries Signature objects, per-event Phred lists &, with save_alignments, alignment
    objects. to_csv() stringifies all of them on the way out; a binary writer cannot, and has no
    reason to guess. Converting here keeps every format writing the identical table, so a run
    written as .parquet reads back like the same run written as .csv & signature_convert() is a
    true round trip. The caller's dataframe is left as it is.

    Parameters:
    df (dataframe): per-read table to write
    """
    out = df.copy()
    for col in out.columns:
        if out[col].dtype!=object:
            continue
        out[col] = [value if value is None or isinstance(value,(str,int,float,bool)) else str(value)
                    for value in out[col]]
    return out

def signature_files(dir: str) -> list:
    '''
    signature_files(): the Signature files of a directory, whatever format they were written in

    Parameters:
    dir (str): directory holding per-read Signature files

    Note: a run written before the binary format, or one written with -hr, holds .csv files; a
          directory that was converted in place holds 1 format. Formats may be mixed across fastq
          names, so a half-converted directory is still read whole.

    Note: 1 fastq name may only contribute 1 file. Two formats of the same name hold the same
          reads, so returning both would count that sample twice -- the newest is kept & the rest
          are named in a warning, because a stale one is a sign the directory needs tidying.
    '''
    by_name = {}
    for fn in os.listdir(dir):
        if any(fn.endswith(suf) for suf in SIGNATURE_SUFS):
            by_name.setdefault(signature_name(fn), []).append(os.path.join(dir,fn))

    kept = []
    for name,pts in by_name.items():
        if len(pts)>1: # newest wins: it is what the last run or conversion wrote
            pts = sorted(pts, key=os.path.getmtime, reverse=True)
            print(f"Warning: {name} is in {len(pts)} formats; reading {os.path.basename(pts[0])} & "
                  f"ignoring {', '.join(os.path.basename(pt) for pt in pts[1:])}. Counting both would "
                  f"double that sample; delete the stale file(s) or convert the directory with replace=True.")
        kept.append(pts[0])
    return _natural_sorted_paths(kept, key_root=dir)

def signature_name(pt: str) -> str:
    '''
    signature_name(): the fastq name a Signature file was written for

    Parameters:
    pt (str): Signature file path
    '''
    fn = os.path.basename(pt)
    for suf in sorted(SIGNATURE_SUFS, key=len, reverse=True): # '.csv.gz' before '.csv'
        if fn.endswith(suf):
            return fn[:-len(suf)]
    return fn

def _save_signature(obj: pd.DataFrame, out_dir: str, fastq_name: str, signature_suf: str) -> str:
    """
    _save_signature: write 1 per-read Signature file & leave no same-name file in another format.

    count_signatures() writing .parquet into a directory where an earlier run left a .csv of the
    same name would leave both, and count_signatures_dir() reads a directory by fastq name, so
    that sample would be counted twice with nothing downstream to show it. The stale file is
    removed after the new one is written, so a failed write still leaves the previous result.

    Parameters:
    obj (dataframe): per-read table to write
    out_dir (str): count_signatures() output directory
    fastq_name (str): fastq name the table belongs to
    signature_suf (str): format to write
    """
    pt = os.path.join(out_dir,'Signature', f'{fastq_name}{signature_suf}')

    # Write into the part directory & move the finished file into place, so a complete Signature
    # file is never half-written: resume() reads one as proof the fastq is done & would otherwise
    # take a truncated file for a finished one. os.replace() is atomic on the same filesystem.
    tmp = os.path.join(_signature_part_dir(out_dir), f'{fastq_name}.writing{signature_suf}')
    io.save(obj=_signature_text(obj), file=tmp)
    os.makedirs(os.path.dirname(pt), exist_ok=True)
    os.replace(tmp, pt)

    for suf in SIGNATURE_SUFS:
        if suf==signature_suf:
            continue
        stale = os.path.join(out_dir,'Signature', f'{fastq_name}{suf}')
        if os.path.exists(stale):
            os.remove(stale)
            print(f'Removed {os.path.basename(stale)}: {fastq_name} is written as {signature_suf} now')
    signature_part_clear(out_dir=out_dir, fastq_name=fastq_name) # the checkpoints are spent
    return pt

SIGNATURE_PART_DIR = '.part'
STATS_COLS = ['file','reads_total','reads_processed','reads_w_region','reads_wo_motif5','reads_wo_motif3','reads_w_motif_overlap']
STATS_PROGRESS = '.stats_progress.csv' # rewritten as each fastq file finishes, so a killed run leaves one

def _signature_part_dir(out_dir: str) -> str:
    """
    _signature_part_dir(): the directory holding the checkpoints of fastq files still being aligned.

    It sits inside 'Signature' so a checkpoint travels with the run it belongs to, & is named so
    that signature_files() & count_signatures_dir() do not see it: a half-aligned fastq counted as
    if it were whole would undercount that sample with nothing to show for it.
    """
    pt = os.path.join(out_dir,'Signature',SIGNATURE_PART_DIR)
    os.makedirs(pt, exist_ok=True)
    return pt

PART_RE = re.compile(r'^(?P<name>.+)\.(?P<chunk>\d{6})(?P<suf>' +
                     '|'.join(re.escape(suf) for suf in SIGNATURE_SUFS) + r')$')

def _signature_part_pt(out_dir: str, fastq_name: str, chunk_i: int, signature_suf: str) -> str:
    """
    _signature_part_pt(): the path a block of aligned reads is written to

    Parameters:
    out_dir (str): count_signatures() output directory
    fastq_name (str): fastq name (no suffix)
    chunk_i (int): which block, counting from 0
    signature_suf (str): format to write
    """
    return os.path.join(_signature_part_dir(out_dir), f'{fastq_name}.{chunk_i:06d}{signature_suf}')

def signature_parts(out_dir: str, fastq_name: str) -> list:
    """
    signature_parts(): the blocks of a fastq file that are already aligned, in read order

    A run writes 1 of these per block of reads & joins them into the finished Signature file at the
    end, so what is here is exactly what a killed run got through. Only an unbroken run of blocks
    from 0 is returned: a gap would mean reads missing from the middle of the file, & counting the
    blocks is how the next run works out which read to start on.

    Parameters:
    out_dir (str): count_signatures() output directory
    fastq_name (str): fastq name (no suffix)
    """
    dir = os.path.join(out_dir,'Signature',SIGNATURE_PART_DIR)
    if not os.path.isdir(dir):
        return []
    by_chunk = {}
    for fn in os.listdir(dir):
        m = PART_RE.match(fn)
        if m is not None and m.group('name')==fastq_name:
            by_chunk[int(m.group('chunk'))] = os.path.join(dir,fn)
    parts = []
    for chunk_i in range(len(by_chunk)):
        if chunk_i not in by_chunk: # a gap: the blocks after it are not this file's first reads
            print(f'Warning: {fastq_name} block {chunk_i} is missing from {dir}; '
                  f'{len(by_chunk)-len(parts)} later block(s) cannot be used & are left where they are.')
            break
        parts.append(by_chunk[chunk_i])
    return parts

def signature_done(out_dir: str, fastq_name: str) -> str:
    """
    signature_done(): the finished Signature file of a fastq file, if there is one

    A file here is proof that the fastq was aligned all the way through, because _save_signature()
    only moves one into place once the whole table is written.

    Parameters:
    out_dir (str): count_signatures() output directory
    fastq_name (str): fastq name (no suffix)
    """
    for suf in SIGNATURE_SUFS:
        pt = os.path.join(out_dir,'Signature', f'{fastq_name}{suf}')
        if os.path.exists(pt):
            return pt
    return None

def signature_part_clear(out_dir: str, fastq_name: str):
    """
    signature_part_clear(): drop the checkpoints of a fastq file that no longer needs them

    Parameters:
    out_dir (str): count_signatures() output directory
    fastq_name (str): fastq name (no suffix)
    """
    dir = os.path.join(out_dir,'Signature',SIGNATURE_PART_DIR)
    if not os.path.isdir(dir):
        return
    for fn in os.listdir(dir):
        m = PART_RE.match(fn)
        if (m is not None and m.group('name')==fastq_name) or \
           any(fn==f'{fastq_name}{suf}' or fn==f'{fastq_name}.writing{suf}' for suf in SIGNATURE_SUFS):
            os.remove(os.path.join(dir,fn))

def _read_tally() -> dict:
    """
    _read_tally(): the counters _iter_fastq_regions() keeps for a pass over 1 fastq file

    They belong to the pass & not to any 1 read, which is why the iterator updates them in place
    rather than yielding them: a caller that streams the file cannot count the reads itself until
    the stream is spent, & by then it has let them go.
    """
    return {'reads':0, 'processed':0, 'regions':0, 'missing5':0, 'missing3':0, 'overlap53':0, 'empty':0}

def _attach_read_totals(fastq_df_ref: pd.DataFrame, tally: dict, align_dims: tuple):
    """
    _attach_read_totals(): write how many reads the pass saw onto every row of the table

    The reads are counted as they stream past, so these are only final once the pass is over. A
    checkpoint written part way through carries the counts as they stood, which is what makes its
    fractions a picture of the run so far rather than of the file.

    Parameters:
    fastq_df_ref (dataframe): reference library table for this fastq file, changed in place
    tally (dict): counters from _read_tally()
    align_dims (tuple): (start_i, end_i) the run is aligning
    """
    reads = tally['reads']
    fastq_df_ref['reads_total'] = [reads]*len(fastq_df_ref)
    fastq_df_ref['reads_processed'] = [tally['processed']]*len(fastq_df_ref)
    if align_dims==(0,0):
        fastq_df_ref['align_dims'] = [(0,reads)]*len(fastq_df_ref)
    else:
        fastq_df_ref['align_dims'] = [(align_dims[0],align_dims[1])]*len(fastq_df_ref)

def _iter_fastq_regions(fastq_dir: str, fastq_file: str, tally: dict, align_dims: tuple=(0,0),
                        fastq_motif5: pd.DataFrame=None, fastq_motif3: pd.DataFrame=None,
                        empty_as_missing: bool=False):
    """
    _iter_fastq_regions(): yield (region sequence, region qualities) for each read in the alignment range

    count_signatures() used to read a whole fastq file into 2 lists before aligning anything, which
    put every read of the file in memory at once -- ~1.9 KB a read for a 200 bp region, the quality
    list being almost all of it. Yielding a read at a time lets the caller align & write in blocks,
    so what it holds is a function of the block size & not of how deeply the sample was sequenced.

    A read with no region yields (None, None): it still takes a row in the per-read table & still
    counts towards the reads processed, so it cannot simply be dropped here.

    'tally' is updated in place, because the counts belong to the whole pass & not to any 1 read:
    'reads' counts every read in the file, in the alignment range or not, & 'processed' counts the
    reads yielded. The rest are the reasons a read had no region.

    Parameters:
    fastq_dir (str): directory holding the fastq file
    fastq_file (str): fastq file name ('.fastq' or '.fastq.gz')
    tally (dict): counters updated in place: reads, processed, regions, missing5, missing3, overlap53
    align_dims (tuple, optional): (start_i, end_i) reads to yield (Default: (0,0) => all of them)
    fastq_motif5 (dataframe, optional): this fastq file's 5' motif rows, indexed as the file is read
    fastq_motif3 (dataframe, optional): this fastq file's 3' motif rows, indexed as the file is read
    empty_as_missing (bool, optional): with no motifs, an empty read yields (None, None) & counts
                                       towards tally['empty'] rather than being a region of no
                                       length (Default: False)
    """
    pt = os.path.join(fastq_dir,fastq_file)
    handle = gzip.open(pt, "rt") if fastq_file.endswith(".gz") else open(pt, "r")
    try:
        for i,record in enumerate(SeqIO.parse(handle, "fastq")): # Parse reads & isolate region between motifs

            # Get # of reads in fastq file; skip reads that are not in the alignment range
            tally['reads'] = i+1
            if (align_dims[0]!=0)&(align_dims[0]>i):
                continue
            elif (align_dims[1]!=0)&(align_dims[1]<=i):
                continue

            tally['processed'] += 1

            # Extract regions (between motifs) from reads
            if fastq_motif5 is None and fastq_motif3 is None: # No motifs provided
                # Use entire read as region
                region = str(record.seq)
                if empty_as_missing and region=="": # A read with no sequence to align
                    tally['empty'] += 1
                    yield None, None
                else:
                    tally['regions'] += 1
                    yield region, record.letter_annotations["phred_quality"]

            elif fastq_motif5 is not None and fastq_motif3 is None: # df_motif5 is provided
                start_i = fastq_motif5.iloc[i]["end_i"] # Obtain motif5 boundary that define region

                if start_i!=-1: # motif5 is present
                    tally['regions'] += 1
                    yield str(record.seq[start_i:]), record.letter_annotations["phred_quality"][start_i:]

                else: # 5' motif is missing
                    tally['missing5'] += 1
                    yield None, None

            elif fastq_motif5 is None and fastq_motif3 is not None: # df_motif3 is provided
                end_i = fastq_motif3.iloc[i]["start_i"] # Obtain motif3 boundary that define region

                if end_i!=-1: # motif3 is present
                    tally['regions'] += 1
                    yield str(record.seq[:end_i]), record.letter_annotations["phred_quality"][:end_i]

                else: # 3' motif is missing
                    tally['missing3'] += 1
                    yield None, None

            else: # Both motifs are provided
                # Obtain motif boundaries that define region
                start_i = fastq_motif5.iloc[i]["end_i"]
                end_i = fastq_motif3.iloc[i]["start_i"]

                if (start_i!=-1) & (end_i!=-1): # Both motifs are present
                    if start_i<end_i: # Motifs do not overlap
                        tally['regions'] += 1
                        yield str(record.seq[start_i:end_i]), record.letter_annotations["phred_quality"][start_i:end_i]

                    else: # Motifs overlap
                        tally['overlap53'] += 1
                        yield None, None

                elif (start_i==-1) & (end_i==-1): # Both motifs are missing
                    tally['missing5'] += 1
                    tally['missing3'] += 1
                    yield None, None

                elif start_i==-1: # 5' motif is missing
                    tally['missing5'] += 1
                    yield None, None

                else: # 3' motif is missing
                    tally['missing3'] += 1
                    yield None, None
    finally:
        handle.close()

def _unified_part_schema(parts: list):
    """
    _unified_part_schema(): 1 schema every block can be written under

    Blocks are written independently, so their schemas can differ in ways that are all legitimate:
    a block whose reads all had a region has an int64 Phred column while one holding a read without
    a region has a double, a block where a whole column is empty has arrow's 'null' type, & a block
    repetitive enough for save_parquet() to dictionary-encode has a dictionary type where another
    has plain text. A dictionary is flattened to the text it encodes (the parquet writer encodes
    repeated text on its own anyway) & the rest are promoted against each other.

    Parameters:
    parts (list): block file paths
    """
    import pyarrow as pa
    import pyarrow.parquet as pq
    schemas = []
    for pt in parts: # read_schema() reads the footer, not the reads
        schema = pq.read_schema(pt)
        schemas.append(pa.schema([pa.field(f.name, f.type.value_type if pa.types.is_dictionary(f.type) else f.type)
                                  for f in schema]))
    try:
        return pa.unify_schemas(schemas, promote_options="permissive")
    except TypeError: # pyarrow older than the promote_options argument
        return pa.unify_schemas(schemas)

def _write_signature_streamed(out_dir: str, fastq_name: str, signature_suf: str) -> str:
    """
    _write_signature_streamed(): write the finished Signature file straight from the blocks

    Joining the blocks into 1 dataframe & writing that was the most expensive thing left in a run:
    the alignment holds only a block at a time, but the finished table was still built whole in
    memory to be written once. A block is read, written & let go of here instead, so the finished
    file costs a block rather than a sample.

    It is written in the part directory & moved into place, so a file in 'Signature' is still proof
    that the fastq file was aligned all the way through.

    Parameters:
    out_dir (str): count_signatures() output directory
    fastq_name (str): fastq name (no suffix)
    signature_suf (str): format to write
    """
    parts = signature_parts(out_dir=out_dir, fastq_name=fastq_name)
    pt = os.path.join(out_dir,'Signature', f'{fastq_name}{signature_suf}')
    os.makedirs(os.path.dirname(pt), exist_ok=True)
    tmp = os.path.join(_signature_part_dir(out_dir), f'{fastq_name}.writing{signature_suf}')

    if len(parts)==0: # no reads: an empty table still has to be written, & needs its columns
        io.save(obj=pd.DataFrame(), file=tmp)

    elif signature_suf=='.parquet':
        import pyarrow.parquet as pq
        schema = _unified_part_schema(parts)
        writer = pq.ParquetWriter(tmp, schema, compression='zstd')
        try:
            for part in parts:
                writer.write_table(pq.read_table(part).cast(schema))
        finally:
            writer.close()

    else: # .csv or .csv.gz: the header once, then every block's rows as they were written
        opener = (lambda f, mode: gzip.open(f, mode)) if signature_suf.endswith('.gz') else (lambda f, mode: open(f, mode))
        with opener(tmp,'wb') as out:
            for i,part in enumerate(parts):
                with opener(part,'rb') as handle:
                    header = handle.readline() # a block always has one
                    if i==0:
                        out.write(header)
                    shutil.copyfileobj(handle, out)

    os.replace(tmp, pt)
    for suf in SIGNATURE_SUFS:
        if suf==signature_suf:
            continue
        stale = os.path.join(out_dir,'Signature', f'{fastq_name}{suf}')
        if os.path.exists(stale):
            os.remove(stale)
            print(f'Removed {os.path.basename(stale)}: {fastq_name} is written as {signature_suf} now')
    signature_part_clear(out_dir=out_dir, fastq_name=fastq_name) # the blocks are spent
    return pt

def signature_counting_columns(id_col: str, extra_phred: list, signature_col: str='Signature',
                               n_extra_nt: int=0) -> list:
    """
    signature_counting_columns(): the per-read columns the counts are worked out from

    Counting needs the outcome of each read & the Phred columns it takes medians of, & nothing
    else. Reading only these off the disk leaves out what costs the most to hold: the per-event
    Phred lists, the alignments, & the edit & exact columns of every threshold, none of which the
    counts touch.

    Parameters:
    id_col (str): id column name
    extra_phred (list): Phred thresholds above 0
    signature_col (str, optional): signature column name (Default: 'Signature')
    n_extra_nt (int, optional): extra nucleotide differences allowed (Default: 0)
    """
    # 'Signature' is what the per-read table calls it & what the per-position profile reads;
    # signature_col is what the caller calls it & what the counts drop their empty rows on. They
    # are the same name in every ordinary run, & both are here so neither use can miss it.
    cols = ['Signature', signature_col, id_col]
    cols += ['Read_Phred_min','Read_Phred_median','Read_Phred_mean','Read_Phred_max',
             'Signature_Phred_min','Signature_Phred_median','Signature_Phred_mean','Signature_Phred_max']
    cols += [f'{id_col}_Q{q}' for q in extra_phred]
    if n_extra_nt>0:
        cols.append('Exact_match')
    return list(dict.fromkeys(cols)) # in order, without repeating a name

def _read_signature_columns(pt: str, columns: list) -> pd.DataFrame:
    """
    _read_signature_columns(): read only these columns of a Signature file

    Parameters:
    pt (str): Signature file path
    columns (list): columns to read
    """
    suf = io.file_format(pt)
    if suf=='parquet':
        import pyarrow.parquet as pq
        have = set(pq.read_schema(pt).names) # a name the file does not hold raises in pyarrow
        return io.read_parquet(pt, columns=[col for col in columns if col in have])
    return pd.read_csv(pt, usecols=lambda col: col in columns)

def _position_profile_from(df_fastq: pd.DataFrame, ref_seq: str, upto: int, align_dims: tuple,
                           position_reads: int, position_hits) -> tuple:
    """
    _position_profile_from(): add the per-position difference rate of reads this run did not align

    The profile is counted as each read is aligned, so a resumed run is missing the reads an earlier
    one did. Their Signatures are in the blocks that were read back, written as text, so they are
    parsed & counted here instead.

    Parameters:
    df_fastq (dataframe): the whole per-read table
    ref_seq (str): reference sequence
    upto (int): how many reads at the start of the table this run did not align
    align_dims (tuple): (start_i, end_i) the run is aligning
    position_reads (int): reads counted so far
    position_hits: per-position counts so far
    """
    for signature in df_fastq['Signature'].head(upto):
        if signature is None or (not isinstance(signature,(str,Signature)) and pd.isna(signature)):
            continue
        if isinstance(signature,str):
            signature = parse_signature_literal(signature)
        position_reads += 1
        for snv in signature.snvs:
            if 0 <= snv.pos < len(position_hits):
                position_hits[snv.pos] += 1
    return position_reads, position_hits

def _signature_stats_reads(out_dir: str, fastq_name: str) -> tuple:
    """
    _signature_stats_reads(): the read totals an earlier count_signatures() run recorded for a fastq file

    'reads_total' & 'reads_processed' come from the fastq file, which a sample counted from a saved
    Signature file no longer has to hand. Every run writes them to '{out_dir}/.count_signature/
    *_stats.csv', so they are read back from the newest stats file naming this fastq.

    They are reported, not used: fractions & percents are shares of the assigned counts, so a sample
    whose totals cannot be found is still counted correctly & only leaves those 2 columns empty.

    Parameters:
    out_dir (str): count_signatures() output directory
    fastq_name (str): fastq name (no suffix)
    """
    dir = os.path.join(out_dir,'.count_signature')
    if os.path.isdir(dir):
        fns = sorted([fn for fn in os.listdir(dir) if fn.endswith('_stats.csv') and fn!=STATS_PROGRESS], reverse=True) # newest first
        if STATS_PROGRESS in os.listdir(dir): # a killed run leaves only this one
            fns.append(STATS_PROGRESS)
        for fn in fns:
            try:
                df_stats = pd.read_csv(os.path.join(dir,fn))
            except Exception:
                continue
            if 'file' not in df_stats.columns:
                continue
            hit = df_stats[df_stats['file'].astype(str)==fastq_name]
            if len(hit)>0 and 'reads_total' in hit.columns and 'reads_processed' in hit.columns:
                return int(hit.iloc[-1]['reads_total']), int(hit.iloc[-1]['reads_processed'])
    print(f"Warning: did not find read totals for {fastq_name} in {dir}; its 'reads_total' & "
          f"'reads_processed' are empty. Its counts, fractions & percents are unaffected.")
    return None, None

def signature_convert(pt: str, signature_suf: str='.csv', out_dir: str=None, replace: bool=False,
                      show: bool=True) -> str:
    '''
    signature_convert(): rewrite 1 Signature file in another format

    Parameters:
    pt (str): Signature file path (.parquet, .csv or .csv.gz)
    signature_suf (str, optional): format to write (Default: '.csv', i.e. back to human-readable)
    out_dir (str, optional): directory for the new file (Default: None => beside the original)
    replace (bool, optional): delete the original once the new file is written (Default: False)
    show (bool, optional): print what was written (Default: True)

    Returns the path written.

    Dependencies: os & io

    Note: replace=False leaves both formats of that fastq name in the directory. count_signatures_dir()
          then reads the newest & warns; pass replace=True, or convert into an out_dir, to avoid it.

    Note: the table is not touched, so converting back & forth returns the same rows & columns.
          A '.csv' round trip still goes through pandas' text writer, so an all-missing column
          comes back as float rather than object, exactly as it does for a run written as .csv.
    '''
    if signature_suf not in SIGNATURE_SUFS:
        raise ValueError(f"signature_suf={signature_suf!r} needs to be one of {list(SIGNATURE_SUFS)}")
    name = signature_name(pt)
    out = os.path.join(out_dir if out_dir is not None else os.path.dirname(pt), f'{name}{signature_suf}')
    if os.path.abspath(out)==os.path.abspath(pt):
        if show:
            print(f'{os.path.basename(pt)} is already {signature_suf}')
        return pt
    io.save(obj=io.get(pt=pt), file=out)
    if replace:
        os.remove(pt)
    if show:
        print(f'{os.path.basename(pt)} -> {os.path.basename(out)}'
              f' ({os.path.getsize(pt)/1e6:.1f} MB -> {os.path.getsize(out)/1e6:.1f} MB)'
              if not replace else f'{os.path.basename(pt)} -> {os.path.basename(out)}')
    return out

def signature_convert_dir(dir: str, signature_suf: str='.csv', out_dir: str=None, replace: bool=False,
                          recursive: bool=False, signature_folder: str='Signature', show: bool=True) -> list:
    '''
    signature_convert_dir(): rewrite every Signature file of a directory in another format

    Parameters:
    dir (str): directory holding Signature files, or (with recursive=True) a run directory holding
               '{signature_folder}' directories
    signature_suf (str, optional): format to write (Default: '.csv')
    out_dir (str, optional): directory for the new files (Default: None => beside the originals;
                             with recursive=True the tree below dir is recreated under it)
    replace (bool, optional): delete each original once its new file is written (Default: False)
    recursive (bool, optional): search dir for '{signature_folder}' directories (Default: False)
    signature_folder (str, optional): signature directory name (Default: 'Signature')
    show (bool, optional): print a line per file & the total (Default: True)

    Returns the paths written.

    Dependencies: os, io & signature_convert()
    '''
    dirs = list(_iter_signature_dirs(dir, signature_folder=signature_folder)) if recursive else [dir]
    written = []
    before = after = 0
    for found_dir in dirs:
        files = signature_files(found_dir)
        if out_dir is None:
            dest = None
        elif recursive:
            dest = os.path.join(out_dir, os.path.relpath(found_dir, start=dir))
        else:
            dest = out_dir
        for pt in files:
            before += os.path.getsize(pt)
            out = signature_convert(pt=pt, signature_suf=signature_suf, out_dir=dest,
                                    replace=replace, show=False)
            after += os.path.getsize(out)
            written.append(out)
    if show:
        print(f'{len(written)} Signature file(s) -> {signature_suf}: '
              f'{before/1e6:.1f} MB -> {after/1e6:.1f} MB'
              + (f' ({before/after:.1f}x smaller)' if after and after<before else
                 f' ({after/before:.1f}x larger)' if before and after>before else ''))
    return written

def count_signatures(df_ref: pd.DataFrame | str, signature_col: str, id_col: str, edit_col: str, fastq_dir: str, 
                    out_dir: str, out_file: str, config_key: str = None, in_file: pd.DataFrame | str=None, sequence: str=None, n_extra_nt: int=0,
                    df_motif5: pd.DataFrame | str=None, df_motif3: pd.DataFrame | str=None, fastq_col: str=None,  meta: pd.DataFrame | str=None, 
                    spacer_col: str='Spacer_sequence', ngRNA_spacer_col: str=None, cut_window: int=0, match_score: float = 2, mismatch_score: float = -1, open_gap_score: float = -10, extend_gap_score: float = -0.1, 
                    align_dims: tuple=(0,0), align_ckpt: int=10000, save_alignments: bool=False, return_df: bool=False, 
                    min_phred: tuple | list | int = (0, 10, 20, 30), position_profile: bool=True,
                    signature_suf: str='.parquet', resume: bool=True, fastq_suf: str='.fastq.gz', chunk: int=None,
                    literal_eval: bool=True, plot_suf: str=None, show: bool=False, sh: bool=False, **plot_kwargs) -> pd.DataFrame:
    ''' 
    count_signatures(): generate signatures from fastq read region alignments to WT sequence; count signatures, plot and return fastq signatures dataframe

    Parameters:
    df_ref (dataframe | str): annotated reference library dataframe (or file path)
    signature_col (str): signature column name in the annotated reference library
    id_col (str): id column name in the annotated reference library
    edit_col (str): edit column name in the annotated reference library
    fastq_dir (str): directory with fastq files
    out_dir (str): directory for output files
    out_file (str): output filename

    Note: each fastq file is moved into a new '{fastq_dir}/processed' subdirectory once it has been fully counted.
          If 'processed' already exists, 'processed1' is used instead, then 'processed2', & so on until the name is
          free, so that fastq files from previous runs are never overwritten.

    config_key (str, option 1): Configuration key (FWD primer_REV primer) with 'sequence'
    sequence (str, option 2): Target sequence; retrieved from 'config_key' or 'in_file' if not provided
    in_file (dataframe | str, option 3): Input file (.txt or .csv) with sequences for PrimeDesign. Format: target_name,target_sequence,aa_index (column names required)

    min_phred (tuple | list | int, optional): Phred+33 thresholds to score every read at (Default: (0, 10, 20, 30))

    Note: a read is classified by an exact match of its whole Signature, so 1 base the instrument is
          unsure of is enough to hold it out of both 'WT' & its edit & drop it into 'Not WT'. Each
          threshold re-scores the SAME alignments with the Signature events below it dropped (read as
          reference, as get_fastqs()'s 'qmask' does upstream), which costs no extra alignment -- the
          step that is ~98% of the runtime. 0 is always scored & is the unfiltered result: it keeps
          '{out_file}', & every other threshold is written beside it as '{out_file}_Q{threshold}'.
          Comparing them is the cheapest check that a run is not reporting sequencer error as biology:
          if the outcome percentages move a lot between Q0 & Q20, base quality is driving them.

    signature_suf (str, optional): format of the per-read Signature files: '.parquet' (Default; ~14x
                                   smaller & ~10x faster than .csv, needs pyarrow), '.csv' to keep them
                                   human-readable, or '.csv.gz'. The counts & aggregate outputs named by
                                   out_file are .csv whatever this says, so the results stay readable.
    resume (bool, optional): pick a killed run up where it stopped instead of aligning it again from
                             the start (Default: True)
    fastq_suf (str, optional): fastq suffix used to name the 'fastq_file' of a sample counted from a
                               Signature file an earlier run left, whose fastq file is no longer in
                               fastq_dir (Default: '.fastq.gz')

    Note: alignment is ~98% of the runtime, so a run that a time or memory limit kills part way
          through has usually spent most of its budget. Every 'align_ckpt' reads the results so far
          are written to '{out_dir}/Signature/.part/', & a fastq file is only moved into 'processed'
          & its Signature file moved into '{out_dir}/Signature/' once it is counted all the way
          through. A resubmit therefore sees: fastq files still in fastq_dir are the ones left to
          align, a checkpoint says which read to start on, & a Signature file with no fastq file in
          fastq_dir is a sample this run did not align but still has to count. Pass resume=False to
          align everything again regardless.

    Note: a Signature file left by an earlier run is counted without being aligned again, so the
          counts cover every sample whether this run aligned it or not. Its read totals come from
          the '{out_dir}/.count_signature/*_stats.csv' the earlier run wrote; without those, the
          sample is named in a warning & left out of the counts rather than counted against the
          wrong denominator.

    position_profile (bool, optional): save the per-position difference rate of each fastq file, which
                                       is where a bad sequencing cycle shows up (Default: True)
    n_extra_nt (int, optional): number of extra nucleotide differences allowed for Signature match (Default: 0)
    df_motif5 (dataframe | str, optional): 5' motif dataframe (or file path)
    df_motif3 (dataframe | str, optional): 3' motif dataframe (or file path)
    fastq_col (str, optional): fastq column name in the annotated reference library (Default: None => every pegRNA in the
                               reference library is used for every fastq file). If provided, each fastq file only uses the
                               pegRNAs whose '{fastq_col}' matches it.
    meta (DataFrame | str, optional): meta dataframe (or file path) must have 'fastq_file' column (Default: None)

    Note: cut site outcomes are searched whenever the annotated reference library has '{signature_col}_nick_index' or spacer_col;
          reads that do not match an edit but have indels/substitutions (other than the intended edit) that overlap or are directly
          adjacent to a pegRNA cut site are labeled '{edit} indels' or '{edit} non-indels' (substitutions only) instead of 'Not WT'.

    Note: if the annotated reference library has '{signature_col}_ref' (from edms.bio.pe.pegRNA_signature()), it must equal ref_seq so that
          the library & read Signatures share a reference frame; '{signature_col}_nick_index' & '{signature_col}_ngRNA_nick_index'
          (same frame) are then used for the cut sites instead of searching spacers in ref_seq, which also covers spacers that extend
          past ref_seq & PE3b ngRNAs (whose spacers match the edit sequence).
    spacer_col (str, optional): spacer column name in the annotated reference library used to find pegRNA cut sites if
                                '{signature_col}_nick_index' (from edms.bio.pe.pegRNA_signature()) is missing (Default: 'Spacer_sequence')
    ngRNA_spacer_col (str, optional): ngRNA spacer column name in the annotated reference library (same row as the pegRNA spacer; probably
                                      'ngRNA_Spacer_sequence') used to also find ngRNA nick sites if '{signature_col}_ngRNA_nick_index' 
                                      (from edms.bio.pe.pegRNA_signature()) is missing; labeled '{edit} ngRNA indels' or '{edit} ngRNA non-indels'
                                      (pegRNA cut site outcomes take priority) (Default: None => pegRNA cut sites only, unless 
                                      '{signature_col}_ngRNA_nick_index' is present)
    cut_window (int, optional): # of additional nucleotides from the cut site to search for indels/substitutions (Default: 0 => overlap or directly adjacent)
    match_score (float, optional): match score for pairwise alignment (Default: 2)
    mismatch_score (float, optional): mismatch score for pairwise alignment (Default: -1)
    open_gap_score (float, optional): open gap score for pairwise alignment (Default: -10)
    extend_gap_score (float, optional): extend gap score for pairwise alignment (Default: -0.1)
    align_dims (tuple, optional): (start_i, end_i) alignments per fastq file to save compute (Default: None)
    align_ckpt (int, optional): save checkpoints for alignments (Default: 10000)
    chunk (int, optional): reads to hold in memory at a time (Default: None => align_ckpt)

    Note: the fastq file is read, aligned & written a block of 'chunk' reads at a time, so the reads
          this holds are a function of the block size & not of how deeply the sample was sequenced.
          It used to read the whole file into 2 lists before aligning anything -- ~1.9 KB a read for
          a 200 bp region, the quality list being almost all of it, so ~1.8 GB of a 1M read fastq
          before a single alignment & before any of the per-read output. Each block goes to
          '{out_dir}/Signature/.part/{fastq_name}.{block}{signature_suf}' & they are joined into the
          1 per-read file at the end, which also means the blocks already there say how far a killed
          run got.
    save_alignments (bool, optional): save alignments (Default: False, save memory)
    return_df (bool, optional): return dataframe (Default: False)
    literal_eval (bool, optional): convert string representations (Default: True)
    plot_suf (str, optional): plot type suffix with '.' (Default: None => no plots, '.all' => .png, .pdf, & .svg)
    show (bool, optional): show plots (Default: False)
    sh (bool, optional): combine output log files into a single file in working directory (Default: False)
    
    **plot_kwargs (optional): plot keyword arguments
    '''
    # Initialize timer
    memory_timer(reset=True)

    # Intialize the aligner
    aligner = PairwiseAligner()
    aligner.mode = 'global'  # Use 'local' for local alignment
    aligner.match_score = match_score  # Score for a match
    aligner.mismatch_score = mismatch_score  # Penalty for a mismatch; applied to both strands
    aligner.open_gap_score = open_gap_score  # Penalty for opening a gap; applied to both strands
    aligner.extend_gap_score = extend_gap_score  # Penalty for extending a gap; applied to both strands

    # Get dataframe from file path if needed
    if type(df_ref)==str: 
        df_ref = io.get(df_ref,literal_eval=literal_eval)
    
    # Check dataframe for alignment, id, & fastq columns
    if signature_col not in df_ref.columns.tolist():
        raise Exception(f'Missing signature column: {signature_col}') 
    if id_col not in df_ref.columns.tolist():
        raise Exception(f'Missing id column: {id_col}')
    if edit_col not in df_ref.columns.tolist():
        raise Exception(f'Missing edit column: {edit_col}')
    if fastq_col is not None:
        if fastq_col not in df_ref.columns.tolist():
            raise Exception(f'Missing fastq column: {fastq_col}')
    
    # Check dataframe for Signature reference frame & nick columns (from edms.bio.pe.pegRNA_signature()) or spacer columns to find cut site outcomes (if needed)
    signature_ref_col = f'{signature_col}_ref'
    nick_col = f'{signature_col}_nick_index'
    ngRNA_nick_col = f'{signature_col}_ngRNA_nick_index'
    if signature_ref_col not in df_ref.columns.tolist():
        print(f"Warning: Did not check that the reference library Signatures share ref_seq's reference frame.\n"
              f"Missing column: {signature_ref_col} (rerun edms.bio.pe.pegRNA_signature() to add it)")
    
    cut_site_search = nick_col in df_ref.columns.tolist() or spacer_col in df_ref.columns.tolist()
    if cut_site_search==False and fastq_col is not None:
        print(f"Warning: Did not search for cut site outcomes.\nMissing nick column ({nick_col}) & spacer column ({spacer_col})")
    if cut_site_search and ngRNA_nick_col not in df_ref.columns.tolist() and ngRNA_spacer_col is not None and ngRNA_spacer_col not in df_ref.columns.tolist():
        raise Exception(f'Missing ngRNA spacer column: {ngRNA_spacer_col}')
    ngRNA_search = cut_site_search and (ngRNA_nick_col in df_ref.columns.tolist() or ngRNA_spacer_col is not None)

    # Get ref_seq from config_key, in_file, or sequence
    if sequence is None: 
        if in_file is not None: # Use in_file to get sequence
            if type(in_file)==str: # Get dataframe from file path if needed
                in_file = io.get(in_file)
            sequence = in_file.iloc[0]['target_sequence'].split('(')[1].split(')')[0]
        
        elif config_key is not None: # Use config_key to get sequence
            sequence = config.get_info(id=config_key)['sequence']
        
        else: # No sequence provided
            raise(ValueError("'config_key', 'sequence' or 'in_file' are required. If multiple are provided, 'sequence' (1st) or 'config_key' (2nd) will be used."))
    
    ref_seq = sequence
    if ref_seq is None or len(ref_seq) == 0:
        raise ValueError("ref_seq has zero length. Check sequence/config_key/in_file.")
    
    # Get & check motif dataframes from file path if needed
    if df_motif5 is not None:
        if type(df_motif5)==str: 
            df_motif5 = io.get(df_motif5)
        if 'fastq_file' not in df_motif5.columns.tolist():
            raise Exception('Missing column in df_motif5: fastq_file') 
        if 'end_i' not in df_motif5.columns.tolist():
            raise Exception('Missing column in df_motif5: end_i') 
    
    if df_motif3 is not None:
        if type(df_motif3)==str: 
            df_motif3 = io.get(df_motif3)
        if 'fastq_file' not in df_motif3.columns.tolist():
            raise Exception('Missing column in df_motif3: fastq_file') 
        if 'start_i' not in df_motif3.columns.tolist():
            raise Exception('Missing column in df_motif3: start_i') 
    
    # Check if align_dims is a tuple of length 2 with start_i greater than end_i
    if align_dims is None:
        align_dims=(0,0)
    elif not isinstance(align_dims, tuple) or len(align_dims) != 2:
        raise ValueError(f"align_dims={align_dims} was not a tuple of length 2")
    else:
        if align_dims[0]<0 or align_dims[1]<0:
            raise ValueError(f"align_dims={align_dims} needs to be greater than 0")
        if align_dims[1]<align_dims[0]:
            raise ValueError(f"align_dims={align_dims} needs to be in the form (start_i, end_i)")

    # Check if align_ckpt is a positive integer
    if not isinstance(align_ckpt, int) or align_ckpt <= 0:
        raise ValueError(f"align_ckpt={align_ckpt} needs to be a positive integer")

    # Check if chunk is a positive integer; align_ckpt is the block boundary unless told otherwise
    if chunk is None:
        chunk = align_ckpt
    if not isinstance(chunk, int) or chunk <= 0:
        raise ValueError(f"chunk={chunk} needs to be a positive integer")
    
    # Memory & stats reporting
    memories = []
    stats = []
    
    # Convert string representations into Signature objects
    df_ref[signature_col] = [parse_signature_literal(signature) for signature in df_ref[signature_col]]

    # Create output dataframe with counts and fraction from fastq files and reference dataframe
    # Phred thresholds: 0 (unfiltered) is always scored & keeps the original filenames.
    min_phred_ls = sorted({int(q) for q in ([min_phred] if isinstance(min_phred, (int, float)) else min_phred)} | {0})
    extra_phred = [q for q in min_phred_ls if q > 0]
    out_df_by_q = {q: pd.DataFrame() for q in extra_phred}
    out_df2_by_q = {q: pd.DataFrame() for q in extra_phred}
    position_profile_rows = []
    signature_suf = signature_suffix(signature_suf) # '.parquet' unless pyarrow is missing

    out_df = pd.DataFrame() # Individual edits
    out_df2 = pd.DataFrame() # Aggregate edits
    if n_extra_nt>0:
        out_df3 = pd.DataFrame() # Individual edits minus extra nt differences
        out_df4 = pd.DataFrame() # Aggregate edits minus extra nt differences

    # List the fastq files before making the processed directory (so it is not listed as an input),
    # then make 'processed' in fastq_dir; count up ('processed1', 'processed2', ...) until the name is
    # free so that fastq files moved there by previous runs are never overwritten.
    fastq_files = os.listdir(fastq_dir)
    processed_dir = os.path.join(fastq_dir,'processed')
    processed_i = 1
    while os.path.exists(processed_dir):
        processed_dir = os.path.join(fastq_dir,f'processed{processed_i}')
        processed_i += 1
    os.makedirs(processed_dir)
    print(f'Created {processed_dir}')

    # The run's work: every fastq file still in fastq_dir to align (from the start, or from the read
    # its checkpoint reached), then every Signature file an earlier run finished whose fastq file is
    # no longer here to align. Without that 2nd group a resubmit would write counts covering only
    # what it happened to align, quietly leaving the samples of the killed run out of its own output.
    work = [(fastq_file, None) for fastq_file in fastq_files]
    if resume:
        aligning = {fastq_file[:-len(suf)] for fastq_file in fastq_files
                    for suf in ('.fastq.gz','.fastq') if fastq_file.endswith(suf)}
        for pt in signature_files(os.path.join(out_dir,'Signature')) if os.path.isdir(os.path.join(out_dir,'Signature')) else []:
            name = signature_name(pt)
            if name in aligning:
                continue # this run is aligning it; its own table replaces the old one
            work.append((f'{name}{fastq_suf}', pt))
        if len(work)>len(fastq_files):
            print(f'Counting {len(work)-len(fastq_files)} sample(s) from Signature files an earlier run left: '
                  f"{', '.join(signature_name(pt) for _,pt in work if pt is not None)}")
    # Sorted, so the rows of a resumed run land in the same order as an uninterrupted one's: which
    # samples this run aligned & which it read back is not something the output should depend on.
    work = sorted(work, key=lambda pair: t.natural_key(pair[0]))

    for fastq_file, recount_pt in work: # Iterate through fastq files & the Signature files of earlier runs
        
        # Counted by _iter_fastq_regions() as it reads, because nothing holds the whole file now
        tally = {'reads': 0, 'processed': 0, 'regions': 0, 'missing5': 0, 'missing3': 0, 'overlap53': 0}
        
        if fastq_file.endswith(".fastq.gz"): # Compressed fastq
            fastq_name = fastq_file[:-len(".fastq.gz")] # Get fastq name
        elif fastq_file.endswith(".fastq"): # Uncompressed fastq
            fastq_name = fastq_file[:-len(".fastq")] # Get fastq name
        else: # Not a fastq file
            print(f"Processing {fastq_file}...")
            print("Not a fastq file")
            continue
        
        if df_motif5 is not None:
            fastq_motif5 = df_motif5[df_motif5['fastq_file']==fastq_file].reset_index(drop=True) # Isolate fastq motif5 info
        if df_motif3 is not None:
            fastq_motif3 = df_motif3[df_motif3['fastq_file']==fastq_file].reset_index(drop=True) # Isolate fastq motif3 info
        
        if fastq_col is not None: 
            fastq_df_ref = df_ref[df_ref[fastq_col]==fastq_file].reset_index(drop=True) # Isolate fastq reference library info (if needed)
        else: 
            fastq_df_ref = df_ref.copy()
        

        if recount_pt is not None: # Aligned by an earlier run; counted here without aligning again
            print(f"Counting {fastq_file} from {os.path.basename(recount_pt)} (aligned by an earlier run)...")
            reads, reads_processed = _signature_stats_reads(out_dir=out_dir, fastq_name=fastq_name)
            regions_iter = iter(()) # nothing to align: its per-read table is already written
        
        else: # The fastq file itself, read a region at a time rather than all at once
            print(f"Processing {fastq_file}...") # Get reads
            regions_iter = _iter_fastq_regions(
                fastq_dir=fastq_dir, fastq_file=fastq_file, tally=tally, align_dims=align_dims,
                fastq_motif5=fastq_motif5 if df_motif5 is not None else None,
                fastq_motif3=fastq_motif3 if df_motif3 is not None else None)
        # Append # of reads & alignment range to fastq_df_ref. The reads are counted as they are
        # read now, so the totals are only known once the pass is over; the columns are put here,
        # in the order they have always been in, & filled in below once they are known.
        previous_cols = list(fastq_df_ref.columns) # remove previous columns when duplicating metadata for WT & Not WT
        fastq_df_ref['reads_total']= [None]*len(fastq_df_ref)
        fastq_df_ref['reads_processed']= [None]*len(fastq_df_ref)
        fastq_df_ref['align_dims']= [None]*len(fastq_df_ref)

        # Append metadata...
        fastq_df_ref['fastq_file'] = [fastq_file]*len(fastq_df_ref)
        
        if meta is not None: # ...and merge with meta
            if type(meta)==str: # Get from file path if needed
                meta = io.get(pt=meta)
            
            if id_col in list(meta.columns):
                meta.drop(columns=[id_col],inplace=True)

            if 'fastq_file' not in list(meta.columns): # Check for 'fastq_file' column
                print(f"Warning: Did not merge with meta.\nmeta needs 'fastq_file' column.\nDetected columns: {list(meta.columns)}")
            else: # Merge on 'fastq_file' column
                fastq_df_ref = pd.merge(left=fastq_df_ref,right=meta,on='fastq_file',how='left')
        
        # Add WT & Not WT
        Not_WT_WT_df = pd.concat([fastq_df_ref.iloc[0:1][[col for col in fastq_df_ref.columns if col not in previous_cols]]]*2, ignore_index=True)
        Not_WT_WT_df[id_col] = ['Not WT', 'WT']
        Not_WT_WT_df[edit_col] = ['Not WT', 'WT']

        # Check that the reference library Signatures share ref_seq's reference frame
        if signature_ref_col in fastq_df_ref.columns.tolist():
            _check_signature_frame(fastq_df_ref=fastq_df_ref, id_col=id_col, signature_ref_col=signature_ref_col, ref_seq=ref_seq)

        # Find pegRNA cut sites (& ngRNA nick sites) & create cut site outcome rows ('{edit} (ngRNA) indels' & '{edit} (ngRNA) non-indels'), which are added after the alignments
        # Nick indexes from edms.bio.pe.pegRNA_signature() are used if available (Signature reference frame); otherwise, spacers are searched in ref_seq
        cut_sites = []
        cut_site_outcomes = {}
        if cut_site_search and len(fastq_df_ref)>0:
            nick_sources = [('pegRNA', nick_col, spacer_col, '')]
            if ngRNA_search:
                nick_sources.append(('ngRNA', ngRNA_nick_col, ngRNA_spacer_col, 'ngRNA '))
            for gRNA, nick_source_col, spacer_source_col, prefix in nick_sources: # pegRNA cut sites (& ngRNA nick sites)
                if nick_source_col in fastq_df_ref.columns.tolist(): # Nick indexes from edms.bio.pe.pegRNA_signature()
                    for id, edit, id_signature, nick in t.zip_cols(df=fastq_df_ref, cols=[id_col, edit_col, signature_col, nick_source_col]):
                        nick = _nick_index_value(nick)
                        if nick is None:
                            if gRNA=='pegRNA':
                                print(f"Warning: {id} is missing its {nick_source_col}; did not search for its cut site outcomes.")
                            continue # No nick for this row (e.g., pegRNA without ngRNA)
                        cut_sites.append((id, edit, id_signature, nick, prefix))
                
                else: # Search spacers in ref_seq
                    for id, edit, id_signature, spacer in t.zip_cols(df=fastq_df_ref, cols=[id_col, edit_col, signature_col, spacer_source_col]):
                        if not isinstance(spacer, str) or len(spacer)==0: # No spacer for this row (e.g., pegRNA without ngRNA)
                            continue
                        id_cut_sites = cut_site_indexes(spacer=spacer, seq=ref_seq)
                        if len(id_cut_sites)==0:
                            print(f"Warning: {id} {gRNA} spacer ({spacer}) was not found in ref_seq; did not search for its cut site outcomes.")
                        cut_sites.extend([(id, edit, id_signature, cut_site, prefix) for cut_site in id_cut_sites])
            
            cut_site_df, cut_site_outcomes = _cut_site_rows(fastq_df_ref=fastq_df_ref, id_col=id_col, edit_col=edit_col, 
                                                            previous_cols=previous_cols, ngRNA=ngRNA_search)
            print(f"pegRNA cut sites: {sorted(set([cut_site for _,_,_,cut_site,prefix in cut_sites if prefix=='']))}")
            if ngRNA_search:
                print(f"ngRNA nick sites: {sorted(set([cut_site for _,_,_,cut_site,prefix in cut_sites if prefix=='ngRNA ']))}")
        
        fastq_df_ref = pd.concat([fastq_df_ref, Not_WT_WT_df], ignore_index=True)

        # Signature -> (edit, id) once per fastq file, so each threshold's exact-match search is a
        # dict hit instead of another scan of the whole reference library per read.
        signature_lookup = _signature_lookup(fastq_df_ref=fastq_df_ref, id_col=id_col, edit_col=edit_col,
                                             signature_col=signature_col)

        # Expand Signature Units from Signature Objects in the reference dataframe
        if n_extra_nt > 0:
            fastq_df_ref[f"{signature_col}_units"] = [expand_signature_units(signature) if id != 'Not WT' and id != 'WT' else None for id,signature in t.zip_cols(df=fastq_df_ref, cols=[id_col,signature_col])]

        # Perform alignments, compute Signatures, assign genotype id, & append to fastq dataframe to dictionary
        print("Perform Alignments & Compute Signatures")
        if save_alignments==True: alignment_ls = []
        signature_ls = []
        snv_quals_ls = []
        indel_quals_ls = []
        extra_id_ls = {q: [] for q in extra_phred}      # 1 list per threshold above 0
        extra_edit_ls = {q: [] for q in extra_phred}
        extra_exact_ls = {q: [] for q in extra_phred}
        position_hits = np.zeros(len(ref_seq), dtype=np.int64)
        position_reads = 0
        id_ls = []
        edit_ls = []
        exact_ls = []
        read_phred_min_ls = []
        read_phred_median_ls = []
        read_phred_mean_ls = []
        read_phred_max_ls = []
        signature_phred_min_ls = []
        signature_phred_median_ls = []
        signature_phred_mean_ls = []
        signature_phred_max_ls = []

        def _df_fastq(base: int=0) -> pd.DataFrame:
            """The block of reads in the lists. 1 builder, so a part file & a finished file never
            differ in their columns -- a part that left out the per-event Phred & the per threshold
            outcomes could not be joined on without losing them for those reads.

            'base' is the Read_i of the 1st read in the block, so each block carries where it sits
            in the fastq file rather than counting from 0."""
            cols = {'Read_i': np.arange(base, base+len(signature_ls))}
            if save_alignments==True:
                cols['Alignment'] = alignment_ls
            cols.update({'Signature': signature_ls,
                         id_col: id_ls,
                         edit_col: edit_ls,
                         'Exact_match': exact_ls,
                         'Read_Phred_min': read_phred_min_ls,
                         'Read_Phred_median': read_phred_median_ls,
                         'Read_Phred_mean': read_phred_mean_ls,
                         'Read_Phred_max': read_phred_max_ls,
                         'Signature_Phred_min': signature_phred_min_ls,
                         'Signature_Phred_median': signature_phred_median_ls,
                         'Signature_Phred_mean': signature_phred_mean_ls,
                         'Signature_Phred_max': signature_phred_max_ls})
            df = pd.DataFrame(cols)
            # Per-event Phred & the outcome at each threshold ride along in the SAME per-read file
            # rather than 1 copy of it per threshold: the Signature of a read never changes, so a
            # 2nd copy would be ~160 MB of near-duplicate for a run this size. With the per-event
            # quality here, a threshold that is not in min_phred can still be derived downstream.
            df['Signature_SNV_Phred'] = snv_quals_ls
            df['Signature_Indel_Phred'] = indel_quals_ls
            for q in extra_phred:
                df[f'{id_col}_Q{q}'] = extra_id_ls[q]
                df[f'{edit_col}_Q{q}'] = extra_edit_ls[q]
                df[f'Exact_match_Q{q}'] = extra_exact_ls[q]
            return df

        def _clear_signature_lists():
            """Let go of the block just written. position_hits & position_reads are NOT cleared:
            they are the whole fastq file's profile, & they are 1 array & 1 int however many reads
            go through."""
            if save_alignments==True:
                del alignment_ls[:]
            for ls in (signature_ls, snv_quals_ls, indel_quals_ls, id_ls, edit_ls, exact_ls,
                       read_phred_min_ls, read_phred_median_ls, read_phred_mean_ls, read_phred_max_ls,
                       signature_phred_min_ls, signature_phred_median_ls, signature_phred_mean_ls,
                       signature_phred_max_ls):
                del ls[:]
            for q in extra_phred:
                del extra_id_ls[q][:]
                del extra_edit_ls[q][:]
                del extra_exact_ls[q][:]

        # Resume: each block of reads was written to its own part file as it was aligned, so the
        # blocks already on disk say how far the killed run got. They stay there & are joined on
        # at the end, which is why nothing has to be read back into the lists above.
        start_s = 0
        parts = signature_parts(out_dir=out_dir, fastq_name=fastq_name) if (resume and recount_pt is None) else []
        if len(parts)>0: # a block written by an older edms, or under a different min_phred, is no use
            missing = [col for col in _df_fastq().columns if col not in io.get(pt=parts[0]).columns]
            if len(missing)>0:
                print(f"Warning: {fastq_name} was not resumed from its {len(parts)} block(s); they are "
                      f"missing {', '.join(missing)}, which would be empty for their reads. "
                      f"Aligning {fastq_name} from the start.")
                signature_part_clear(out_dir=out_dir, fastq_name=fastq_name)
                parts = []
        if len(parts)>0:
            start_s = len(parts)*chunk
            print(f'Resuming {fastq_name} at read {start_s+align_dims[0]} '
                  f'({len(parts)} block(s) of {chunk} already aligned)')
        chunk_i = len(parts)

        def _flush():
            """Write the block in the lists to its own part file & let go of it. What this run
            holds is then a function of 'chunk' & not of how deeply the sample was sequenced."""
            nonlocal chunk_i
            io.save(obj=_signature_text(_df_fastq(base=align_dims[0]+chunk_i*chunk)),
                    file=_signature_part_pt(out_dir=out_dir, fastq_name=fastq_name,
                                            chunk_i=chunk_i, signature_suf=signature_suf))
            chunk_i += 1
            _clear_signature_lists()

        for s, (read_seq, read_quals) in enumerate(regions_iter): # Iterate through regions as they are read

            # Reads an earlier run already aligned; its part files are joined on at the end, so
            # aligning them again would only cost the time this is here to save. The fastq file
            # still has to be read through to reach the rest: it cannot be seeked into.
            if s < start_s:
                continue

            # Alignment Status
            if s==start_s: # Initial
                print(f'{s+1} reads in')

            elif len(signature_ls)>=chunk: # A full block: write it out & carry on with an empty one
                print(f'{s+1} reads in')
                _flush()
                memories.append(memory_timer(task=f"{fastq_name} (alignment/signature {s+1} reads in)"))

            # Alignment -> Signature -> Genotype ID
            if read_seq is None or len(read_seq) == 0: # Missing region
                if save_alignments==True: 
                    alignment_ls.append(None)
                signature_ls.append(None)
                snv_quals_ls.append(None)
                indel_quals_ls.append(None)
                id_ls.append(None)
                edit_ls.append(None)
                exact_ls.append(None)
                for q in extra_phred:                   # a read with no region has no outcome at any threshold
                    extra_id_ls[q].append(None)
                    extra_edit_ls[q].append(None)
                    extra_exact_ls[q].append(None)
                read_phred_min_ls.append(None)
                read_phred_median_ls.append(None)
                read_phred_mean_ls.append(None)
                read_phred_max_ls.append(None)
                signature_phred_min_ls.append(None)
                signature_phred_median_ls.append(None)
                signature_phred_mean_ls.append(None)
                signature_phred_max_ls.append(None)
                continue

            # Found region
            # Alignment & Signature
            alignment = aligner.align(Seq(ref_seq.upper()),Seq(read_seq.upper()))[0]
            signature = signature_from_alignment(ref_seq=ref_seq.upper(),
                                                    query_seq=read_seq.upper(),
                                                    alignment=alignment)
            if save_alignments==True: alignment_ls.append(alignment)
            signature_ls.append(signature)
            
            # WT: no SNVs or indels
            if not signature.snvs and not signature.indels:
                position_reads += 1
                snv_quals_ls.append([])
                indel_quals_ls.append([])
                id_ls.append('WT')
                edit_ls.append('WT')
                exact_ls.append('WT')
                for q in extra_phred:                   # nothing to drop, so WT at every threshold
                    extra_id_ls[q].append('WT')
                    extra_edit_ls[q].append('WT')
                    extra_exact_ls[q].append('WT')
                read_phred_min_ls.append(min(read_quals))
                read_phred_median_ls.append(float(np.median(read_quals)))
                read_phred_mean_ls.append(float(np.mean(read_quals)))
                read_phred_max_ls.append(max(read_quals))
                signature_phred_min_ls.append(min(read_quals))
                signature_phred_median_ls.append(float(np.median(read_quals)))
                signature_phred_mean_ls.append(float(np.mean(read_quals)))
                signature_phred_max_ls.append(max(read_quals))
                continue
            
            # Phred quality summary for bases involved in edit (SNV or indel)
            signature_phred_min, signature_phred_median, signature_phred_mean, signature_phred_max, read_phred_min, read_phred_median, read_phred_mean, read_phred_max = _signature_phred_summary(
                signature=signature,
                alignment=alignment,
                read_quals=read_quals,
            )

            read_phred_min_ls.append(read_phred_min)
            read_phred_median_ls.append(read_phred_median)
            read_phred_mean_ls.append(read_phred_mean)
            read_phred_max_ls.append(read_phred_max)
            signature_phred_min_ls.append(signature_phred_min)
            signature_phred_median_ls.append(signature_phred_median)
            signature_phred_mean_ls.append(signature_phred_mean)
            signature_phred_max_ls.append(signature_phred_max)
            
            # Per-event Phred, so a threshold can drop 1 bad base instead of the whole read
            snv_quals, indel_quals = _signature_event_quals(signature=signature, alignment=alignment,
                                                            read_quals=read_quals)
            snv_quals_ls.append(snv_quals)
            indel_quals_ls.append(indel_quals)

            # Per-position difference profile: a bad sequencing cycle is invisible in the outcome
            # summary but stands out here as 1 column the whole run disagrees with the reference on.
            position_reads += 1
            for snv in signature.snvs:
                if 0 <= snv.pos < len(position_hits):
                    position_hits[snv.pos] += 1

            # Edit: exact match, else near match, else cut site outcome, else Not WT
            id, edit, exact = _classify_signature(
                signature=signature, lookup=signature_lookup, fastq_df_ref=fastq_df_ref, id_col=id_col,
                edit_col=edit_col, signature_col=signature_col, cut_sites=cut_sites, ref_seq=ref_seq,
                cut_window=cut_window, n_extra_nt=n_extra_nt)
            id_ls.append(id)
            edit_ls.append(edit)
            exact_ls.append(exact)

            # The same ladder again per threshold, on the SAME alignment with the events the
            # instrument is unsure of taken out; no read is re-aligned.
            for q in extra_phred:
                signature_q = _filter_signature_by_phred(signature=signature, snv_quals=snv_quals,
                                                         indel_quals=indel_quals, min_phred=q)
                if signature_q == signature:            # nothing dropped, so the outcome cannot change
                    id_q, edit_q, exact_q = id, edit, exact
                else:
                    id_q, edit_q, exact_q = _classify_signature(
                        signature=signature_q, lookup=signature_lookup, fastq_df_ref=fastq_df_ref,
                        id_col=id_col, edit_col=edit_col, signature_col=signature_col,
                        cut_sites=cut_sites, ref_seq=ref_seq, cut_window=cut_window, n_extra_nt=n_extra_nt)
                extra_id_ls[q].append(id_q)
                extra_edit_ls[q].append(edit_q)
                extra_exact_ls[q].append(exact_q)

        # The reads are through, so the totals are known & the last part block can go out
        if recount_pt is None:
            if len(signature_ls)>0:
                _flush()
            reads_processed = tally['processed']
            print(f"{fastq_name}:\t{reads_processed} reads\t=>\t{tally['regions']} reads;\t"
                  f"{tally['missing5']} missing motif5;\t{tally['missing3']} missing motif3;\t"
                  f"{tally['overlap53']} motif overlaps")
            stats.append((fastq_name,tally['reads'],reads_processed,tally['regions'],
                          tally['missing5'],tally['missing3'],tally['overlap53']))
            memories.append(memory_timer(task=f"{fastq_file} (region)"))

        # Create and save fastq_file dataframe w or w/o aligntments
        counting_cols = signature_counting_columns(id_col=id_col, extra_phred=extra_phred,
                                                   signature_col=signature_col, n_extra_nt=n_extra_nt)
        if recount_pt is None:
            # Write the 1 per-read file everything downstream reads, a block at a time
            signature_pt = _write_signature_streamed(out_dir=out_dir, fastq_name=fastq_name,
                                                     signature_suf=signature_suf)
        else: # Already written by the run that aligned it; counted here, not written again
            signature_pt = recount_pt

        # Only the columns the counts are worked out from come back off the disk
        df_fastq = _read_signature_columns(pt=signature_pt, columns=counting_cols)

        # The reads this run did not align never passed through the loop that counts the
        # per-position profile, so their Signatures are counted off the file instead.
        if recount_pt is None and position_profile and start_s>0:
            position_reads, position_hits = _position_profile_from(
                df_fastq=df_fastq, ref_seq=ref_seq, upto=start_s, align_dims=align_dims,
                position_reads=position_reads, position_hits=position_hits)
        memories.append(memory_timer(task=f"{fastq_name} (alignment/signature)"))

        # Per-position difference rate for this fastq file
        if position_profile and position_reads > 0:
            for pos in range(len(position_hits)):
                if position_hits[pos]:
                    position_profile_rows.append({
                        'fastq_file': fastq_file, 'position': pos, 'ref_base': ref_seq[pos],
                        'reads': position_reads, 'count': int(position_hits[pos]),
                        'percent': 100 * float(position_hits[pos]) / position_reads})

        # Add cut site outcome rows ('{edit} (ngRNA) indels' & '{edit} (ngRNA) non-indels')
        if len(cut_site_outcomes)>0:
            fastq_df_ref = pd.concat([fastq_df_ref, cut_site_df], ignore_index=True)

        # Now the pass is over, the read totals are known
        reads = tally['reads'] if recount_pt is None else reads
        fastq_df_ref['reads_total'] = [reads]*len(fastq_df_ref)
        fastq_df_ref['reads_processed'] = [reads_processed]*len(fastq_df_ref)
        if align_dims==(0,0):
            fastq_df_ref['align_dims'] = [(0,reads)]*len(fastq_df_ref)
        else:
            fastq_df_ref['align_dims'] = [(align_dims[0],align_dims[1])]*len(fastq_df_ref)

        # Remove None
        df_fastq.dropna(subset=[signature_col], inplace=True, ignore_index=True)

        # Calculate Phred+33 quality summary statistics by genotype ID
        phred_by_id = (
            df_fastq
            .groupby(id_col, dropna=False)
            .agg(
                Read_Phred_min_median=("Read_Phred_min", "median"),
                Read_Phred_mean_median=("Read_Phred_mean", "median"),
                Read_Phred_median_median=("Read_Phred_median", "median"),
                Read_Phred_max_median=("Read_Phred_max", "median"),
                Signature_Phred_min_median=("Signature_Phred_min", "median"),
                Signature_Phred_mean_median=("Signature_Phred_mean", "median"),
                Signature_Phred_median_median=("Signature_Phred_median", "median"),
                Signature_Phred_max_median=("Signature_Phred_max", "median"),
            )
            .reset_index()
        )

        # Merge ID counts with reference dataframe [ID column], calculate fraction, include phred stats & append to out dataframe
        fastq_df_ref_by_id = pd.merge(
            left=fastq_df_ref,
            right=df_fastq[id_col].value_counts().reset_index(), 
            on=id_col, 
            how='left')
        fastq_df_ref_by_id[edit_col] = [id if isinstance(edit, float) else edit for edit,id in t.zip_cols(
            df=fastq_df_ref_by_id, cols=[edit_col, id_col])]
        fastq_df_ref_by_id.fillna(value={'count': 0},inplace=True)
        fastq_df_ref_by_id = _count_fractions(fastq_df_ref_by=fastq_df_ref_by_id, fastq_name=fastq_name)
        fastq_df_ref_by_id = pd.merge(
            left=fastq_df_ref_by_id,
            right=phred_by_id,
            on=id_col,
            how="left",)
        fastq_df_ref_by_id['fastq_file'] = [fastq_file]*len(fastq_df_ref_by_id)
        out_df = pd.concat([out_df,fastq_df_ref_by_id], ignore_index=True)

        # Total Editing Outcomes
        fastq_df_ref_by_id_agg = _aggregate_edit_outcomes(fastq_df_ref_by=fastq_df_ref_by_id, id_col=id_col, edit_col=edit_col,
                                                          cut_site_outcomes=cut_site_outcomes, edit_row={'fastq_file': [fastq_file]})
        out_df2 = pd.concat([out_df2,fastq_df_ref_by_id_agg], ignore_index=True)

        # Save memory & clear for next use
        del fastq_df_ref_by_id
        del fastq_df_ref_by_id_agg

        # The same counts again per threshold, off the outcome columns already on df_fastq
        for q in extra_phred:
            id_col_q, edit_col_q = f'{id_col}_Q{q}', f'{edit_col}_Q{q}'
            phred_by_id_q = (
                df_fastq
                .groupby(id_col_q, dropna=False)
                .agg(
                    Read_Phred_min_median=("Read_Phred_min", "median"),
                    Read_Phred_mean_median=("Read_Phred_mean", "median"),
                    Read_Phred_median_median=("Read_Phred_median", "median"),
                    Read_Phred_max_median=("Read_Phred_max", "median"),
                    Signature_Phred_min_median=("Signature_Phred_min", "median"),
                    Signature_Phred_mean_median=("Signature_Phred_mean", "median"),
                    Signature_Phred_median_median=("Signature_Phred_median", "median"),
                    Signature_Phred_max_median=("Signature_Phred_max", "median"),
                )
                .reset_index()
                .rename(columns={id_col_q: id_col})
            )
            counts_q = df_fastq[id_col_q].value_counts().reset_index()
            counts_q.columns = [id_col, 'count']
            by_id_q = pd.merge(left=fastq_df_ref, right=counts_q, on=id_col, how='left')
            by_id_q[edit_col] = [id if isinstance(edit, float) else edit for edit, id in t.zip_cols(
                df=by_id_q, cols=[edit_col, id_col])]
            by_id_q.fillna(value={'count': 0}, inplace=True)
            by_id_q = _count_fractions(fastq_df_ref_by=by_id_q, fastq_name=fastq_name)
            by_id_q = pd.merge(left=by_id_q, right=phred_by_id_q, on=id_col, how='left')
            by_id_q['fastq_file'] = [fastq_file]*len(by_id_q)
            by_id_q['min_phred'] = q
            out_df_by_q[q] = pd.concat([out_df_by_q[q], by_id_q], ignore_index=True)

            by_id_q_agg = _aggregate_edit_outcomes(fastq_df_ref_by=by_id_q, id_col=id_col, edit_col=edit_col,
                                                   cut_site_outcomes=cut_site_outcomes,
                                                   edit_row={'fastq_file': [fastq_file]})
            by_id_q_agg['min_phred'] = q
            out_df2_by_q[q] = pd.concat([out_df2_by_q[q], by_id_q_agg], ignore_index=True)

            del by_id_q
            del by_id_q_agg

        # Merge Exact_match counts with reference dataframe [ID column], calculate fraction, & append to out dataframe
        if n_extra_nt>0:
            fastq_df_ref_by_exact = pd.merge(left=fastq_df_ref,right=df_fastq['Exact_match'].value_counts().reset_index(), left_on=id_col, right_on="Exact_match", how='left')
            fastq_df_ref_by_exact[edit_col] = [id if isinstance(edit, float) else edit for edit,id in t.zip_cols(df=fastq_df_ref_by_exact, cols=[edit_col, id_col])]
            fastq_df_ref_by_exact.fillna(value={'count': 0},inplace=True)
            fastq_df_ref_by_exact = _count_fractions(fastq_df_ref_by=fastq_df_ref_by_exact, fastq_name=fastq_name)
            fastq_df_ref_by_exact['fastq_file'] = [fastq_file]*len(fastq_df_ref_by_exact)
            out_df3 = pd.concat([out_df3,fastq_df_ref_by_exact], ignore_index=True)

            # Total Editing Outcomes minus extra nt differences
            fastq_df_ref_by_exact_agg = _aggregate_edit_outcomes(fastq_df_ref_by=fastq_df_ref_by_exact, id_col=id_col, edit_col=edit_col,
                                                                 cut_site_outcomes=cut_site_outcomes, edit_row={'fastq_file': [fastq_file]})
            out_df4 = pd.concat([out_df4,fastq_df_ref_by_exact_agg], ignore_index=True)

            # Save memory & clear for next use
            del fastq_df_ref_by_exact
            del fastq_df_ref_by_exact_agg

        # Save memory & clear for next use
        del df_fastq

        # Move the fastq file to the processed directory now that it has been fully used
        if recount_pt is None:
            # The read totals go to disk before the move, so a run killed after this point still
            # leaves behind what a later run needs to count this sample back.
            io.save(obj=pd.DataFrame(stats, columns=STATS_COLS),
                    file=os.path.join(out_dir,'.count_signature',STATS_PROGRESS))
            shutil.move(os.path.join(fastq_dir,fastq_file), os.path.join(processed_dir,fastq_file))
            print(f'Moved {fastq_file} to {processed_dir}')

    # Save, plot, and return
    part_dir = os.path.join(out_dir,'Signature',SIGNATURE_PART_DIR) # every fastq file got through
    if os.path.isdir(part_dir) and len(os.listdir(part_dir))==0:
        os.rmdir(part_dir)
    memories.append(memory_timer(task='count_signature()'))
    io.save(obj=pd.DataFrame(stats, columns=STATS_COLS),
            file=os.path.join(out_dir,'.count_signature', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_stats.csv'))
    io.save(obj=pd.DataFrame(memories, columns=['Task','Memory, MB','Time, s']),
            file=os.path.join(out_dir,'.count_signature', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_memories.csv'))
    if sh == True: io.combine(in_dir=os.path.join(out_dir,'.count_signature'), out_dir='./count_signature', out_file=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}.log', suffixes=['.csv'])
    
    io.save(obj=out_df, file=os.path.join(out_dir, out_file))
    io.save(obj=out_df2, file=os.path.join(out_dir, f"{'.'.join(out_file.split('.')[:-1])}_aggregate.{out_file.split('.')[-1]}"))

    # 1 pair of count files per threshold, beside the unfiltered pair
    out_stem, out_ext = '.'.join(out_file.split('.')[:-1]), out_file.split('.')[-1]
    for q in extra_phred:
        io.save(obj=out_df_by_q[q], file=os.path.join(out_dir, f"{out_stem}_Q{q}.{out_ext}"))
        io.save(obj=out_df2_by_q[q], file=os.path.join(out_dir, f"{out_stem}_Q{q}_aggregate.{out_ext}"))

    if position_profile and len(position_profile_rows) > 0:
        io.save(obj=pd.DataFrame(position_profile_rows),
                file=os.path.join(out_dir, '.count_signature',
                                  f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_position_profile.csv'))
    if plot_suf is not None: 
        stack(df=out_df,x='fastq_file',y='fraction',cols=edit_col,vertical=False,
            palette_or_cmap='tab20',repeats=math.ceil(len(out_df[edit_col].unique())/20),cutoff_group='fastq_file',cutoff_value=0,legend_bbox_to_anchor=(0,-.1),legend_ncol=8,
            figsize=(15,10), title='Edit Outcomes', file=os.path.join(out_dir, f"{'.'.join(out_file.split('.')[:-1])}{plot_suf}"), show=show, **plot_kwargs)
        stack(df=out_df2,x='fastq_file',y='fraction',cols=edit_col,vertical=False,
            palette_or_cmap='tab20',repeats=1,cutoff_group='fastq_file',cutoff_value=0,legend_bbox_to_anchor=(0,-.1),legend_ncol=3,
            figsize=(15,10), title='Edit Outcomes', file=os.path.join(out_dir, f"{'.'.join(out_file.split('.')[:-1])}_aggregate{plot_suf}"), show=show, **plot_kwargs)
    
    if n_extra_nt>0:
        io.save(obj=out_df3, file=os.path.join(out_dir, f"{'.'.join(out_file.split('.')[:-1])}_wo_{n_extra_nt}_extra_nt.{out_file.split('.')[-1]}"))
        io.save(obj=out_df4, file=os.path.join(out_dir, f"{'.'.join(out_file.split('.')[:-1])}_wo_{n_extra_nt}_extra_nt_aggregate.{out_file.split('.')[-1]}"))
        if plot_suf is not None: 
            stack(df=out_df3,x='fastq_file',y='fraction',cols=edit_col,vertical=False,
                palette_or_cmap='tab20',repeats=math.ceil(len(out_df3[edit_col].unique())/20),cutoff_group='fastq_file',cutoff_value=0,legend_bbox_to_anchor=(0,-.1),legend_ncol=8,
                figsize=(15,10), title='Edit Outcomes', file=os.path.join(out_dir, f"{'.'.join(out_file.split('.')[:-1])}_wo_{n_extra_nt}_extra_nt{plot_suf}"), show=show, **plot_kwargs)
            stack(df=out_df4,x='fastq_file',y='fraction',cols=edit_col,vertical=False,
                palette_or_cmap='tab20',repeats=1,cutoff_group='fastq_file',cutoff_value=0,legend_bbox_to_anchor=(0,-.1),legend_ncol=3,
                figsize=(15,10), title='Edit Outcomes', file=os.path.join(out_dir, f"{'.'.join(out_file.split('.')[:-1])}_wo_{n_extra_nt}_extra_nt_aggregate{plot_suf}"), show=show, **plot_kwargs)

    if return_df: return out_df

def count_signatures_dir(df_ref: pd.DataFrame | str, signature_col: str, id_col: str, edit_col: str,
                    signature_dir: dict[str, pd.DataFrame] | str, out_dir: str, out_file: str,
                    recursive: bool=False, signature_folder: str='Signature',
                    n_extra_nt: int=0, fastq_col: str=None, meta: pd.DataFrame | str=None,
                    stats: pd.DataFrame | str=None, fastq_suf: str='.fastq.gz', align_dims: tuple=(0,0),
                    min_phred: tuple | list | int = (0, 10, 20, 30),
                    return_df: bool=False, literal_eval: bool=True, plot_suf: str=None, show: bool=False,
                    sh: bool=False, **plot_kwargs) -> pd.DataFrame:
    '''
    count_signatures_dir(): count signatures from previously-generated signature dataframes; plot and return fastq signatures dataframe

    Note: skips fastq processing & alignments performed by count_signatures() by loading the per-fastq signature
          dataframes that it saved to the 'Signature' directory; recomputes the count_signatures and
          count_signatures_aggregate outputs by merging the counts with the annotated reference library.
          The signature -> genotype ID assignment (including near-matching) is not redone here; it is read from
          the 'ID' & 'Exact_match' columns assigned by count_signatures().

    Parameters:
    df_ref (dataframe | str): annotated reference library dataframe (or file path)
    signature_col (str): signature column name in the annotated reference library
    id_col (str): id column name in the annotated reference library
    edit_col (str): edit column name in the annotated reference library
    signature_dir (dict | str): dictionary of signature dataframes (or directory with the signature
                                files -- .parquet, .csv or .csv.gz, whichever count_signatures() wrote)
    out_dir (str): directory for output files
    out_file (str): output filename

    min_phred (tuple | list | int, optional): Phred+33 thresholds to recount at (Default: (0, 10, 20, 30)).
                                              Read from the '{id_col}_Q{threshold}' columns count_signatures()
                                              wrote; a threshold with no such column is skipped with a warning,
                                              which is what happens with a 'Signature' directory from an older run.

    recursive (bool, optional): search 'signature_dir' recursively for 'signature_folder' directories & combine them
                                into a single output; adds a 'signature_folder' column identifying the source
                                directory of each row (Default: False => 'signature_dir' holds the .csv files)
    signature_folder (str, optional): signature directory name written by count_signatures() (Default: 'Signature')
    n_extra_nt (int, optional): number of extra nucleotide differences that were allowed for Signature match by
                                count_signatures(); >0 additionally writes the 'Exact_match' outputs (Default: 0)
    fastq_col (str, optional): fastq column name in the annotated reference library (Default: None => every pegRNA in the
                               reference library is used for every fastq file). If provided, each fastq file only uses the
                               pegRNAs whose '{fastq_col}' matches it. The '{edit} indels' & '{edit} non-indels' cut site
                               outcomes (& the '{edit} ngRNA ...' nick site outcomes) assigned by count_signatures() are
                               counted whenever they appear in the signature dataframes, with or without fastq_col.
    meta (dataframe | str, optional): meta dataframe (or file path) must have 'fastq_file' column (Default: None)
    stats (dataframe | str, optional): count_signatures() stats dataframe, file path, or (with recursive=True) a
                                       directory searched for '*_stats.csv'; needs 'file', 'reads_total', &
                                       'reads_processed' columns (Default: None => inferred from signature dataframes)
    fastq_suf (str, optional): fastq file suffix appended to the signature dataframe keys to recover 'fastq_file' (Default: '.fastq.gz')
    align_dims (tuple, optional): (start_i, end_i) alignments per fastq file used by count_signatures() (Default: (0,0))
    return_df (bool, optional): return dataframe (Default: False)
    literal_eval (bool, optional): convert string representations (Default: True)
    plot_suf (str, optional): plot type suffix with '.' (Default: None => no plots, '.all' => .png, .pdf, & .svg)
    show (bool, optional): show plots (Default: False)
    sh (bool, optional): combine output log files into a single file in working directory (Default: False)

    **plot_kwargs (optional): plot keyword arguments
    '''
    # Initialize timer
    memory_timer(reset=True)

    # Get dataframe from file path if needed
    if type(df_ref)==str:
        df_ref = io.get(df_ref,literal_eval=literal_eval)

    # Check dataframe for alignment, id, & fastq columns
    if signature_col not in df_ref.columns.tolist():
        raise Exception(f'Missing signature column: {signature_col}')
    if id_col not in df_ref.columns.tolist():
        raise Exception(f'Missing id column: {id_col}')
    if edit_col not in df_ref.columns.tolist():
        raise Exception(f'Missing edit column: {edit_col}')
    if fastq_col is not None:
        if fastq_col not in df_ref.columns.tolist():
            raise Exception(f'Missing fastq column: {fastq_col}')

    # Get signature dataframes from dictionary or directory path as (fastq_name, signature_folder, dataframe) records
    signature_records = []
    if isinstance(signature_dir, dict):
        signature_records = [(fastq_name, None, df_signature) for fastq_name,df_signature in signature_dir.items()]
    elif type(signature_dir)==str:
        if recursive==True: # Search signature_dir recursively for signature_folder directories
            found_dirs = _natural_sorted_paths(list(_iter_signature_dirs(root=signature_dir, signature_folder=signature_folder)),
                                               key_root=signature_dir)
            if len(found_dirs)==0:
                raise ValueError(f"No '{signature_folder}' directories found in {signature_dir}")
            print(f"Found {len(found_dirs)} '{signature_folder}' directories:\n" + '\n'.join(found_dirs))
        else: # signature_dir holds the signature files themselves
            found_dirs = [signature_dir]

        for found_dir in found_dirs:
            found_label = os.path.relpath(found_dir, start=signature_dir)
            if found_label=='.':
                found_label = None
            # Whatever format the run was written in: .parquet by default, .csv from an older run
            # or from -hr, .csv.gz where pyarrow was missing. A directory holding more than one is
            # read whole rather than silently dropping the files that do not match a fixed suffix.
            signature_records.extend([(signature_name(pt), found_label, io.get(pt=pt))
                                      for pt in signature_files(found_dir)])
    else:
        raise ValueError(f"signature_dir needs to be a directory path or dictionary of dataframes; got {type(signature_dir)}")
    if len(signature_records)==0:
        raise ValueError(f"No signature dataframes found: {signature_dir}")

    # Sort records & warn about fastq names found in more than one signature_folder directory
    signature_records = sorted(signature_records,
                               key=lambda record: t.natural_key(os.path.join(record[1],record[0]) if record[1] else record[0]))
    duplicate_names = [fastq_name for fastq_name,cts in Counter([record[0] for record in signature_records]).items() if cts>1]
    if len(duplicate_names)>0:
        print(f"Warning: {len(duplicate_names)} fastq name(s) were found in more than one '{signature_folder}' directory; "
              f"their rows share a 'fastq_file' value & are only distinguished by the 'signature_folder' column.\n"
              f"Duplicates: {', '.join(duplicate_names)}")

    # Check whether count_signatures() assigned cut site outcomes (& ngRNA nick site outcomes) to include their rows
    cut_site_ids = {str(id)
                    for _,_,df_signature in signature_records
                    for col in [id_col, 'Exact_match'] if col in df_signature.columns.tolist()
                    for id in df_signature[col].dropna().unique()
                    if str(id).endswith((' indels', ' non-indels'))}
    cut_site_search = len(cut_site_ids)>0
    ngRNA = any(id.endswith((' ngRNA indels', ' ngRNA non-indels')) for id in cut_site_ids)

    # Get meta dataframe from file path if needed & check for 'fastq_file' column
    if meta is not None:
        if type(meta)==str:
            meta = io.get(pt=meta)
        if id_col in list(meta.columns):
            meta = meta.drop(columns=[id_col])
        if 'fastq_file' not in list(meta.columns):
            print(f"Warning: Did not merge with meta.\nmeta needs 'fastq_file' column.\nDetected columns: {list(meta.columns)}")
            meta = None

    # Get stats dataframe from file (or directory) path if needed & check for 'file' column
    if stats is not None:
        if type(stats)==str:
            if os.path.isdir(stats): # Search directory recursively for stats files & combine them
                stats_files = _natural_sorted_paths([os.path.join(dirpath,fn) for dirpath,_,filenames in os.walk(stats)
                                                     for fn in filenames if fn.endswith('_stats.csv')], key_root=stats)
                if len(stats_files)==0:
                    raise ValueError(f"No '*_stats.csv' files found in {stats}")
                print(f"Found {len(stats_files)} stats files:\n" + '\n'.join(stats_files))
                stats = pd.concat([io.get(pt=stats_file) for stats_file in stats_files],
                                  ignore_index=True).drop_duplicates(ignore_index=True)
            else:
                stats = io.get(pt=stats)
        if 'file' not in list(stats.columns):
            print(f"Warning: Did not obtain reads_total & reads_processed from stats.\nstats needs 'file' column.\nDetected columns: {list(stats.columns)}")
            stats = None

    # Check if align_dims is a tuple of length 2 with start_i greater than end_i
    if align_dims is None:
        align_dims=(0,0)
    elif not isinstance(align_dims, tuple) or len(align_dims) != 2:
        raise ValueError(f"align_dims={align_dims} was not a tuple of length 2")
    else:
        if align_dims[0]<0 or align_dims[1]<0:
            raise ValueError(f"align_dims={align_dims} needs to be greater than 0")
        if align_dims[1]<align_dims[0]:
            raise ValueError(f"align_dims={align_dims} needs to be in the form (start_i, end_i)")

    # Memory reporting
    memories = []

    # Phred+33 quality summary statistics columns saved by count_signatures()
    phred_cols = ['Read_Phred_min','Read_Phred_median','Read_Phred_mean','Read_Phred_max',
                  'Signature_Phred_min','Signature_Phred_median','Signature_Phred_mean','Signature_Phred_max']

    # Create output dataframe with counts and fraction from signature dataframes and reference dataframe
    # Phred thresholds: 0 (unfiltered) is always counted & keeps the original filenames.
    min_phred_ls = sorted({int(q) for q in ([min_phred] if isinstance(min_phred, (int, float)) else min_phred)} | {0})
    extra_phred = [q for q in min_phred_ls if q > 0]
    out_df_by_q = {q: pd.DataFrame() for q in extra_phred}
    out_df2_by_q = {q: pd.DataFrame() for q in extra_phred}
    missing_phred_cols = set()

    out_df = pd.DataFrame() # Individual edits
    out_df2 = pd.DataFrame() # Aggregate edits
    if n_extra_nt>0:
        out_df3 = pd.DataFrame() # Individual edits minus extra nt differences
        out_df4 = pd.DataFrame() # Aggregate edits minus extra nt differences
    for fastq_name, found_label, df_signature in signature_records: # Iterate through signature dataframes

        print(f"Processing {os.path.join(found_label,fastq_name) if found_label else fastq_name}...")
        df_fastq = df_signature.copy()
        fastq_file = f"{fastq_name}{fastq_suf}" if fastq_suf else fastq_name

        # Check signature dataframe for signature, id, & edit columns
        if signature_col in df_fastq.columns.tolist():
            fastq_signature_col = signature_col
        elif 'Signature' in df_fastq.columns.tolist(): # count_signatures() always saves 'Signature'
            fastq_signature_col = 'Signature'
        else:
            raise Exception(f'Missing signature column in {fastq_name}: {signature_col}')
        if id_col not in df_fastq.columns.tolist():
            raise Exception(f'Missing id column in {fastq_name}: {id_col}')
        if edit_col not in df_fastq.columns.tolist():
            raise Exception(f'Missing edit column in {fastq_name}: {edit_col}')

        # Get # of reads from stats (if provided) or the signature dataframe
        reads_processed = len(df_fastq)
        reads = reads_processed
        if stats is not None:
            fastq_stats = stats[stats['file'].isin([fastq_name,fastq_file])].reset_index(drop=True)
            if len(fastq_stats)>0:
                if 'reads_total' in fastq_stats.columns.tolist():
                    reads = int(fastq_stats.iloc[0]['reads_total'])
                if 'reads_processed' in fastq_stats.columns.tolist():
                    reads_processed = int(fastq_stats.iloc[0]['reads_processed'])
            else:
                print(f"Warning: {fastq_name} not found in stats; inferred reads from the signature dataframe.")

        if fastq_col is not None:
            fastq_df_ref = df_ref[df_ref[fastq_col]==fastq_file].reset_index(drop=True) # Isolate fastq reference library info (if needed)
        else:
            fastq_df_ref = df_ref.copy()

        # Append # of reads & alignment range to fastq_df_ref
        previous_cols = list(fastq_df_ref.columns) # remove previous columns when duplicating metadata for WT & Not WT
        fastq_df_ref['reads_total']= [reads]*len(fastq_df_ref)
        fastq_df_ref['reads_processed']= [reads_processed]*len(fastq_df_ref)
        if align_dims==(0,0):
            fastq_df_ref['align_dims']= [(0,reads)]*len(fastq_df_ref)
        else:
            fastq_df_ref['align_dims']= [(align_dims[0],align_dims[1])] * len(fastq_df_ref)

        # Append metadata...
        fastq_df_ref['fastq_file'] = [fastq_file]*len(fastq_df_ref)
        if found_label is not None: # ...including the source signature directory when searched recursively
            fastq_df_ref['signature_folder'] = [found_label]*len(fastq_df_ref)

        if meta is not None: # ...and merge with meta on 'fastq_file' column
            fastq_df_ref = pd.merge(left=fastq_df_ref,right=meta,on='fastq_file',how='left')

        # Add WT & Not WT
        Not_WT_WT_df = pd.concat([fastq_df_ref.iloc[0:1][[col for col in fastq_df_ref.columns if col not in previous_cols]]]*2, ignore_index=True)
        Not_WT_WT_df[id_col] = ['Not WT', 'WT']
        Not_WT_WT_df[edit_col] = ['Not WT', 'WT']

        # Add cut site outcome rows ('{edit} (ngRNA) indels' & '{edit} (ngRNA) non-indels') assigned by count_signatures()
        cut_site_outcomes = {}
        if cut_site_search and len(fastq_df_ref)>0:
            cut_site_df, cut_site_outcomes = _cut_site_rows(fastq_df_ref=fastq_df_ref, id_col=id_col, edit_col=edit_col, 
                                                            previous_cols=previous_cols, ngRNA=ngRNA)
            fastq_df_ref = pd.concat([fastq_df_ref, Not_WT_WT_df, cut_site_df], ignore_index=True)
        else:
            fastq_df_ref = pd.concat([fastq_df_ref, Not_WT_WT_df], ignore_index=True)

        # Remove None
        df_fastq.dropna(subset=[fastq_signature_col], inplace=True, ignore_index=True)

        # Calculate Phred+33 quality summary statistics by genotype ID
        phred_aggs = {f"{col}_median": (col,'median') for col in phred_cols if col in df_fastq.columns.tolist()}
        if len(phred_aggs)>0:
            phred_by_id = (
                df_fastq
                .groupby(id_col, dropna=False)
                .agg(**phred_aggs)
                .reset_index()
            )
        else:
            print(f"Warning: {fastq_name} is missing Phred+33 quality columns; skipped quality summary statistics.")
            phred_by_id = None

        # Merge ID counts with reference dataframe [ID column], calculate fraction, include phred stats & append to out dataframe
        fastq_df_ref_by_id = pd.merge(
            left=fastq_df_ref,
            right=df_fastq[id_col].value_counts().reset_index(),
            on=id_col,
            how='left')
        fastq_df_ref_by_id[edit_col] = [id if isinstance(edit, float) else edit for edit,id in t.zip_cols(
            df=fastq_df_ref_by_id, cols=[edit_col, id_col])]
        fastq_df_ref_by_id.fillna(value={'count': 0},inplace=True)
        fastq_df_ref_by_id = _count_fractions(fastq_df_ref_by=fastq_df_ref_by_id, fastq_name=fastq_name)
        if phred_by_id is not None:
            fastq_df_ref_by_id = pd.merge(
                left=fastq_df_ref_by_id,
                right=phred_by_id,
                on=id_col,
                how="left",)
        fastq_df_ref_by_id['fastq_file'] = [fastq_file]*len(fastq_df_ref_by_id)
        out_df = pd.concat([out_df,fastq_df_ref_by_id], ignore_index=True)

        # Total Editing Outcomes
        edit_row = {'fastq_file': [fastq_file]}
        if found_label is not None:
            edit_row['signature_folder'] = [found_label]
        fastq_df_ref_by_id_agg = _aggregate_edit_outcomes(fastq_df_ref_by=fastq_df_ref_by_id, id_col=id_col, edit_col=edit_col,
                                                          cut_site_outcomes=cut_site_outcomes, edit_row=edit_row)
        out_df2 = pd.concat([out_df2,fastq_df_ref_by_id_agg], ignore_index=True)

        # Save memory & clear for next use
        del fastq_df_ref_by_id
        del fastq_df_ref_by_id_agg

        # The same counts again per threshold, off the columns count_signatures() already wrote
        for q in extra_phred:
            id_col_q = f'{id_col}_Q{q}'
            if id_col_q not in df_fastq.columns.tolist():
                missing_phred_cols.add(q)
                continue
            counts_q = df_fastq[id_col_q].value_counts().reset_index()
            counts_q.columns = [id_col, 'count']
            by_id_q = pd.merge(left=fastq_df_ref, right=counts_q, on=id_col, how='left')
            by_id_q[edit_col] = [id if isinstance(edit, float) else edit for edit, id in t.zip_cols(
                df=by_id_q, cols=[edit_col, id_col])]
            by_id_q.fillna(value={'count': 0}, inplace=True)
            by_id_q = _count_fractions(fastq_df_ref_by=by_id_q, fastq_name=fastq_name)
            by_id_q['fastq_file'] = [fastq_file]*len(by_id_q)
            by_id_q['min_phred'] = q
            out_df_by_q[q] = pd.concat([out_df_by_q[q], by_id_q], ignore_index=True)

            edit_row_q = {'fastq_file': [fastq_file]}
            if found_label is not None:
                edit_row_q['signature_folder'] = [found_label]
            by_id_q_agg = _aggregate_edit_outcomes(fastq_df_ref_by=by_id_q, id_col=id_col, edit_col=edit_col,
                                                   cut_site_outcomes=cut_site_outcomes, edit_row=edit_row_q)
            by_id_q_agg['min_phred'] = q
            out_df2_by_q[q] = pd.concat([out_df2_by_q[q], by_id_q_agg], ignore_index=True)

            del by_id_q
            del by_id_q_agg

        # Merge Exact_match counts with reference dataframe [ID column], calculate fraction, & append to out dataframe
        if n_extra_nt>0:
            if 'Exact_match' not in df_fastq.columns.tolist():
                raise Exception(f"Missing Exact_match column in {fastq_name}; required when n_extra_nt>0")
            fastq_df_ref_by_exact = pd.merge(left=fastq_df_ref,right=df_fastq['Exact_match'].value_counts().reset_index(), left_on=id_col, right_on="Exact_match", how='left')
            fastq_df_ref_by_exact[edit_col] = [id if isinstance(edit, float) else edit for edit,id in t.zip_cols(df=fastq_df_ref_by_exact, cols=[edit_col, id_col])]
            fastq_df_ref_by_exact.fillna(value={'count': 0},inplace=True)
            fastq_df_ref_by_exact = _count_fractions(fastq_df_ref_by=fastq_df_ref_by_exact, fastq_name=fastq_name)
            fastq_df_ref_by_exact['fastq_file'] = [fastq_file]*len(fastq_df_ref_by_exact)
            out_df3 = pd.concat([out_df3,fastq_df_ref_by_exact], ignore_index=True)

            # Total Editing Outcomes minus extra nt differences
            edit_row = {'fastq_file': [fastq_file]}
            if found_label is not None:
                edit_row['signature_folder'] = [found_label]
            fastq_df_ref_by_exact_agg = _aggregate_edit_outcomes(fastq_df_ref_by=fastq_df_ref_by_exact, id_col=id_col, edit_col=edit_col,
                                                                 cut_site_outcomes=cut_site_outcomes, edit_row=edit_row)
            out_df4 = pd.concat([out_df4,fastq_df_ref_by_exact_agg], ignore_index=True)

            # Save memory & clear for next use
            del fastq_df_ref_by_exact
            del fastq_df_ref_by_exact_agg

        # Save memory & clear for next use
        memories.append(memory_timer(task=f"{os.path.join(found_label,fastq_name) if found_label else fastq_name} (count)"))
        del df_fastq

    # Save, plot, and return
    memories.append(memory_timer(task='count_signatures_dir()'))
    io.save(obj=pd.DataFrame(memories, columns=['Task','Memory, MB','Time, s']),
            file=os.path.join(out_dir,'.count_signatures_dir', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_memories.csv'))
    if sh == True: io.combine(in_dir=os.path.join(out_dir,'.count_signatures_dir'), out_dir='./count_signatures_dir', out_file=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}.log', suffixes=['.csv'])

    if missing_phred_cols:
        print(f"Warning: no '{id_col}_Q#' columns for Phred threshold(s) {sorted(missing_phred_cols)}; "
              f"those counts were skipped. Rerun count_signatures() to write them.")

    out_stem, out_ext = '.'.join(out_file.split('.')[:-1]), out_file.split('.')[-1]
    for q in extra_phred:
        if len(out_df_by_q[q]) == 0:
            continue
        io.save(obj=out_df_by_q[q], file=os.path.join(out_dir, f"{out_stem}_Q{q}.{out_ext}"))
        io.save(obj=out_df2_by_q[q], file=os.path.join(out_dir, f"{out_stem}_Q{q}_aggregate.{out_ext}"))

    io.save(obj=out_df, file=os.path.join(out_dir, out_file))
    io.save(obj=out_df2, file=os.path.join(out_dir, f"{'.'.join(out_file.split('.')[:-1])}_aggregate.{out_file.split('.')[-1]}"))
    if plot_suf is not None:
        stack(df=out_df,x='fastq_file',y='fraction',cols=edit_col,vertical=False,
            palette_or_cmap='tab20',repeats=math.ceil(len(out_df[edit_col].unique())/20),cutoff_group='fastq_file',cutoff_value=0,legend_bbox_to_anchor=(0,-.1),legend_ncol=8,
            figsize=(15,10), title='Edit Outcomes', file=os.path.join(out_dir, f"{'.'.join(out_file.split('.')[:-1])}{plot_suf}"), show=show, **plot_kwargs)
        stack(df=out_df2,x='fastq_file',y='fraction',cols=edit_col,vertical=False,
            palette_or_cmap='tab20',repeats=1,cutoff_group='fastq_file',cutoff_value=0,legend_bbox_to_anchor=(0,-.1),legend_ncol=3,
            figsize=(15,10), title='Edit Outcomes', file=os.path.join(out_dir, f"{'.'.join(out_file.split('.')[:-1])}_aggregate{plot_suf}"), show=show, **plot_kwargs)

    if n_extra_nt>0:
        io.save(obj=out_df3, file=os.path.join(out_dir, f"{'.'.join(out_file.split('.')[:-1])}_wo_{n_extra_nt}_extra_nt.{out_file.split('.')[-1]}"))
        io.save(obj=out_df4, file=os.path.join(out_dir, f"{'.'.join(out_file.split('.')[:-1])}_wo_{n_extra_nt}_extra_nt_aggregate.{out_file.split('.')[-1]}"))
        if plot_suf is not None:
            stack(df=out_df3,x='fastq_file',y='fraction',cols=edit_col,vertical=False,
                palette_or_cmap='tab20',repeats=math.ceil(len(out_df3[edit_col].unique())/20),cutoff_group='fastq_file',cutoff_value=0,legend_bbox_to_anchor=(0,-.1),legend_ncol=8,
                figsize=(15,10), title='Edit Outcomes', file=os.path.join(out_dir, f"{'.'.join(out_file.split('.')[:-1])}_wo_{n_extra_nt}_extra_nt{plot_suf}"), show=show, **plot_kwargs)
            stack(df=out_df4,x='fastq_file',y='fraction',cols=edit_col,vertical=False,
                palette_or_cmap='tab20',repeats=1,cutoff_group='fastq_file',cutoff_value=0,legend_bbox_to_anchor=(0,-.1),legend_ncol=3,
                figsize=(15,10), title='Edit Outcomes', file=os.path.join(out_dir, f"{'.'.join(out_file.split('.')[:-1])}_wo_{n_extra_nt}_extra_nt_aggregate{plot_suf}"), show=show, **plot_kwargs)

    if return_df: return out_df

def signatures_per_sample(df_counts: pd.DataFrame | str, df_ref: pd.DataFrame | str, intended: str,
                    intended_map: dict=None, signature_col: str='Signature', id_col: str='ID',
                    sample_col: str='fastq_file', percent_col: str='percent', keys: list=None,
                    wt: str='WT', not_wt: str='Not WT', literal_eval: bool=False, show: bool=True) -> pd.DataFrame:
    '''
    signatures_per_sample(): reduce a count_signatures() table to 1 row per sample, read out of the signature of the pegRNA that sample was given

    Parameters:
    df_counts (dataframe | str): count_signatures() or count_signatures_dir() output (or file path),
                                 which holds 1 row per sample per library member
    df_ref (dataframe | str): annotated reference library dataframe (or file path)
    intended (str): column in df_counts naming the library member each sample was given; a sample
                    with nothing there is read as a control (see Note)
    intended_map (dict, optional): mapping applied to the 'intended' column to reach a library id,
                                   for a column that names the pegRNA in the experiment's own terms
                                   (i.e., {'e1': 'FOXA1.377'}; Default: None => it already holds ids)
    signature_col (str, optional): signature column name in the reference library (Default: 'Signature')
    id_col (str, optional): id column name in the reference library (Default: 'ID')
    sample_col (str, optional): sample column name in df_counts (Default: 'fastq_file')
    percent_col (str, optional): read percentage column name in df_counts (Default: 'percent')
    keys (list, optional): df_counts columns carried onto the sample row (Default: None => every
                           column holding 1 value for the whole sample, which is the metadata & the
                           read counts but not the per library member rows)
    wt (str, optional): id of the unedited rows (Default: 'WT')
    not_wt (str, optional): id of the edited-but-unassigned rows (Default: 'Not WT')
    literal_eval (bool, optional): convert string representations when reading a file path (Default: False)
    show (bool, optional): print the shared signatures & the sample count (Default: True)

    Returns 1 row per sample, carrying `keys` plus:
        'Intended {id_col}' & 'Signature class': the library member the sample was given, & the one
            its reads are counted under, which differ when they share a Signature
        'Precise edit %': reads carrying that class' signature
        'Cut site indels %', 'Cut site non-indels %' & their sum 'Cut site outcomes %': the cut site
            outcomes count_signatures() assigned to that class
        'Edited %': 'Precise edit %' plus 'Cut site outcomes %'
        '{wt} %', '{not_wt} %' & 'Any library edit %': the unedited, the edited but unassigned, & every
            library member's reads together
        'Metric basis': which of the two readings the row holds (see Note)

    Dependencies: pandas & io

    Note: 2 pegRNAs that install the same edit share a Signature, & count_signatures() counts those
    reads once, under the first library member carrying it. Reading a sample's editing off its own id
    would report 0 for the later one, so every sample is read off its 'Signature class' instead.

    Note: a sample with no intended pegRNA has no signature to read, so its row holds the background
    instead: 'Precise edit %' takes 'Any library edit %', which is the floor that index hopping &
    contamination put under every sample, & its cut site outcomes are 0. 'Metric basis' says so, since
    the 2 readings do not mean the same thing & should not be averaged together unlabeled.
    '''
    # Get dataframes from file paths if needed
    df_counts = io.get(pt=df_counts, literal_eval=literal_eval) if isinstance(df_counts, str) else df_counts.copy()
    df_ref = io.get(pt=df_ref, literal_eval=literal_eval) if isinstance(df_ref, str) else df_ref.copy()

    for col, name in ((sample_col, 'sample_col'), (id_col, 'id_col'),
                      (percent_col, 'percent_col'), (intended, 'intended')):
        if col not in df_counts.columns.tolist():
            raise Exception(f'Missing {name} column in df_counts: {col}')
    for col, name in ((signature_col, 'signature_col'), (id_col, 'id_col')):
        if col not in df_ref.columns.tolist():
            raise Exception(f'Missing {name} column in df_ref: {col}')

    # The library member a Signature's reads are counted under, which is the first one carrying it
    first_of_signature = df_ref.groupby(signature_col, sort=False)[id_col].first().to_dict()
    id_to_class = {id: first_of_signature[signature]
                   for id, signature in zip(df_ref[id_col], df_ref[signature_col])}
    shared = {id: cls for id, cls in id_to_class.items() if id != cls}
    if show and len(shared) > 0:
        print(f'{len(shared)} library member(s) share a Signature with an earlier one & are read out '
              f'of its class: {shared}')

    # 1 row per sample, carrying what holds a single value for the whole sample
    samples = df_counts.drop_duplicates(sample_col).reset_index(drop=True)
    intended_ids = samples[intended].map(intended_map) if intended_map is not None else samples[intended]
    if keys is None:
        single = df_counts.groupby(sample_col).agg(lambda values: values.astype(str).nunique(dropna=False) == 1)
        keys = [col for col in single.columns if bool(single[col].all())]
        keys = [sample_col] + [col for col in keys if col != sample_col]
    else:
        unknown_keys = [col for col in keys if col not in df_counts.columns.tolist()]
        if unknown_keys:
            raise Exception(f'Missing keys column(s) in df_counts: {unknown_keys}')
    samples = samples[keys].copy()

    samples[f'Intended {id_col}'] = intended_ids.values
    unknown = sorted({id for id in samples[f'Intended {id_col}'].dropna().unique() if id not in id_to_class})
    if unknown:
        raise Exception(f'Intended {id_col}(s) not in df_ref: {unknown}')
    samples['Signature class'] = samples[f'Intended {id_col}'].map(id_to_class)

    percent = df_counts.set_index([sample_col, id_col])[percent_col]
    duplicated = percent.index.duplicated()
    if duplicated.any(): # i.e., 1 sample counted under 2 signature folders; they are not 1 sample
        if show:
            print(f'Warning: {int(duplicated.sum())} duplicate ({sample_col}, {id_col}) row(s); the first of each is used.')
        percent = percent[~duplicated]
    library = df_ref[id_col].tolist()

    def _percent(sample, id) -> float:
        '''Read % for 1 sample & library member, or 0 where it was not counted at all.'''
        value = percent.get((sample, id))
        return 0.0 if value is None else float(value)

    def _class_percent(row, suffix: str='') -> float:
        '''Read % for the class this sample's pegRNA is counted under (+ a cut site outcome suffix).'''
        cls = row['Signature class']
        if pd.isna(cls):
            return float('nan')
        return _percent(row[sample_col], f'{cls}{suffix}')

    samples['Precise edit %'] = samples.apply(_class_percent, axis=1)
    samples['Cut site indels %'] = samples.apply(_class_percent, suffix=' indels', axis=1)
    samples['Cut site non-indels %'] = samples.apply(_class_percent, suffix=' non-indels', axis=1)
    samples[f'{wt} %'] = [_percent(sample, wt) for sample in samples[sample_col]]
    samples[f'{not_wt} %'] = [_percent(sample, not_wt) for sample in samples[sample_col]]
    samples['Any library edit %'] = [sum(_percent(sample, id) for id in library)
                                     for sample in samples[sample_col]]

    # A sample with no pegRNA has no signature to read, so it reads the background instead
    controls = samples[f'Intended {id_col}'].isna()
    samples['Metric basis'] = 'intended pegRNA signature'
    samples.loc[controls, 'Metric basis'] = 'background (any library edit)'
    samples.loc[controls, 'Precise edit %'] = samples.loc[controls, 'Any library edit %']
    samples.loc[controls, ['Cut site indels %', 'Cut site non-indels %']] = 0.0

    samples['Cut site outcomes %'] = samples['Cut site indels %'] + samples['Cut site non-indels %']
    samples['Edited %'] = samples['Precise edit %'] + samples['Cut site outcomes %']

    if show:
        print(f'{len(samples)} sample(s); {int(controls.sum())} read as background')
    return samples

# Quantify edit outcomes
def trim_filter(record, qall:int, qavg:int, qtrim:int, qmask:int, alls:int,
                avgs:int, trims:int, masks:int) -> tuple:
    '''
    trim_filter(): trim and filter fastq sequence based on quality scores
    
    Parameters:
    record: Bio.SeqIO fastq record
    qall (int): phred quality score threshold for all bases for a read to not be discarded
    qtrim (int): phred quality score threshold for trimming reads on both ends
    qavg (int): average phred quality score threshold for a read to not be discarded
    qmask (int): phred quality score threshold for base to not be masked to N
    alls (int): count of records that were dropped due to qall threshold
    avgs (int): count of records that were dropped due to qavg threshold
    trims (int): count of records that were trimmed due to qtrim threshold
    masks (int): count of records that had bases masked due to qmask threshold
    
    Dependencies: Bio.SeqIO, gzip, os, pandas, & Bio.Seq.Seq
    '''
    if all(score >= qall for score in record.letter_annotations['phred_quality']): # All threshold
        if np.mean(record.letter_annotations['phred_quality']) >= qavg: # Avg threshold
            
            quality_scores = record.letter_annotations['phred_quality'] # Set 5' & 3' trim indexes to the start and end
            trim_5 = 0 
            trim_3 = len(quality_scores)
            sequence = record.seq
            
            if qtrim!=0: # Save compute time if trim is not desired
                for i in range(len(quality_scores)): # Find 5' trim
                    if quality_scores[i] >= qtrim: break
                    trim_5 = i + 1
                for i in reversed(range(len(quality_scores))): # Find 3' trim
                    if quality_scores[i] >= qtrim: break
                    trim_3 = i
                if (trim_5!=0)|(trim_3!=len(quality_scores)): trims += 1 # Trimmed read

            sequence = sequence[trim_5:trim_3] # Trim the sequence and quality scores
            quality_scores = quality_scores[trim_5:trim_3]

            
            bases = list(sequence) # Mask bases with 'N' threshold
            if masks !=0: # Save compute time if mask is not desired
                for i, qual in enumerate(quality_scores):
                    if qual < qmask: bases[i] = 'N'
            sequenceN = Seq('').join(bases) # Update the sequence with the modified version
            if Seq('N') in sequenceN: masks += 1

            return record.id,sequence,sequenceN,quality_scores,alls,avgs,trims,masks
    
        else: return None,None,None,None,alls,avgs+1,trims,masks # Avg threshold not met
    else: return None,None,None,None,alls+1,avgs,trims,masks # All threshold not met

def _stage_label(out_label: str) -> str:
    """
    _stage_label(): the part of a stage's file name that says which sample it is for

    These files are named by the second they were written. genotyping() runs the stages once per
    sample now, so 2 samples that finish inside the same second would otherwise write over each
    other's stats.

    Parameters:
    out_label (str): sample name, or None when the stage ran over the whole directory
    """
    return '' if out_label is None else f'_{out_label}'

def get_fastqs(in_dir: str, qall:int=10, qavg:int=30, qtrim:int=0, qmask:int=0, save:bool=True, 
               return_memories: bool=False, out_dir: str=None,
               files: list=None, out_label: str=None) -> tuple[dict[pd.DataFrame], list] | dict[pd.DataFrame]:
    ''' 
    get_fastqs(): get fastq files from directory and store records in dataframes in a dictionary
    
    Parameters:
    dir (str): directory with fastq files
    qall (int, optional): phred quality score threshold for all bases for a read to not be discarded (Q = -log(err))
    qtrim (int, optional): phred quality score threshold for trimming reads on both ends (Q = -log(err))
    qavg (int, optional): average phred quality score threshold for a read to not be discarded (Q = -log(err))
    qmask (int, optional): phred quality score threshold for base to not be masked to N (Q = -log(err))
    save (bool, optional): save reads statistics file to local directory (Default: True)
    return_memories (bool, optional): return memories (Default: False)
    out_dir (str, optional): directory to save reads statistics file (Default: None)
    files (list, optional): read only these fastq file names, rather than every one in the
                            directory (Default: None => all of them)

    Dependencies: Bio.SeqIO, gzip, os, pandas, Bio.Seq.Seq, & trim_filter()

    Note: every file named is held at once, each as a table of its reads with a quality list per
          read. genotyping() asks for 1 file at a time for that reason.
    '''
    # Memory reporting
    memories = []

    # Make fastqs dictionary
    fastqs = dict()
    if save == True: out = pd.DataFrame()
    for fastq_file in (os.listdir(in_dir) if files is None else files): # Iterate through fastq files
        reads = 0 
        alls = 0 # Keep track of reads & outcomes
        avgs = 0
        trims = 0
        masks = 0
        ids=[]
        seqs=[]
        seqsN=[]
        phred_scores=[]

        if fastq_file.endswith(".fastq.gz"): # Compressed fastq
            fastq_name = fastq_file[:-len(".fastq.gz")] # Get fastq name
            with gzip.open(os.path.join(in_dir,fastq_file), "rt") as handle:

                for r,record in enumerate(SeqIO.parse(handle, "fastq")): # Parse reads
                    reads=r+1
                    record_id,record_seq,record_seqN,record_scores,alls,avgs,trims,masks = trim_filter(record,qall,qavg,qtrim,qmask,alls,avgs,trims,masks) # Trim & filter
                    if record_id is not None: # Save id, sequence, & quality scores
                        ids.append(record_id) 
                        seqs.append(record_seq)
                        seqsN.append(record_seqN)
                        phred_scores.append(record_scores)

        elif fastq_file.endswith(".fastq"): # Uncompressed fastq
            fastq_name = fastq_file[:-len(".fastq")] # Get fastq name
            with open(os.path.join(in_dir,fastq_file), "r") as handle:

                for r,record in enumerate(SeqIO.parse(handle, "fastq")): # Parse reads
                    reads=r+1
                    record_id,record_seq,record_seqN,record_scores,alls,avgs,trims,masks = trim_filter(record,qall,qavg,qtrim,qmask,alls,avgs,trims,masks) # Trim & filter
                    if record_id is not None: # Save id, sequence, sequence masked, & quality scores
                        ids.append(record_id) 
                        seqs.append(record_seq)
                        seqsN.append(record_seqN)
                        phred_scores.append(record_scores)
        
        else: # Not a fastq file
            continue

        fastqs[fastq_name]=pd.DataFrame({'id':ids, # Add dataframe to dictionary 
                                         'seq':seqs,
                                         'seqN':seqsN,
                                         'phred_scores':phred_scores})
        print(f'{fastq_name}:\t{reads} reads\t=>\t{len(fastqs[fastq_name])} reads (alls = {alls} & avgs = {avgs});\t{trims} trimmed reads;\t{masks} masked reads')
        if save==True: out = pd.concat([out,
                                        pd.DataFrame({'file': [fastq_name],
                                                      'reads': [reads],
                                                      'reads_filtered': [len(fastqs[fastq_name])],
                                                      'reads_dropped_all': [alls],
                                                      'reads_dropped_avg': [avgs],
                                                      'reads_trimmed': [trims],
                                                      'reads_masked': [masks]})])
        memories.append(memory_timer(task=fastq_name))

    if save==True: 
        if out_dir is None: out_dir = '.'
        io.save(obj=out, file=os.path.join(out_dir,'.genotyping', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}{_stage_label(out_label)}_get_fastqs.csv'))
    
    if return_memories: return fastqs,memories
    else: return fastqs

def region(fastqs: dict, flank5: str='', flank3: str='', save: bool=True, masks: bool=False, 
           return_memories: bool=False, out_dir: str=None, out_label: str=None) -> tuple[dict[pd.DataFrame], list] | dict[pd.DataFrame]:
    ''' 
    region(): gets DNA and AA sequence for records within flanks
    
    Parameters:
    fastqs (dict): dictionary from get_fastqs
    flank5 (str, optional): top strand flanking sequence 5' (Default: '')
    flank3 (str, optional): top strand flanking sequence 3' (Default: '')
    save (bool, optional): save reads statistics file to local directory (Default: True)
    masks (bool, optional): include masked sequence and translation (Default: False)
    return_memories (bool, optional): return memories (Default: False)
    out_dir (str, optional): directory to save reads statistics file (Default: None)
    
    Dependencies: pandas & Bio.Seq.Seq
    '''
    # Memory reporting
    memories = []

    # Flanks...
    if flank5!='' and flank3!='': # both are provided

        # Check flank lengths
        if (len(flank5)<9)|(len(flank3)<9): print('Warning: flank5 or flank3 less than 9.')

        # Remove fastq records that do not have flanks
        fastqs_1=dict()
        missing_flank5s = []
        missing_flank3s = []
        for file,fastq in fastqs.items():
            missing_flank5 = set()
            missing_flank3 = set()
            for i,seq in enumerate(fastq['seq']):
                if seq.find(flank5)==-1:
                    missing_flank5.add(i)
                if (seq.find(flank3)==-1) | (seq.find(flank3)<seq.find(flank5)+len(flank5)): # flank3 not found or before flank5
                    missing_flank3.add(i)

            fastqs_1[file] = fastq.drop(sorted(missing_flank5.union(missing_flank3))).reset_index(drop=True)
            missing_flank5s.append(len(missing_flank5))
            missing_flank3s.append(len(missing_flank3))

        # Retain fastqs file length
        fastqs_reads_filtered = {file:len(fastqs[file]) for file in fastqs.keys()}
        del fastqs # Save memory

        # Obtain nucleotide and AA sequences within flanks; remove fastq records with phred scores within flanks
        if save == True: out = pd.DataFrame()
        for j,(file,fastq) in enumerate(fastqs_1.items()):
            nuc=[]
            prot=[]
            if masks==True:
                nucN=[]
                protN=[]
            
            for i,seq in enumerate(fastq['seq']):
                nuc.append(seq[seq.find(flank5)+len(flank5):seq.find(flank3)])
                prot.append(Seq.translate(seq[seq.find(flank5)+len(flank5):seq.find(flank3)]))
                if masks==True:
                    nucN.append(fastq.iloc[i]['seqN'][seq.find(flank5)+len(flank5):seq.find(flank3)])
                    protN.append(Seq.translate(fastq.iloc[i]['seqN'][seq.find(flank5)+len(flank5):seq.find(flank3)]))
            
            fastqs_1[file]['nuc']=nuc
            fastqs_1[file]['prot']=prot
            if masks==True:
                fastqs_1[file]['nucN']=nucN
                fastqs_1[file]['protN']=protN
            
            print(f'{file}:\t{fastqs_reads_filtered[file]} reads\t=>\t{len(fastqs_1[file])} reads;\tmissing {missing_flank5s[j]} flank5;\tmissing {missing_flank3s[j]} flank3')
            if save==True: out = pd.concat([out,
                                            pd.DataFrame({'file': [file],
                                                        'reads_filtered': [fastqs_reads_filtered[file]],
                                                        'reads_w_flanks': [len(fastqs_1[file])],
                                                        'reads_wo_flank5': [missing_flank5s[j]],
                                                        'reads_wo_flank3': [missing_flank3s[j]]})
                                            ])
            memories.append(memory_timer(task=file))
    
    elif flank5!='' or flank3!='': # one is provided
        raise ValueError('Error: Both flank5 and flank3 must be provided, or neither.')

    else: # none are provided

        # Don't remove fastq records based on flanks
        fastqs_1 = fastqs.copy()
        missing_flank5s = [0]*len(fastqs)
        missing_flank3s = [0]*len(fastqs)
        del fastqs # Save memory

        # Retain fastqs file length
        fastqs_reads_filtered = {file:len(fastqs_1[file]) for file in fastqs_1.keys()}

        # Obtain nucleotide and AA sequences within flanks; remove fastq records with phred scores within flanks
        if save == True: out = pd.DataFrame()
        for j,(file,fastq) in enumerate(fastqs_1.items()):
            nuc=[]
            prot=[]
            if masks==True:
                nucN=[]
                protN=[]
            
            for i,seq in enumerate(fastq['seq']):
                nuc.append(seq)
                prot.append(Seq.translate(seq))
                if masks==True:
                    nucN.append(fastq.iloc[i]['seqN'])
                    protN.append(Seq.translate(fastq.iloc[i]['seqN']))

            fastqs_1[file]['nuc']=nuc
            fastqs_1[file]['prot']=prot
            if masks==True:
                fastqs_1[file]['nucN']=nucN
                fastqs_1[file]['protN']=protN
            
            print(f'{file}:\t{fastqs_reads_filtered[file]} reads\t=>\t{len(fastqs_1[file])} reads;\tmissing {missing_flank5s[j]} flank5;\tmissing {missing_flank3s[j]} flank3')
            if save==True: out = pd.concat([out,
                                            pd.DataFrame({'file': [file],
                                                        'reads_filtered': [fastqs_reads_filtered[file]],
                                                        'reads_w_flanks': [len(fastqs_1[file])],
                                                        'reads_wo_flank5': [missing_flank5s[j]],
                                                        'reads_wo_flank3': [missing_flank3s[j]]})
                                            ])
            memories.append(memory_timer(task=file))
    
    if save==True: 
        if out_dir is None: out_dir = '.'
        io.save(obj=out, file=os.path.join(out_dir,'.genotyping', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}{_stage_label(out_label)}_region.csv'))
    
    if return_memories: return fastqs_1,memories
    else: return fastqs_1

### Supporting methods for genotype()
def find_AA_edits(wt: str | Seq, res: int, seq: str) -> str:
    '''
    find_AA_edits(): find amino acid edits compared to wildtype sequence
    
    Parameters:
    wt (str): expected wildtype AA sequence
    res (int): first AA number
    seq (str): amino acid sequence to compare against wildtype
    '''
    # Find amino acid edits
    e=[]
    for j, (a, b) in enumerate(zip(wt, seq)):
        if a != b: e.append(a+str(j+res)+b)

    # Combine & return edit(s)    
    if len(e)>1: return ", ".join(e)
    elif len(e)==1: return e[0]
    else: return 'Unknown'

def trim(seq: str|Seq) -> str|Seq:
    """
    trim(): trim the sequence to a multiple of 3.

    Parameters:
    seq (str|Seq): The sequence to be trimmed.
    """
    while len(seq) % 3 != 0:
        seq = seq[:-1]
    return seq

def format_alignment(a: str|Seq, b: str|Seq, show: bool=False, return_alignment: bool=False) -> str:
    '''
    format_alignment(): formats two sequences for alignment display & return the middle.
    
    Parameters:
    a (str|Seq): The first sequence.
    b (str|Seq): The second sequence.
    show (bool, optional): Print the formatted alignment (Default: False).
    return_alignment (bool, optional): Returns the full formatted alignment (True) or just the middle alignment (False; Default: False).
    '''
    # Determine the middle of the alignment
    mid = []
    for x, y in zip(a, b):
        if x == y:
            mid.append('|')
        elif x == '-' or y == '-':
            mid.append('-')
        else:
            mid.append('.')
    mid = ''.join(mid)

    # Format the sequences for display & return
    if show: 
        print(f"{a}\n{mid}\n{b}")
    if return_alignment is True:
        return f"{a}\n{mid}\n{b}"
    else:
        return mid

def find_indel(wt:str|Seq, mut:str|Seq, res: int, show:bool=False,
               match_score: float = 2, mismatch_score: float = -1, 
               open_gap_score: float = -10, extend_gap_score: float = -0.1) -> tuple[str, str]:
    '''
    find_indel(): aligns two sequences and returns the indel edit.

    Parameters:
    wt (str|Seq): The wild type sequence.
    mut (str|Seq): The mutant sequence.
    res (int): The first amino acid number in the sequence.
    show (bool): If True, prints the formatted alignment.
    match_score (float, optional): match score for pairwise alignment (Default: 2)
    mismatch_score (float, optional): mismatch score for pairwise alignment (Default: -1)
    open_gap_score (float, optional): open gap score for pairwise alignment (Default: -10)
    extend_gap_score (float, optional): extend gap score for pairwise alignment (Default: -0.1)

    Dependencies: Biopython
    '''
    # High sequence homology; punish gaps
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = match_score  # Score for a match
    aligner.mismatch_score = mismatch_score  # Penalty for a mismatch; applied to both strands
    aligner.open_gap_score = open_gap_score  # Penalty for opening a gap; applied to both strands
    aligner.extend_gap_score = extend_gap_score  # Penalty for extending a gap; applied to both strands

    # Get the best protein alignment
    alignment = aligner.align(Seq(trim(wt.upper())).translate(),Seq(trim(mut.upper())).translate())[0]
    mid = format_alignment(alignment[0], alignment[1], show=show, return_alignment=False) # Just get the middle alignment

    if len(mut)%3!=0: # Frameshift Indel
        
        # Find the first occurrence of '-' or '.' in the middle alignment
        starts = [mid.find('-'), mid.find('.')]
        start = min(starts) if min(starts) != -1 else max(starts) # Handles case where '-' or '.' is not found
        
        # Check start for AA
        reverse = True
        for i in range(start, len(alignment[0])): # Find AA from start to end of the alignemnt
            if alignment[0][i] != '-':
                start = i
                reverse = False
                break
        
        if reverse: # Find AA from start to beginning of the alignment
            for i in range(0,start,-1):
                if alignment[0][i] != '-':
                    start = i
                    break

        # Format & return the edit
        edit = f"{alignment[0][start]}{start+res-alignment[0].count('-',0,start)}fs"
        category = 'Frameshift Indel'
        if show: print(f"{edit} ({category})")
        return edit,category
            
    elif alignment[0].count('-') > 0 and alignment[1].count('-') > 0: # In-frame Indel
        
        # Find the first occurrence of '-' or '.' in the middle alignment
        starts = [mid.find('-'), mid.find('.')]
        start = min(starts) if min(starts) != -1 else max(starts) # Handles case where '-' or '.' is not found
        
        num = start + res - 1 - alignment[0].count('-',0,start)
        
        # Find the last occurrence of '-' or '.' in the middle alignment
        end = max(mid.rfind('-')+1,mid.rfind('.')+1)

        # WT residues
        befores = [aa_wt for aa_wt in alignment[0][start-1:end+1]]
        before = ''.join(befores).replace('-', '') # remove replace to include "-"
        
        # Mut residues
        afters = [aa_mut for aa_mut in alignment[1][start-1:end+1]]
        after = ''.join(afters).replace('-', '') # remove replace to include "-"
        
        # Format & return the edit
        edit = f"{before}{num}{after}" 
        if "*" in alignment[1]:
            category = 'Stop Codon Indel'
        else:
            category = 'In-frame Indel'
        if show: print(f"{edit} ({category})")
        return edit,category

    elif alignment[0].count('-') > 0: # In-frame Insertion
        
        # Find the first occurrence of '-' or '.' in the middle alignment
        starts = [mid.find('-'), mid.find('.')]
        start = min(starts) if min(starts) != -1 else max(starts) # Handles case where '-' or '.' is not found
        
        num = start + res - 1 - alignment[0].count('-',0,start)
        
        # Find the last occurrence of '-' or '.' in the middle alignment
        end = max(mid.rfind('-')+1,mid.rfind('.')+1)
        
        # WT residues
        befores = [aa_wt for aa_wt in alignment[0][start-1:end-1]]
        before = ''.join(befores).replace('-', '') # remove replace to include "-"
        
        # Mut residues
        afters = [aa_mut for aa_mut in alignment[1][start-1:end]]
        after = ''.join(afters).replace('-', '') # remove replace to include "-"
        
        # Format & return the edit
        edit = f"{before}{num}{after}"  
        if "*" in alignment[1]:
            category = 'Stop Codon Indel'
        else:
            category = 'In-frame Insertion'
        if show: print(f"{edit} ({category})")
        return edit,category
                
    elif alignment[1].count('-') > 0: # In-frame Deletion
        
        # Find the first occurrence of '-' or '.' in the middle alignment
        starts = [mid.find('-'), mid.find('.')]
        start = min(starts) if min(starts) != -1 else max(starts)
        
        num = start + res - alignment[0].count('-',0,start)
        
        # Find the last occurrence of '-' or '.' in the middle alignment
        end = max(mid.rfind('-')+1,mid.rfind('.')+1)
        
        # WT residues
        befores = [aa_wt for aa_wt in alignment[0][start:end+1]]
        before = ''.join(befores).replace('-', '') # remove replace to include "-"
        
        # Mut residues
        afters = [aa_mut for aa_mut in alignment[1][start:end+1]]
        after = ''.join(afters).replace('-', '') # remove replace to include "-"

        # Format & return the edit
        edit = f"{before}{num}{after}" 
        if "*" in alignment[1]:
            category = 'Stop Codon Indel'
        else:
            category = 'In-frame Deletion'
        if show: print(f"{edit} ({category})")
        return edit,category
    
    else: # Unknown Indel

        # Format & return the edit
        edit = 'Unknown'
        category = 'Indel'
        if show: print(f"{edit} ({category})")
        return edit,category

def genotype(fastqs: dict, res: int, wt: str, save: bool=False, masks: bool=False, keepX: bool=False,
             match_score: float = 2, mismatch_score: float = -1, open_gap_score: float = -10, 
             extend_gap_score: float = -0.1, return_memories: bool=False, out_dir: str=None, out_label: str=None) -> tuple[dict[pd.DataFrame], list] | dict[pd.DataFrame]:
    ''' 
    genotype(): assign genotypes to sequence records
    
    Parameters:
    fastqs (dict): dictionary from filter_fastqs
    res (int): first AA number
    wt (str, optional 2): expected wildtype nucleotide sequence (in frame AA; required unless pt is provided)
    save (bool, optional): save genotyped reads to local directory (Default: False)
    masks (bool, optional): include masked sequence and translation (Default: False)
    keepX (bool, optional): keep unknown translation (i.e., X) due to sequencing error (Default: False) 
    match_score (float, optional): match score for pairwise alignment (Default: 2)
    mismatch_score (float, optional): mismatch score for pairwise alignment (Default: -1)
    open_gap_score (float, optional): open gap score for pairwise alignment (Default: -10)
    extend_gap_score (float, optional): extend gap score for pairwise alignment (Default: -0.1)
    return_memories (bool, optional): return memories (Default: False)
    out_dir (str, optional): directory to save genotyped reads (Default: None)
    
    Dependencies: pandas & Bio.Seq.Seq

    Note: Need to add single indels eventually
    '''
    # Memory reporting
    memories = []

    # Get wildtype protein sequence
    if len(wt)%3!=0: # Check if wildtype sequence is provided in-frame
        raise(ValueError(f'WT sequence is not in-frame:\n{wt}'))
    wt_prot = Seq.translate(Seq(wt))

    # Iterate through fastq files
    for file,fastq in fastqs.items():
        
        # Save edits & corresponding categories
        edits=[]
        categories=[]
        editsN=[]
        categoriesN=[]

        for i in range(len(fastq['prot'])): # Iterate through translated sequences
            if len(fastq.iloc[i]['prot'])==0: # Empty sequence?
                edits.append('Unknown')
                categories.append('Flanks')
                if masks==True: 
                    editsN.append('Unknown')
                    categoriesN.append('Flanks')
                
            elif len(wt)!=len(fastq.iloc[i]['nuc']): # Indel
                edit,category = find_indel(wt=wt, mut=fastq.iloc[i]['nuc'], res=res, show=False, 
                                           match_score=match_score, mismatch_score=mismatch_score,
                                           open_gap_score=open_gap_score, extend_gap_score=extend_gap_score)
                edits.append(edit)
                categories.append(category)
                if masks == True: 
                    edit,category = find_indel(wt=wt, mut=fastq.iloc[i]['nucN'], res=res, show=False, 
                                               match_score=match_score, mismatch_score=mismatch_score,
                                               open_gap_score=open_gap_score, extend_gap_score=extend_gap_score)
                    editsN.append(edit)
                    categoriesN.append(category)
            
            elif wt_prot==fastq.iloc[i]['prot']: # WT sequence
                edits.append('WT')
                categories.append('WT')
                if masks==True: 
                    editsN.append('WT')
                    categoriesN.append('WT')

            else: # Substitution(s) without indels
                edits.append(find_AA_edits(wt=wt_prot, res=res, seq=fastq.iloc[i]['prot']))
                categories.append('Substitution') 
                if masks==True: 
                    editsN.append(find_AA_edits(wt=wt_prot, res=res, seq=fastq.iloc[i]['protN']))
                    categoriesN.append('Substitution')
        
        fastqs[file]['Edit']=edits
        fastqs[file]['Category']=categories
        if masks==True: 
            fastqs[file]['EditN']=editsN
            fastqs[file]['CategoryN']=categoriesN
        print(f'{file}:\t{len(fastqs[file])} reads')
        memories.append(memory_timer(task=file))
    
    if save==True: 
        if out_dir is None: out_dir = '.'
        io.save(obj=t.reorder_cols(df=t.join(dc=fastqs,col='fastq_file'),cols=['fastq_file']), file=os.path.join(out_dir,'.genotyping', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}{_stage_label(out_label)}_genotype.csv'))
    
    if return_memories: return fastqs,memories
    else: return fastqs

def outcomes(fastqs: dict, col: str='Edit', return_memories: bool=False) -> tuple[pd.DataFrame, list] | pd.DataFrame:
    ''' 
    outcomes(): returns edit count & fraction per sample (tidy format)

    Parameters:
    fastqs (dict): dictionary from genotype
    col (str, optional): column name (Default: Edit)
    return_memories (bool, optional): return memories (Default: False)
    
    Dependencies: pandas
    '''
    # Memory reporting
    memories = []

    df = pd.DataFrame()
    for file,fastq in fastqs.items():
        temp=pd.DataFrame({'fastq_file':[file]*len(fastq[col].value_counts()),
                           col:list(fastq[col].value_counts().keys()),
                           'count':fastq[col].value_counts(),
                           'fraction':fastq[col].value_counts()/len(fastq[col]),
                           'percent':fastq[col].value_counts()/len(fastq[col])*100})
        df=pd.concat([df,temp]).reset_index(drop=True)
        memories.append(memory_timer(task=file))

    if return_memories: return df,memories
    else: return df

def _genotype_text(df: pd.DataFrame) -> pd.DataFrame:
    """
    _genotype_text(): the genotype table with what a binary writer cannot take written as text

    The table carries Bio.Seq objects & a Phred list per read. A list of numbers is what parquet
    stores best, so those are left as they are; the Seq objects & anything else that is not a
    plain value go out as the text a .csv would have held.

    Parameters:
    df (dataframe): genotype table to write
    """
    out = df.copy()
    for col in out.columns:
        if out[col].dtype!=object:
            continue
        first = next((value for value in out[col] if value is not None), None)
        if isinstance(first, (list, tuple, np.ndarray)) and not isinstance(first, str):
            if isinstance(first, tuple): # arrow takes a list, not a tuple
                out[col] = [None if value is None else list(value) for value in out[col]]
            continue # a list of numbers is what parquet is good at
        out[col] = [value if value is None or isinstance(value,(str,int,float,bool)) else str(value)
                    for value in out[col]]
    return out

GENOTYPE_DIR = 'genotype'
GENOTYPE_PROGRESS = '.outcomes_progress.csv'
GENOTYPE_PROGRESS_COLS = ['col', 'fastq_file', 'value', 'count', 'fraction', 'percent']

def _genotype_part_dir(out_dir: str) -> str:
    """_genotype_part_dir(): where a genotyping run keeps what it has finished"""
    return os.path.join(out_dir, '.genotyping', GENOTYPE_DIR)

def genotype_done(out_dir: str, fastq_name: str) -> bool:
    """
    genotype_done(): has this fastq file already been genotyped all the way through?

    Parameters:
    out_dir (str): genotyping() output directory
    fastq_name (str): fastq name (no suffix)
    """
    return _align_pt(out_dir=_genotype_part_dir(out_dir), fastq_name=fastq_name) is not None

def _genotype_outcomes_read(out_dir: str) -> pd.DataFrame:
    """
    _genotype_outcomes_read(): the outcome rows of samples earlier runs finished

    Parameters:
    out_dir (str): genotyping() output directory
    """
    pt = os.path.join(_genotype_part_dir(out_dir), GENOTYPE_PROGRESS)
    if not os.path.exists(pt):
        return pd.DataFrame(columns=GENOTYPE_PROGRESS_COLS)
    df = io.get(pt=pt)
    if [col for col in GENOTYPE_PROGRESS_COLS if col not in df.columns]:
        print(f'Warning: {GENOTYPE_PROGRESS} does not match these outcomes; its rows are left out')
        return pd.DataFrame(columns=GENOTYPE_PROGRESS_COLS)
    return df[GENOTYPE_PROGRESS_COLS]

def _genotype_outcomes_append(out_dir: str, fastq_name: str, rows: pd.DataFrame):
    """
    _genotype_outcomes_append(): keep 1 finished sample's outcome rows for a later run

    A resumed run never sees the samples it skipped, so their counts cannot come from this pass.
    They are small -- 1 row per distinct edit per sample -- so they are kept whole rather than
    worked out again from the per-read table.

    Parameters:
    out_dir (str): genotyping() output directory
    fastq_name (str): fastq name (no suffix)
    rows (dataframe): this sample's rows, with a 'col' column saying which outcome they are
    """
    kept = _genotype_outcomes_read(out_dir=out_dir)
    kept = kept[kept['fastq_file']!=fastq_name] # 1 set of rows per sample, not 1 per run
    parts = [df for df in (kept, rows) if len(df)>0] # an empty frame would only muddy the dtypes
    os.makedirs(_genotype_part_dir(out_dir), exist_ok=True)
    io.save(obj=pd.concat(parts, ignore_index=True)[GENOTYPE_PROGRESS_COLS] if parts else kept,
            file=os.path.join(_genotype_part_dir(out_dir), GENOTYPE_PROGRESS))

def _genotype_outcomes_frame(kept: pd.DataFrame, col: str) -> pd.DataFrame:
    """
    _genotype_outcomes_frame(): 1 outcome's rows, shaped as outcomes() shapes them

    Parameters:
    kept (dataframe): every sample's rows, as _genotype_outcomes_read() gives them
    col (str): 'Edit' or 'Category'
    """
    out = kept[kept['col']==col].drop(columns=['col']).rename(columns={'value': col})
    return out[['fastq_file', col, 'count', 'fraction', 'percent']].reset_index(drop=True)

def genotyping(in_dir: str, config_key: str=None, sequence: str=None, res: int=None,
               out_dir: str='./genotyping', out_file_prefix: str=None, return_dc:bool=False,
               resume: bool=True, genotype_suf: str='.parquet', sh: bool=False, **kwargs) -> dict[pd.DataFrame]:
    ''' 
    genotying(): quantify edit outcomes workflow
    
    Parameters:
    in_dir (str): directory with fastq files
    config_key (str, optional 1): config file key (FWD primer-REV primer) with 'sequence' & 'res'
    sequence (str, optional 2): sequence formatted flank5(genotype region)flank3 or genotype region only
    res (int, optional 2): first AA number in genotype region
    out_dir (str, optional): output directory (Default: None)
    out_file (str, optional): output file (Default: None)
    return_dc (bool, optional): return dictionary containing edit & category outcomes dataframes (Default: False)
    resume (bool, optional): skip a fastq file an earlier run genotyped all the way through
                             (Default: True)
    genotype_suf (str, optional): '.parquet' (Default), '.csv' or '.csv.gz' for the per-sample
                                  genotype tables
    sh (bool, optional): combine output log files into a single file in working directory (Default: False)

    **kwargs:
    qall (int, optional): phred quality score threshold for all bases for a read to not be discarded (Q = -log(err))
    qtrim (int, optional): phred quality score threshold for trimming reads on both ends (Q = -log(err))
    qavg (int, optional): average phred quality score threshold for a read to not be discarded (Q = -log(err))
    qmask (int, optional): phred quality score threshold for base to not be masked to N (Q = -log(err))
    save (bool, optional): save reads statistics and genotype file to local directory (Default: True)
    masks (bool, optional): include masked sequence and translation (Default: False)
    keepX (bool, optional): keep unknown translation (i.e., X) due to sequencing error (Default: False) 
    match_score (float, optional): match score for pairwise alignment (Default: 2)
    mismatch_score (float, optional): mismatch score for pairwise alignment (Default: -1)
    open_gap_score (float, optional): open gap score for pairwise alignment (Default: -10)
    extend_gap_score (float, optional): extend gap score for pairwise alignment (Default: -0.1)
    
    Dependencies: get_fastq(), region(), genotype(), outcomes(), outcomes_desired()
    '''
    # Initialize timer and memory reporting
    memory_timer(reset=True)
    memories = []
    kwargs['return_memories'] = True # Return memories for all methods
    
    # Check config file
    if config_key is not None:
        config_key = config.get_info(id=config_key)
        sequence = config_key['sequence']
        res = config_key['res']
    
    # Check sequence 
    if len(re.findall(r'[()]+', sequence)) == 0: # and genotype region
        flank5 = ''
        wt = sequence
        flank3 = ''
        print(f'Warning - Skipping region() because missing "(" or ")" in sequence:\n{sequence}')

    elif len(re.findall(r'[(]+', sequence)) == 1 and len(re.findall(r'[)]+', sequence)) == 1: # and obtain flank5(genotype region)flank3
        flank5 = sequence.split('(')[0]
        wt = sequence.split('(')[1].split(')')[0]
        flank3 = sequence.split(')')[1]

    else: # incorrect sequence format
        raise(ValueError(f'Incorrect sequence format:\n{sequence}\nExpected format: flank5(genotype region)flank3 or genotype region only'))
    
    if len(wt)%3!=0:
        raise(ValueError(f'WT sequence is not in-frame:\n{wt}'))

    # Split **kwargs
    get_fastqs_kw = ['qall','qtrim','qavg','qmask','save','return_memories'] # get_fastq()
    region_kw = ['save','masks','return_memories'] # region()
    genotype_kw = ['save','masks','keepX','match_score','mismatch_score','open_gap_score','extend_gap_score','return_memories'] # genotype()
    outcomes_kw = ['return_memories'] # outcomes()

    get_fastqs_kwargs = {k:kwargs[k] for k in get_fastqs_kw if k in kwargs}
    region_kwargs = {k:kwargs[k] for k in region_kw if k in kwargs}
    genotype_kwargs = {k:kwargs[k] for k in genotype_kw if k in kwargs}
    outcomes_kwargs = {k:kwargs[k] for k in outcomes_kw if k in kwargs}

    # Quantify edit outcomes workflow, 1 fastq file at a time.
    #
    # It used to be 1 stage at a time instead: get_fastqs() read EVERY sample into a table of its
    # reads, each carrying a quality list per read, & that whole dictionary stayed alive while
    # region() copied it, genotype() added to it & outcomes() counted it. Nothing reached disk
    # until the end, so a run that was killed had nothing to show & a deep plate could not be run
    # at all. A sample now goes through all 4 stages & is written & let go of before the next one
    # starts, so what is held is a sample rather than the plate.
    genotype_suf = align_suffix(genotype_suf) # falls back to .csv.gz where pyarrow is not installed
    if not resume: # resume off means start over, so nothing is carried
        part_dir = _genotype_part_dir(out_dir)
        if os.path.isdir(part_dir):
            print(f'resume=False: clearing {GENOTYPE_DIR}, so every sample is genotyped again')
            shutil.rmtree(part_dir)

    for fastq_file in sorted(_iter_fastq_files(in_dir), key=t.natural_key):
        fastq_file = os.path.basename(fastq_file)
        fastq_name = fastq_file[:-len('.fastq.gz')] if fastq_file.endswith('.fastq.gz') else fastq_file[:-len('.fastq')]
        if resume and genotype_done(out_dir=out_dir, fastq_name=fastq_name):
            print(f'{fastq_name} was already genotyped; skipping it')
            continue

        memories.append(memory_timer(task=f'{fastq_name} get_fastqs()'))
        dc,memories1 = get_fastqs(in_dir=in_dir,out_dir=out_dir,files=[fastq_file],out_label=fastq_name,**get_fastqs_kwargs)
        memories.extend(memories1)
        if len(dc)==0: # not a fastq file after all
            continue

        memories.append(memory_timer(task=f'{fastq_name} region()'))
        dc,memories1 = region(fastqs=dc,flank5=flank5,flank3=flank3,out_dir=out_dir,out_label=fastq_name,**region_kwargs)
        memories.extend(memories1)

        memories.append(memory_timer(task=f'{fastq_name} genotype()'))
        dc,memories1 = genotype(fastqs=dc,res=res,wt=wt,out_dir=out_dir,out_label=fastq_name,**genotype_kwargs)
        memories.extend(memories1)

        memories.append(memory_timer(task=f'{fastq_name} outcomes()'))
        rows = []
        for col in ('Edit','Category'):
            one,memories1 = outcomes(fastqs=dc, col=col, **outcomes_kwargs)
            memories.extend(memories1)
            one = one.rename(columns={col:'value'})
            one['col'] = col
            one['fastq_file'] = fastq_name
            rows.append(one[GENOTYPE_PROGRESS_COLS])

        # Written before it is let go of, so a run killed after this point keeps this sample
        os.makedirs(_genotype_part_dir(out_dir), exist_ok=True)
        io.save(obj=_genotype_text(pd.concat(list(dc.values()), ignore_index=True)),
                file=os.path.join(_genotype_part_dir(out_dir), f'{fastq_name}{genotype_suf}'))
        _genotype_outcomes_append(out_dir=out_dir, fastq_name=fastq_name, rows=pd.concat(rows, ignore_index=True))
        del dc # this sample's reads are spent

    # Every sample's rows, this run's & any earlier run's
    kept = _genotype_outcomes_read(out_dir=out_dir)
    df_edits = _genotype_outcomes_frame(kept=kept, col='Edit')
    df_categories = _genotype_outcomes_frame(kept=kept, col='Category')

    # Save and return edit outcomes dataframe
    memories.append(memory_timer(task='genotyping()'))
    if out_file_prefix is None: 
        out_file_prefix = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    io.save(obj=pd.DataFrame(memories, columns=['Task','Memory, MB','Time, s']),
            file=os.path.join(out_dir,'.genotyping', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_memories.csv'))

    io.save(obj=df_edits, file=os.path.join(out_dir, f'{out_file_prefix}_edit_outcomes.csv')) # Edit outcomes
    io.save(obj=df_categories, file=os.path.join(out_dir, f'{out_file_prefix}_category_outcomes.csv')) # Edit categoy outcomes

    if sh == True: io.combine(in_dir=os.path.join(out_dir,'.genotyping'), out_dir='./genotyping', out_file=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}.log', suffixes=['.csv'])
    
    if return_dc: 
        return {'Edit': df_edits,
                'Category': df_categories}

def abundances(df: pd.DataFrame | str, desired_edits: list, edit_col: str='Edit', combinations: int=1) -> pd.DataFrame:
    ''' 
    abundances(): isolate desired edits count & fraction per sample

    Parameters:
    df (DataFrame | str): dataframe with edit count & fraction per sample (tidy format)
    desired_edits (list): list of desired edits to isolate
    edit_col (str, optional): edit column name (Default: Edit)
    combinations (int, optional): Maximum # of desired edit combinations to search for (Default: 1 => single edits, 2 => paired edits, etc.)

    Dependencies: pandas
    '''
    # Get dataframe from file path if needed
    if type(df)==str:
        df = io.get(pt=df)
    else:
        df = df.copy()
    
    # Search for multple edits
    if combinations > 1:

        desired_edits_combos = []

        for r in range(1, combinations + 1):
            for combo in itertools.combinations(desired_edits, r):

                sorted_combo = sorted(combo, key=lambda x: float(''.join(filter(str.isdigit, x)))) # Sort each combination numerically
                combo_str = ", ".join(sorted_combo) # Join as a string with ", "
                desired_edits_combos.append(combo_str)

        desired_edits.extend(desired_edits_combos)

    return df[df[edit_col].isin(desired_edits)].reset_index(drop=True)

def editing_per_library(edit_dc: dict | str, paired_regions_dc: dict | str, fastq_ids: pd.DataFrame | str, 
                        out_dir: str=None, count: str='count', psuedocount: int=1, return_df: bool=True) -> pd.DataFrame:
    '''
    editing_per_library(): Determine editing relative library abundance

    Parameters:
    edit_dc (dict | str): Dictionary of edit outcomes dataframes or path to directory containing them.
    paired_regions_dc (dict | str): Dictionary of paired regions dataframes or path to directory containing them.
    fastq_ids (pd.DataFrame | str): DataFrame containing fastq IDs for 'genotyping' and 'paired_regions'.
    out_dir (str, optional): Directory to save the output dataframes (Default = None; no save).
    count (str, optional): Column name in paired regions dataframe to use for counting epeg-ngRNAs (Default = 'count').
    psuedocount (int, optional): Pseudocount to add to counts for calculations (Default = 1).
    return_df (bool, optional): Whether to return the final dataframe (Default = True).
    '''
    # Get edit and paired regions dictionaries; fastq_ids dataframe if needed
    if isinstance(edit_dc, str):
        edit_dc = io.get_dir(edit_dc)
    if isinstance(paired_regions_dc, str):
        paired_regions_dc = io.get_dir(paired_regions_dc)
    if isinstance(fastq_ids, str):
        fastq_ids = io.get(fastq_ids)

    # Check fastq_ids dataframe has 'genotyping' and 'paired_regions' columns
    if not all(col in fastq_ids.columns for col in ['genotyping', 'paired_regions']):
        raise ValueError("fastq_ids DataFrame must contain 'genotyping' and 'paired_regions' columns.")

    # Get editing per library abundance
    out_dc = dict()
    for edit_fq,edit_df in edit_dc.items(): # Iterate through edit outcomes dataframes
        paired_regions_fq = fastq_ids[fastq_ids['genotyping']==edit_fq]['paired_regions'].values[0]

        # Check if paired regions file column has 'Edit' column
        if 'Edit' not in paired_regions_dc[paired_regions_fq].columns:
            if 'Edit' in paired_regions_dc[paired_regions_fq].columns: # Rename 'Edit' column to 'Edit' for consistency
                paired_regions_dc[paired_regions_fq].rename(columns={'Edit':'Edit'}, inplace=True) 
            else:
                raise(TypeError(f"Error: 'Edit' column not found in {paired_regions_fq}. Please check the file."))
            
        # Get counts of epeg-ngRNAs
        paired_regions_df = paired_regions_dc[paired_regions_fq][['Edit','ID','desired']].value_counts().reset_index() 
        paired_regions_df = paired_regions_df[paired_regions_df['desired']==True] # Discard chimeras

        # Add missing edits
        for edit in edit_df['Edit']:
            if edit not in paired_regions_df['Edit'].values:
                paired_regions_df = pd.concat([paired_regions_df,
                                            pd.DataFrame({'Edit':[edit], 'ID':[None], 'desired':[True], 'count':[0]})
                                            ]).reset_index(drop=True)
        
        # Calculate fraction of epeg-ngRNAs with psuedocount...
        paired_regions_df[f'{count}+{psuedocount}'] = paired_regions_df['count']+psuedocount
        total_count = paired_regions_df[count].sum()
        total_count_psuedocount = paired_regions_df[f'{count}+{psuedocount}'].sum()
        if total_count == 0: # No desired epeg-ngRNAs were counted (e.g., empty paired regions file or all chimeras)
            print(f"Warning: {paired_regions_fq} has 0 desired epeg-ngRNA counts; fractions were set to 0.")
        paired_regions_df['fraction'] = [count/total_count if total_count>0 else 0.0 for count in paired_regions_df[count]]
        paired_regions_df[f'fraction+{psuedocount}'] = [count_psuedocount/total_count_psuedocount if total_count_psuedocount>0 else 0.0 for count_psuedocount in paired_regions_df[f'{count}+{psuedocount}']]
        
        # ...to determine fraction of total epeg-ngRNAs for each edit and the editing per library
        library_count_psuedocount = []
        library_fraction_psuedocount = []
        for edit in edit_df['Edit']:
            library_count_psuedocount.append(paired_regions_df[paired_regions_df['Edit']==edit][f'count+{psuedocount}'].values[0])
            library_fraction_psuedocount.append(paired_regions_df[paired_regions_df['Edit']==edit][f'fraction+{psuedocount}'].values[0])
        edit_df[f'library_count+{psuedocount}'] = library_count_psuedocount
        edit_df[f'library_fraction+{psuedocount}'] = library_fraction_psuedocount
        edit_df['editing_per_library'] = edit_df['fraction'] / edit_df[f'library_fraction+{psuedocount}']
        
        # Save the edited dataframe to the output dictionary
        out_dc[edit_fq] = edit_df
        if out_dir is not None:
            io.save(obj=edit_df, file=os.path.join(out_dir,'split', f"{edit_fq}.csv"))

    # Save the output dictionary as a single dataframe
    out_df = t.join(dc=out_dc, col='fastq_file')
    if out_dir is not None:
        io.save(obj=out_df, file=os.path.join(out_dir, 'editing_per_library.csv'))
    if return_df:
        return out_df

# UMI methods
def _env(env: str):
    '''
    _env(): is env variable path or name

    Parameters:
    env (str): env
    '''
    return '-p' if os.path.isdir(env) else '-n'

def extract_umis(fastq_dir: str, out_dir: str='./extract_umis', 
                 bc_pattern: str='NNNNNNNNNNNNNNNN', env: str='umi_tools', sh: bool=False):
    ''' 
    extract_umis(): extract UMIs using umi_tools

    Parameters:
    fastq_dir (str): directory with FASTQ files
    out_dir (str): output directory (Default: ./extract_umis)
    bc_pattern (str, optional): UMI barcode pattern (Default: NNNNNNNNNNNNNNNN)
    env (str, optional): conda environment with umi_tools installed (name or path, Default: umi_tools)
    sh (bool, optional): combine output log files into a single file in working directory (Default: False)
    '''
    # Memory reporting
    memory_timer(reset=True)
    memories = []

    # Create output directory and .extract_umis subdirectory for logs
    mkdir(os.path.join(out_dir,'.extract_umis'))

    # Iterate through fastq files in the directory
    for file in os.listdir(path=fastq_dir):
        if file.endswith('.fastq') or file.endswith('.fastq.gz'):
            # Extract UMIs using umi_tools
            command = f'conda run {_env(env)} {env} umi_tools extract --bc-pattern={bc_pattern} --stdin={os.path.join(fastq_dir,file)} --stdout={os.path.join(out_dir,file.replace(".gz",""))} --log={os.path.join(out_dir,".extract_umis",file)}.log'
            print(f"{command}")
            result = subprocess.run(f"{command}", shell=True, cwd='.', capture_output=True, text=True)
            
            # Print output/errors
            if result.stdout: print(f"output:\n{result.stdout}")
            if result.stderr: print(f"errors:\n{result.stderr}")

            # Memory reporting
            memories.append(memory_timer(task=f'umi_tools extract: {file}'))

    # Memory reporting
    memories.append(memory_timer(task='extract_umis()'))
    io.save(obj=pd.DataFrame(memories, columns=['Task','Memory, MB','Time, s']),
            file=os.path.join(out_dir,'.extract_umis', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_memories.csv'))
    if sh == True: io.combine(in_dir=os.path.join(out_dir,'.extract_umis'), out_dir='./extract_umis', out_file=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}.log', suffixes=['.csv', '.log']) 
    
def trim_motifs(fastq_dir: str, out_dir: str='./trim_motifs', 
                config_key: str = None, in_file: pd.DataFrame | str = None, motif5: str=None, motif3: str=None, 
                motif_length: int=21, error_rate: float=0.1, max_expected_errors: float=None,
                env: str='umi_tools', sh: bool=False, summary: bool=True, **summary_kwargs):
    ''' 
    trim_motifs(): trimming motifs with cutadapt

    Parameters:
    fastq_dir (str): directory with FASTQ files (with UMIs extracted)
    out_dir (str): output directory (Default: ./trim_motifs)

    config_key (str, option 1): config file key (FWD primer_REV primer) with 'motif5' & 'motif3'
    in_file (dataframe | str, option 2): Input file (.txt or .csv) with sequences for PrimeDesign. Format: target_name,target_sequence (column names required)
    motif5 (str, option 3): 5' motif pattern (Default: None)
    motif3 (str, option 3): 3' motif pattern (Default: None)

    motif_length (int, optional): trim 'in_file' motifs to this length (Default: 21)
    error_rate (float, optional): maximum error rate allowed in each motif (Default: 0.1)
    max_expected_errors (float, optional): maximum expected errors after trimming motifs (Default: None; 0.2 recomended)
    env (str, optional): Conda environment with cutadapt installed (name or path, Default: umi_tools)
    sh (bool, optional): combine output log files into a single file in working directory; also saves the summary there as {date_time}.csv & {date_time}.pdf (Default: False)
    summary (bool, optional): summarize cutadapt logs as a .csv file & stacked bar plot via trim_motifs_summary() (Default: True)
    **summary_kwargs: additional keyword arguments for trim_motifs_summary()
    '''
    # Memory reporting
    memory_timer(reset=True)
    memories = []

    # Create output directory and .trim_motifs subdirectory for logs
    mkdir(os.path.join(out_dir,'.trim_motifs'))
    mkdir(os.path.join(out_dir,'.trim5'))
    
    # Get motifs from in_file if needed
    if motif5 is None and motif3 is None:
        if in_file is not None: # Use in_file to get motifs
            if type(in_file)==str: # Get PrimeDesign input DataFrame from file path if needed
                in_file = io.get(pt=in_file)
            if 'target_sequence' not in in_file.columns:
                raise(ValueError(f"Error: 'target_sequence' column not found in {in_file}. Please check the file."))
            target_sequence = in_file.iloc[0]['target_sequence']
            motif5 = target_sequence.split('(')[0][-motif_length:]
            motif3 = target_sequence.split(')')[1][:motif_length]
        
        elif config_key is not None: # Use config file to get motifs
            config_key = config.get_info(id=config_key)
            if 'motif5' in config_key:
                motif5 = config_key['motif5']
            if 'motif3' in config_key:
                motif3 = config_key['motif3']
        
        else: # No motifs provided
            raise(ValueError("Error: Either 'in_file', 'config_key', or 'motif5' and/or 'motif3' must be provided."))
        
    # Iterate through fastq files in the directory
    for file in os.listdir(path=fastq_dir):
        if file.endswith('.fastq') or file.endswith('.fastq.gz'):
            # Trim motifs using cutadapt (only keep reads with both motifs (up to 10% error rate))
            command = f'conda run {_env(env)} {env} cutadapt -g {motif5} -e {error_rate} --trimmed-only -o {os.path.join(out_dir,".trim5",file.replace(".gz",""))} {os.path.join(fastq_dir,file)} > {os.path.join(out_dir,".trim_motifs",file)}_trim5.log'
            print(f"{command}")
            result = subprocess.run(f"{command}", shell=True, cwd='.', capture_output=True, text=True)
            
            # Print output/errors
            if result.stdout: print(f"output:\n{result.stdout}")
            if result.stderr: print(f"errors:\n{result.stderr}")

            if max_expected_errors is None:
                command = f'conda run {_env(env)} {env} cutadapt -a {motif3} -e {error_rate} --trimmed-only -o {os.path.join(out_dir,file.replace(".gz",""))} {os.path.join(out_dir,".trim5",file.replace(".gz",""))} > {os.path.join(out_dir,".trim_motifs",file)}_trim53.log'
            else: # Filter reads with too many expected errors after trimming motifs
                command = f'conda run {_env(env)} {env} cutadapt -a {motif3} -e {error_rate} --max-ee {max_expected_errors} --trimmed-only -o {os.path.join(out_dir,file.replace(".gz",""))} {os.path.join(out_dir,".trim5",file.replace(".gz",""))} > {os.path.join(out_dir,".trim_motifs",file)}_trim53.log'
            print(f"{command}")
            result = subprocess.run(f"{command}", shell=True, cwd='.', capture_output=True, text=True)

            # Memory reporting
            memories.append(memory_timer(task=f'cutadapt: {file}'))

    # Summarize cutadapt logs as a .csv file & stacked bar plot
    csv_file = summary_kwargs.pop('csv_file', 'trim_motifs_summary.csv')
    plot_file = summary_kwargs.pop('plot_file', 'trim_motifs_summary.pdf')
    if summary == True:
        trim_motifs_summary_df = trim_motifs_summary(pt=os.path.join(out_dir,'.trim_motifs'),
                                                     csv_file=csv_file, plot_file=plot_file, **summary_kwargs)

    # Memory reporting
    memories.append(memory_timer(task='trim_motifs()'))
    io.save(obj=pd.DataFrame(memories, columns=['Task','Memory, MB','Time, s']),
            file=os.path.join(out_dir,'.trim_motifs', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_memories.csv'))

    if sh == True:
        date_time = datetime.datetime.now().strftime("%Y%m%d_%H%M%S") # Shared timestamp groups the combined log & summary files
        io.combine(in_dir=os.path.join(out_dir,'.trim_motifs'), out_dir='./trim_motifs', out_file=f'{date_time}.log', suffixes=['.csv', '.log'])

        # Save the summary alongside the combined log
        if summary == True:
            io.save(obj=trim_motifs_summary_df, file=os.path.join('./trim_motifs', f'{date_time}.csv'))
            shutil.copy(os.path.join(out_dir,'.trim_motifs',plot_file),
                        os.path.join('./trim_motifs', f'{date_time}{os.path.splitext(plot_file)[1]}')) 

def _cutadapt_logs(pt: str) -> dict:
    '''
    _cutadapt_logs(): returns trim_motifs() cutadapt logs from a directory or a combined sh log file

    Parameters:
    pt (str): trim_motifs() output directory, its '.trim_motifs' log subdirectory, or a combined sh log file

    Returns: dictionary of {cutadapt log file name: cutadapt log text}

    Dependencies: os & re
    '''
    suffixes = ('_trim5.log','_trim53.log')

    if os.path.isdir(pt): # Directory with individual cutadapt logs
        log_dir = os.path.join(pt,'.trim_motifs') if os.path.isdir(os.path.join(pt,'.trim_motifs')) else pt
        logs = dict()
        for name in os.listdir(log_dir):
            if name.endswith(suffixes):
                with open(os.path.join(log_dir,name), 'r', encoding='utf-8', errors='replace') as f:
                    logs[name] = f.read()
        return logs

    elif os.path.isfile(pt): # Combined sh log file with '### SOURCE_FILE: ' headers per io.combine()
        with open(pt, 'r', encoding='utf-8', errors='replace') as f:
            sections = re.split(r'^### SOURCE_FILE: (.+)$', f.read(), flags=re.MULTILINE)
        return {sections[i].strip(): sections[i+1] # sections[0] is the preamble; names & texts alternate afterwards
                for i in range(1,len(sections)-1,2)
                if sections[i].strip().endswith(suffixes)}

    else:
        raise ValueError(f"Error: cutadapt log directory or file not found: {pt}")

def _parse_cutadapt_log(log: str) -> dict:
    '''
    _parse_cutadapt_log(): parse 'Total reads processed' and 'Reads with adapters' from a cutadapt log

    Parameters:
    log (str): cutadapt log text

    Returns: dictionary with 'total_reads_processed', 'reads_with_adapters', & 'reads_with_adapters_percent' (None when absent)

    Dependencies: re
    '''
    total_match = re.search(r'Total reads processed:\s*([\d,]+)', log)
    adapters_match = re.search(r'Reads with adapters?:\s*([\d,]+)\s*\(\s*([\d.]+|nan)%\s*\)', log)

    total = int(total_match.group(1).replace(',','')) if total_match else None
    adapters = int(adapters_match.group(1).replace(',','')) if adapters_match else None

    if adapters_match is not None and adapters_match.group(2)!='nan': # Percentage reported by cutadapt
        percent = float(adapters_match.group(2))
    elif adapters is not None and total: # cutadapt reports 'nan' when no reads were processed
        percent = round(100*adapters/total, 1)
    else:
        percent = None

    return {'total_reads_processed': total,
            'reads_with_adapters': adapters,
            'reads_with_adapters_percent': percent}

def trim_motifs_summary(pt: str='./trim_motifs', out_dir: str=None,
                        csv_file: str='trim_motifs_summary.csv', plot_file: str='trim_motifs_summary.pdf',
                        palette_or_cmap: str | list | dict | mcolors.Colormap = ['#D1495B','#EDAE49','#4EC569'], palette_shift: int = 0,
                        figsize_width: float=6, figsize_height_per_fastq: float=0.35, figsize_height_pad: float=1.5,
                        legend_loc: str='upper center', legend_bbox_to_anchor: tuple=(0.5,0), legend_ncol: int=3,
                        title: str='Cutadapt Summary', show: bool=False, **plot_kwargs) -> pd.DataFrame:
    '''
    trim_motifs_summary(): summarize trim_motifs() cutadapt logs as a .csv file & stacked bar plot

    Parameters:
    pt (str, optional): trim_motifs() output directory, its '.trim_motifs' log subdirectory, or a combined sh log file (Default: ./trim_motifs)
    out_dir (str, optional): output directory (Default: None; the '.trim_motifs' log subdirectory or the combined sh log file's directory)
    csv_file (str, optional): summary .csv file name (Default: trim_motifs_summary.csv)
    plot_file (str, optional): summary plot file name (Default: trim_motifs_summary.pdf)
    palette_or_cmap (str | list | dict | Colormap, optional): adapter status colors (Default: red, yellow, green)
    palette_shift (int, optional): shift palette_or_cmap colors by n (Default: 0; i.e., 1 starts at the 2nd color & -1 shifts the other direction)
    figsize_width (float, optional): figure width (Default: 6)
    figsize_height_per_fastq (float, optional): figure height per FASTQ file (Default: 0.35)
    figsize_height_pad (float, optional): additional figure height for axis labels & legend (Default: 1.5)
    legend_loc (str, optional): legend location (Default: upper center)
    legend_bbox_to_anchor (tuple, optional): coordinates for bbox anchor (Default: (0.5,0))
    legend_ncol (int, optional): # of legend columns (Default: 3)
    title (str, optional): plot title (Default: Cutadapt Summary)
    show (bool, optional): show plot (Default: False)
    **plot_kwargs: additional keyword arguments for plot.stack()

    Returns: summary dataframe (1 row per FASTQ file)

    Dependencies: os, re, pandas, matplotlib.colors, io, tidy, plot, _cutadapt_logs(), & _parse_cutadapt_log()
    '''
    # Get cutadapt logs & the fastq file names they correspond to
    logs = _cutadapt_logs(pt=pt)
    fastq_files = sorted({name.removesuffix('_trim5.log') for name in logs if name.endswith('_trim5.log')},
                         key=t.natural_key)
    if not fastq_files:
        raise ValueError(f"Error: no '*_trim5.log' cutadapt logs found in {pt}")

    # Determine output directory
    if out_dir is None:
        if os.path.isdir(pt): out_dir = os.path.join(pt,'.trim_motifs') if os.path.isdir(os.path.join(pt,'.trim_motifs')) else pt
        else: out_dir = os.path.dirname(pt) or '.'

    # Parse the 5' and 3' trim log for each fastq file
    summaries = []
    for fastq_file in fastq_files:
        if f'{fastq_file}_trim53.log' not in logs:
            print(f"Warning: 3' trim log not found for {fastq_file}; excluded from summary.")
            continue

        trim5 = _parse_cutadapt_log(log=logs[f'{fastq_file}_trim5.log'])
        trim3 = _parse_cutadapt_log(log=logs[f'{fastq_file}_trim53.log'])

        if any(trim[key] is None for trim in (trim5,trim3) for key in ('total_reads_processed','reads_with_adapters')):
            print(f"Warning: could not parse cutadapt logs for {fastq_file}; excluded from summary.")
            continue

        summaries.append({'fastq_file': fastq_file,
                          'trim5_total_reads_processed': trim5['total_reads_processed'],
                          'trim5_reads_with_adapters': trim5['reads_with_adapters'],
                          'trim5_reads_with_adapters_percent': trim5['reads_with_adapters_percent'],
                          'trim3_total_reads_processed': trim3['total_reads_processed'],
                          'trim3_reads_with_adapters': trim3['reads_with_adapters'],
                          'trim3_reads_with_adapters_percent': trim3['reads_with_adapters_percent'],
                          # Read fates that sum to trim5_total_reads_processed since the 3' trim input is the 5' trim output
                          "missing 5' trim adapter": trim5['total_reads_processed'] - trim5['reads_with_adapters'],
                          "missing 3' trim adapter": trim3['total_reads_processed'] - trim3['reads_with_adapters'],
                          "found 5' and 3' adapters": trim3['reads_with_adapters']})

    if not summaries:
        raise ValueError(f"Error: no cutadapt logs could be summarized from {pt}")

    # Save summary dataframe
    trim_motifs_summary_df = pd.DataFrame(summaries)
    io.save(obj=trim_motifs_summary_df, file=os.path.join(out_dir,csv_file))

    # Melt read fates into tidy format for the stacked bar plot; shorten the column names for the legend
    adapter_statuses = {"missing 5' trim adapter": "missing 5'",
                        "missing 3' trim adapter": "missing 3'",
                        "found 5' and 3' adapters": "found 5' and 3'"}
    trim_motifs_summary_tidy_df = trim_motifs_summary_df.melt(id_vars='fastq_file', value_vars=list(adapter_statuses.keys()),
                                                              var_name='adapter_status', value_name='reads')
    trim_motifs_summary_tidy_df['adapter_status'] = trim_motifs_summary_tidy_df['adapter_status'].map(adapter_statuses)

    # Scale figure height with the number of fastq files; barh draws the first index at the bottom, so reverse for top-to-bottom order
    p.stack(df=trim_motifs_summary_tidy_df, x='fastq_file', y='reads', cols='adapter_status',
            cols_order=list(adapter_statuses.values()), x_order=list(trim_motifs_summary_df['fastq_file'])[::-1],
            vertical=False, palette_or_cmap=palette_or_cmap, palette_shift=palette_shift,
            figsize=(figsize_width, figsize_height_pad + figsize_height_per_fastq*len(trim_motifs_summary_df)),
            x_axis='FASTQ File', y_axis='Total Reads', legend_title='Adapter Status',
            legend_loc=legend_loc, legend_bbox_to_anchor=legend_bbox_to_anchor, legend_ncol=legend_ncol, title=title,
            file=os.path.join(out_dir,plot_file), show=show, **plot_kwargs)

    return trim_motifs_summary_df

def make_sams(fastq_dir: str, out_dir: str='./make_sams', 
              in_file: pd.DataFrame | str = None, fasta: str=None,
              sensitivity: Literal['very-fast','fast','sensitive','very-sensitive','very-fast-local','fast-local','sensitive-local','very-sensitive-local']='very-sensitive', 
              env: str='umi_tools', sh: bool=False):
    ''' 
    make_sams(): generates alignments saved as a SAM files using bowtie2

    Parameters:
    fastq_dir (str): directory with FASTQ files (with UMIs extracted and motifs trimmed)
    out_dir (str): output directory (Default: ./make_sams)

    in_file (dataframe | str, option 1): Input file (.txt or .csv) with sequences for PrimeDesign. Format: target_name,target_sequence (column names required)
    fasta (str, option 2): reference fasta file (Default: None)
    
    sensitivity (str, optional): bowtie2 sensitivity preset (Default: very-sensitive). Options: very-fast, fast, sensitive, very-sensitive, very-fast-local, fast-local, sensitive-local, very-sensitive-local.
        For --end-to-end:
        --very-fast            -D 5 -R 1 -N 0 -L 22 -i S,0,2.50
        --fast                 -D 10 -R 2 -N 0 -L 22 -i S,0,2.50
        --sensitive            -D 15 -R 2 -N 0 -L 22 -i S,1,1.15 (default)
        --very-sensitive       -D 20 -R 3 -N 0 -L 20 -i S,1,0.50

        For --local:
        --very-fast-local      -D 5 -R 1 -N 0 -L 25 -i S,1,2.00
        --fast-local           -D 10 -R 2 -N 0 -L 22 -i S,1,1.75
        --sensitive-local      -D 15 -R 2 -N 0 -L 20 -i S,1,0.75 (default)
        --very-sensitive-local -D 20 -R 3 -N 0 -L 20 -i S,1,0.50
    env (str, optional): Conda environment with bowtie2 installed (name or path, Default: umi_tools)
    sh (bool, optional): combine output log files into a single file in working directory (Default: False)
    '''
    # Memory reporting
    memory_timer(reset=True)
    memories = []

    # Create output directory and .make_sams subdirectory for logs
    mkdir(os.path.join(out_dir,'.make_sams'))

    # Get fasta from in_file if needed
    if fasta is None:
        if in_file is None:
            raise(ValueError("Error: Either 'in_file' or 'fasta' must be provided."))
        
        if type(in_file)==str: # Get PrimeDesign input DataFrame from file path if needed
            in_file = io.get(pt=in_file)
        if 'target_sequence' not in in_file.columns:
            raise(ValueError(f"Error: 'target_sequence' column not found in {in_file}. Please check the file."))
        elif 'target_name' not in in_file.columns:
            raise(ValueError(f"Error: 'target_name' column not found in {in_file}. Please check the file."))
        
        # Extract target name and sequence
        target_name = in_file.iloc[0]['target_name']
        target_sequence = in_file.iloc[0]['target_sequence']
        seq = Seq(target_sequence.split('(')[1].split(')')[0])
        
        # Save fasta file
        fasta = os.path.join(out_dir,'.make_sams',f'{target_name}.fasta')
        SeqIO.write(SeqRecord(seq, id=target_name, description=''), fasta, 'fasta')
        
    # Create bowtie2 index
    command = f'conda run {_env(env)} {env} bowtie2-build {fasta} {".".join(fasta.split(".")[:-1])}'
    print(f"{command}")
    result = subprocess.run(f"{command}", shell=True, cwd='.', capture_output=True, text=True)
    
    # Print output/errors
    if result.stdout: print(f"output:\n{result.stdout}")
    if result.stderr: print(f"errors:\n{result.stderr}")

    # Memory reporting
    memories.append(memory_timer(task=f'bowtie2-build: {fasta}'))

    # Iterate through fastq files in the directory
    for file in os.listdir(path=fastq_dir):
        if file.endswith('.fastq') or file.endswith('.fastq.gz'):
            # Generate SAM files using bowtie2
            command = f'conda run {_env(env)} {env} bowtie2 -x {".".join(fasta.split(".")[:-1])} -U {os.path.join(fastq_dir,file)} -S {os.path.join(out_dir,file)}.sam --{sensitivity} > {os.path.join(out_dir,".make_sams",file)}.log'
            print(f"{command}")
            result = subprocess.run(f"{command}", shell=True, cwd='.', capture_output=True, text=True)
            
            # Print output/errors
            if result.stdout: print(f"output:\n{result.stdout}")
            if result.stderr: print(f"errors:\n{result.stderr}")

            # Memory reporting
            memories.append(memory_timer(task=f'bowtie2: {file}'))

    # Memory reporting
    memories.append(memory_timer(task='make_sams()'))
    io.save(obj=pd.DataFrame(memories, columns=['Task','Memory, MB','Time, s']),
            file=os.path.join(out_dir,'.make_sams', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_memories.csv'))
    if sh == True: io.combine(in_dir=os.path.join(out_dir,'.make_sams'), out_dir='./make_sams', out_file=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}.log', suffixes=['.csv', '.log'])

def make_bams(sam_dir: str, out_dir: str='./make_bams', env: str='umi_tools', sh: bool=False):
    '''
    make_bams(): converts SAM files to BAM files using samtools
    
    Parameters:
    sam_dir (str): directory with SAM files
    out_dir (str): output directory (Default: ./make_bams)
    env (str, optional): Conda environment with samtools installed (name or path, Default: umi_tools)
    sh (bool, optional): combine output log files into a single file in working directory (Default: False)
    '''
    # Memory reporting
    memory_timer(reset=True)
    memories = []

    # Create output directory and .make_bams subdirectory for logs
    mkdir(os.path.join(out_dir,'.make_bams'))

    # Iterate through SAM files in the directory
    for file in os.listdir(path=sam_dir):
        if file.endswith('.sam'):
            # Convert SAM to sorted BAM using samtools
            command = f"conda run {_env(env)} {env} bash -lc \
                        'set -euo pipefail; \
                        samtools view -b {os.path.join(sam_dir,file)} | samtools sort -o {os.path.join(out_dir,file.replace('.sam','.sorted.bam'))}' \
                        > {os.path.join(out_dir,'.make_bams',file)}.log 2>&1"
            print(f"{command}")
            result = subprocess.run(f"{command}", shell=True, cwd='.', capture_output=True, text=True)
            
            # Print output/errors
            if result.stdout: print(f"output:\n{result.stdout}")
            if result.stderr: print(f"errors:\n{result.stderr}")

            # Memory reporting
            memories.append(memory_timer(task=f'samtools view | samtools sort: {file}'))

            # Make BAM index using samtools
            command = f'conda run {_env(env)} {env} samtools index {os.path.join(out_dir,file.replace(".sam",".sorted.bam"))} > {os.path.join(out_dir,".make_bams",file)}.index.log'
            print(f"{command}")
            result = subprocess.run(f"{command}", shell=True, cwd='.', capture_output=True, text=True)

            # Print output/errors
            if result.stdout: print(f"output:\n{result.stdout}")
            if result.stderr: print(f"errors:\n{result.stderr}")

            # Memory reporting
            memories.append(memory_timer(task=f'samtools index: {file}'))

    # Memory reporting
    memories.append(memory_timer(task='make_bams()'))
    io.save(obj=pd.DataFrame(memories, columns=['Task','Memory, MB','Time, s']),
            file=os.path.join(out_dir,'.make_bams', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_memories.csv'))
    if sh == True: io.combine(in_dir=os.path.join(out_dir,'.make_bams'), out_dir='./make_bams', out_file=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}.log', suffixes=['.csv', '.log'])

def bam_umi_tags(bam_dir: str, out_dir: str='./bam_umi_tags',
                 env: str='umi_tools', sh: bool=False):
    '''
    bam_umi_tags(): copy UMI in read ID to RX tag in BAM files using fgbio
    
    Parameters:
    bam_dir (str): directory with BAM files
    out_dir (str): output directory (Default: ./bam_umi_tags)
    env (str, optional): Conda environment with umi_tools installed (name or path, Default: umi_tools)
    sh (bool, optional): combine output log files into a single file in working directory (Default: False)
    '''
    # Memory reporting
    memory_timer(reset=True)
    memories = []

    # Create output directory and .bam_umi_tags subdirectory for logs
    mkdir(os.path.join(out_dir,'.bam_umi_tags'))

    # Iterate through BAM files in the directory
    for file in os.listdir(path=bam_dir):
        if file.endswith('.bam'):
            # Group BAM files by UMI using fgbio
            command = f'conda run {_env(env)} {env} fgbio CopyUmiFromReadName -i {os.path.join(bam_dir,file)} -o {os.path.join(out_dir,file.replace(".bam",".withRX.bam"))} --field-delimiter _'
            print(f"{command}")
            result = subprocess.run(f"{command}", shell=True, cwd='.', capture_output=True, text=True)
            
            # Print output/errors
            if result.stdout: print(f"output:\n{result.stdout}")
            if result.stderr: print(f"errors:\n{result.stderr}")

            # Memory reporting
            memories.append(memory_timer(task=f'fgbio GroupReadsByUmi: {file}'))
    
    # Memory reporting
    memories.append(memory_timer(task='bam_umi_tags()'))
    io.save(obj=pd.DataFrame(memories, columns=['Task','Memory, MB','Time, s']),
            file=os.path.join(out_dir,'.bam_umi_tags', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_memories.csv'))
    if sh == True: io.combine(in_dir=os.path.join(out_dir,'.bam_umi_tags'), out_dir='./bam_umi_tags', out_file=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}.log', suffixes=['.csv'])

def group_umis(bam_dir: str, out_dir: str='./group_umis', 
               strategy: Literal['Identical','Edit','Adjacency','Paired']='Adjacency',
               edits: int=1, env: str='umi_tools', sh: bool=False):
    '''
    group_umis(): group BAM files by UMI using fgbio
    
    Parameters:
    bam_dir (str): directory with BAM files
    out_dir (str): output directory (Default: ./group_umis)
    strategy (str, optional): UMI grouping strategy (Default: adjacency). Options: Identical, Edit, Adjacency, Paired
        1. Identity: only reads with identical UMI sequences are grouped together. This strategy may be useful for evaluating
           data, but should generally be avoided as it will generate multiple UMI groups per original molecule in the presence
           of errors.
        2. Edit: reads are clustered into groups such that each read within a group has at least one other read in the group
           with <= edits differences and there are inter-group pairings with <= edits differences. Effective when there are
           small numbers of reads per UMI, but breaks down at very high coverage of UMIs.
        3. Adjacency: a version of the directed adjacency method described in umi_tools (http://dx.doi.org/10.1101/051755)
           that allows for errors between UMIs but only when there is a count gradient.
        4. Paired: similar to adjacency but for methods that produce template such that a read with A-B is related to but not
           identical to a read with B-A. Expects the UMI sequences to be stored in a single SAM tag separated by a hyphen (e.g.
           'ACGT-CCGG') and allows for one of the two UMIs to be absent (e.g. 'ACGT-' or '-ACGT'). The molecular IDs produced
           have more structure than for single UMI strategies and are of the form '{base}/{A|B}'. E.g. two UMI pairs would be
           mapped as follows AAAA-GGGG -> 1/A, GGGG-AAAA -> 1/B.
    env (str, optional): Conda environment with fgbio installed (name or path, Default: umi_tools)
    sh (bool, optional): combine output log files into a single file in working directory (Default: False)
    '''
    # Memory reporting
    memory_timer(reset=True)
    memories = []

    # Create output directory and .group_umis, family_hist, & grouping_metrics subdirectories for logs
    mkdir(os.path.join(out_dir,'.group_umis'))
    mkdir(os.path.join(out_dir,'family_hist'))
    mkdir(os.path.join(out_dir,'grouping_metrics'))

    # Iterate through BAM files in the directory
    for file in os.listdir(path=bam_dir):
        if file.endswith('.bam'):
            # Group BAM files by UMI using fgbio
            command = f'conda run {_env(env)} {env} fgbio GroupReadsByUmi -i {os.path.join(bam_dir,file)} -o {os.path.join(out_dir,file.replace(".bam",".grouped.bam"))} -s {strategy} -e {edits} -f {os.path.join(out_dir,"family_hist",file.replace(".bam",".family_hist.txt"))} -g {os.path.join(out_dir,"grouping_metrics",file.replace(".bam",".grouping_metrics.txt"))}'
            print(f"{command}")
            result = subprocess.run(f"{command}", shell=True, cwd='.', capture_output=True, text=True)
            
            # Print output/errors
            if result.stdout: print(f"output:\n{result.stdout}")
            if result.stderr: print(f"errors:\n{result.stderr}")

            # Memory reporting
            memories.append(memory_timer(task=f'fgbio GroupReadsByUmi: {file}'))
    
    # Memory reporting
    memories.append(memory_timer(task='group_umis()'))
    io.save(obj=pd.DataFrame(memories, columns=['Task','Memory, MB','Time, s']),
            file=os.path.join(out_dir,'.group_umis', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_memories.csv'))
    if sh == True: io.combine(in_dir=os.path.join(out_dir,'.group_umis'), out_dir='./group_umis', out_file=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}.log', suffixes=['.csv'])

def consensus_umis(bam_dir: str, out_dir: str='./consensus_umis', 
                   min_reads: int=1, env: str='umi_tools', sh: bool=False):
    '''
    consensus_umis(): generate consensus reads from grouped BAM files using fgbio
    
    Parameters:
    bam_dir (str): directory with grouped BAM files
    out_dir (str): output directory (Default: ./consensus_umis)
    min_reads (int, optional): minimum reads per UMI group to generate consensus (Default: 1)
    env (str, optional): Conda environment with fgbio installed (name or path, Default: umi_tools)
    sh (bool, optional): combine output log files into a single file in working directory (Default: False)
    '''
    # Memory reporting
    memory_timer(reset=True)
    memories = []

    # Create output directory and .consensus_umis subdirectory for logs
    mkdir(os.path.join(out_dir,'.consensus_umis'))

    # Iterate through grouped BAM files in the directory
    for file in os.listdir(path=bam_dir):
        if file.endswith('.grouped.bam'):
            # Generate consensus reads from grouped BAM files using fgbio
            command = f'conda run {_env(env)} {env} fgbio CallMolecularConsensusReads -i {os.path.join(bam_dir,file)} -o {os.path.join(out_dir,file.replace(".grouped.bam",".consensus.bam"))} -M {min_reads}'
            print(f"{command}")
            result = subprocess.run(f"{command}", shell=True, cwd='.', capture_output=True, text=True)
            
            # Print output/errors
            if result.stdout: print(f"output:\n{result.stdout}")
            if result.stderr: print(f"errors:\n{result.stderr}")

            # Memory reporting
            memories.append(memory_timer(task=f'fgbio CallMolecularConsensusReads: {file}'))

    # Memory reporting
    memories.append(memory_timer(task='consensus_umis()'))
    io.save(obj=pd.DataFrame(memories, columns=['Task','Memory, MB','Time, s']),
            file=os.path.join(out_dir,'.consensus_umis', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_memories.csv'))
    if sh == True: io.combine(in_dir=os.path.join(out_dir,'.consensus_umis'), out_dir='./consensus_umis', out_file=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}.log', suffixes=['.csv'])

def bam_to_fastq(bam_dir: str, out_dir: str='./bam_to_fastq', env: str='umi_tools', sh: bool=False):
    '''
    bam_to_fastq(): convert BAM files to FASTQ files using samtools

    Parameters:
    bam_dir (str): directory with BAM files
    out_dir (str): output directory (Default: ./bam_to_fastq)
    env (str, optional): Conda environment with samtools installed (name or path, Default: umi_tools)
    sh (bool, optional): combine output log files into a single file in working directory (Default: False)
    '''
    # Memory reporting
    memory_timer(reset=True)
    memories = []

    # Create output directory and .bam_to_fastq subdirectory for logs
    mkdir(os.path.join(out_dir,'.bam_to_fastq'))

    # Iterate through BAM files in the directory
    for file in os.listdir(path=bam_dir):
        if file.endswith('.bam'):
            # Convert BAM to FASTQ using samtools
            command = f'conda run {_env(env)} {env} samtools fastq -n {os.path.join(bam_dir,file)} > {os.path.join(out_dir,file.replace(".bam",".fastq"))}'
            print(f"{command}")
            result = subprocess.run(f"{command}", shell=True, cwd='.', capture_output=True, text=True)
            
            # Print output/errors
            if result.stdout: print(f"output:\n{result.stdout}")
            if result.stderr: print(f"errors:\n{result.stderr}")

            # Memory reporting
            memories.append(memory_timer(task=f'samtools fastq: {file}'))
    
    # Memory reporting
    memories.append(memory_timer(task='bam_to_fastq()'))
    io.save(obj=pd.DataFrame(memories, columns=['Task','Memory, MB','Time, s']),
            file=os.path.join(out_dir,'.bam_to_fastq', f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_memories.csv'))
    if sh == True: io.combine(in_dir=os.path.join(out_dir,'.bam_to_fastq'), out_dir='./bam_to_fastq', out_file=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}.log', suffixes=['.csv'])

# Supporting methods for plots
''' aa_props: dictionary of AA properties with citations (Generated by ChatGPT)
    -------------------------------------------------------------------------
    SOURCES FOR AMINO ACID BIOPHYSICAL PARAMETERS

    Hydrophobicity (Kyte–Doolittle):
    Kyte J, Doolittle RF. "A simple method for displaying the hydropathic
    character of a protein." J Mol Biol. 1982.

    Polarity (Zimmerman Polarity Index):
    Zimmerman JM, Eliezer N, Simha R. "The characterization of amino acids
    for protein chain folding and ion-binding." J Theor Biol. 1968.

    Van der Waals / Side-chain Volumes (Grantham volumes):
    Grantham R. "Amino acid difference formula to help explain protein 
    evolution." Science. 1974.

    pKa Values:
    From standard peptide pKa values:
        - T. E. Creighton, "Proteins: Structures and Molecular Properties"
        - EMBOSS pK matrices (amino acid side-chain pKa reference)
        - CRC Handbook of Chemistry and Physics

    pKa_C_term   = α-carboxyl group
    pKa_N_term   = α-amino group
    pKa_side_chain = only for ionizable residue side chains
    -------------------------------------------------------------------------
'''
aa_props = {
    # Acidic (large -> small)
    'E': {'name': 'Glutamic acid', 'hydrophobicity': -3.5, 'weight': 147.1,
          'polarity': 12.3, 'charge': 'negative', 'vdw_volume': 83,
          'pKa_C_term': 2.10, 'pKa_N_term': 9.47, 'pKa_side_chain': 4.07},

    'D': {'name': 'Aspartic acid', 'hydrophobicity': -3.5, 'weight': 133.1,
          'polarity': 13.0, 'charge': 'negative', 'vdw_volume': 54,
          'pKa_C_term': 1.99, 'pKa_N_term': 9.90, 'pKa_side_chain': 3.90},

    # Basic (large -> small)
    'K': {'name': 'Lysine', 'hydrophobicity': -3.9, 'weight': 146.2,
          'polarity': 11.3, 'charge': 'positive', 'vdw_volume': 119,
          'pKa_C_term': 2.16, 'pKa_N_term': 9.06, 'pKa_side_chain': 10.54},

    'R': {'name': 'Arginine', 'hydrophobicity': -4.5, 'weight': 174.2,
          'polarity': 10.5, 'charge': 'positive', 'vdw_volume': 124,
          'pKa_C_term': 1.82, 'pKa_N_term': 8.99, 'pKa_side_chain': 12.48},

    'H': {'name': 'Histidine', 'hydrophobicity': -3.2, 'weight': 155.2,
          'polarity': 10.4, 'charge': 'positive', 'vdw_volume': 96,
          'pKa_C_term': 1.80, 'pKa_N_term': 9.33, 'pKa_side_chain': 6.04},

    # Aromatic
    'W': {'name': 'Tryptophan', 'hydrophobicity': -0.9, 'weight': 204.2,
          'polarity': 5.4, 'charge': 'neutral', 'vdw_volume': 170,
          'pKa_C_term': 2.46, 'pKa_N_term': 9.41, 'pKa_side_chain': None},

    'F': {'name': 'Phenylalanine', 'hydrophobicity': 2.8, 'weight': 165.2,
          'polarity': 5.2, 'charge': 'neutral', 'vdw_volume': 132,
          'pKa_C_term': 2.20, 'pKa_N_term': 9.31, 'pKa_side_chain': None},

    # Aromatic & hydroxyl
    'Y': {'name': 'Tyrosine', 'hydrophobicity': -1.3, 'weight': 181.2,
          'polarity': 6.2, 'charge': 'neutral', 'vdw_volume': 136,
          'pKa_C_term': 2.20, 'pKa_N_term': 9.21, 'pKa_side_chain': 10.46},

    # Hydroxyl
    'S': {'name': 'Serine', 'hydrophobicity': -0.8, 'weight': 105.1,
          'polarity': 9.2, 'charge': 'neutral', 'vdw_volume': 32,
          'pKa_C_term': 2.19, 'pKa_N_term': 9.21, 'pKa_side_chain': None},

    'T': {'name': 'Threonine', 'hydrophobicity': -0.7, 'weight': 119.1,
          'polarity': 8.6, 'charge': 'neutral', 'vdw_volume': 61,
          'pKa_C_term': 2.09, 'pKa_N_term': 9.10, 'pKa_side_chain': None},

    # Amide
    'Q': {'name': 'Glutamine', 'hydrophobicity': -3.5, 'weight': 146.2,
          'polarity': 10.5, 'charge': 'neutral', 'vdw_volume': 85,
          'pKa_C_term': 2.17, 'pKa_N_term': 9.13, 'pKa_side_chain': None},

    'N': {'name': 'Asparagine', 'hydrophobicity': -3.5, 'weight': 132.1,
          'polarity': 11.6, 'charge': 'neutral', 'vdw_volume': 56,
          'pKa_C_term': 2.14, 'pKa_N_term': 8.72, 'pKa_side_chain': None},

    # Sulfur
    'C': {'name': 'Cysteine', 'hydrophobicity': 2.5, 'weight': 121.2,
          'polarity': 5.5, 'charge': 'neutral', 'vdw_volume': 55,
          'pKa_C_term': 1.92, 'pKa_N_term': 10.70, 'pKa_side_chain': 8.37},

    'M': {'name': 'Methionine', 'hydrophobicity': 1.9, 'weight': 149.2,
          'polarity': 5.7, 'charge': 'neutral', 'vdw_volume': 105,
          'pKa_C_term': 2.13, 'pKa_N_term': 9.28, 'pKa_side_chain': None},

    # Inflexible
    'P': {'name': 'Proline', 'hydrophobicity': -1.6, 'weight': 115.1,
          'polarity': 8.0, 'charge': 'neutral', 'vdw_volume': 32.5,
          'pKa_C_term': 1.95, 'pKa_N_term': 10.64, 'pKa_side_chain': None},

    # Branched
    'L': {'name': 'Leucine', 'hydrophobicity': 3.8, 'weight': 131.2,
          'polarity': 4.9, 'charge': 'neutral', 'vdw_volume': 111,
          'pKa_C_term': 2.33, 'pKa_N_term': 9.74, 'pKa_side_chain': None},

    'I': {'name': 'Isoleucine', 'hydrophobicity': 4.5, 'weight': 131.2,
          'polarity': 5.2, 'charge': 'neutral', 'vdw_volume': 111,
          'pKa_C_term': 2.32, 'pKa_N_term': 9.76, 'pKa_side_chain': None},

    'V': {'name': 'Valine', 'hydrophobicity': 4.2, 'weight': 117.1,
          'polarity': 5.9, 'charge': 'neutral', 'vdw_volume': 84,
          'pKa_C_term': 2.29, 'pKa_N_term': 9.74, 'pKa_side_chain': None},

    # Flexible
    'A': {'name': 'Alanine', 'hydrophobicity': 1.8, 'weight': 89.1,
          'polarity': 8.1, 'charge': 'neutral', 'vdw_volume': 31,
          'pKa_C_term': 2.35, 'pKa_N_term': 9.87, 'pKa_side_chain': None},

    'G': {'name': 'Glycine', 'hydrophobicity': -0.4, 'weight': 75.1,
          'polarity': 9.0, 'charge': 'neutral', 'vdw_volume': 3,
          'pKa_C_term': 2.35, 'pKa_N_term': 9.78, 'pKa_side_chain': None},

    # Stop codon
    '*': {'name': 'Stop', 'hydrophobicity': None, 'weight': None,
          'polarity': None, 'charge': None, 'vdw_volume': None,
          'pKa_C_term': None, 'pKa_N_term': None, 'pKa_side_chain': None},
}

def edit_change(df: pd.DataFrame, edit: str='Edit', aa_properties: list=[]) -> pd.DataFrame:
    ''' 
    edit_change(): split edit column to before, after, and amino acid number; determine aa property changes
    
    Parameters:
    df (dataframe): fastq outcomes dataframe
    edit (str, optional): edit column name (Default: 'Edit')
    aa_properties (list, optional): list of properties to include in labels (Default: None). Options: 'hydrophobicity', 'polarity', 'charge', 'vdw_volume', 'pKa_C_term', 'pKa_N_term', 'pKa_side_chain'

    Dependencies: pandas
    '''
    df = df[(df[edit].str.contains(',')==False) & # Isolate single AA changes
              (df[edit]!='WT')&(df[edit]!='Not WT')].reset_index(drop=True) # Remove WT & Not WT
    
    num_ls = [] # Extract edit information
    before_ls = []
    after_ls = []
    for edit in df[edit].to_list():
        num = int(re.findall(r'\d+', edit)[0])
        before = edit[:edit.find(str(num))]
        after = edit[edit.find(str(num))+len(str(num)):]
        num_ls.append(num)
        before_ls.append(before)
        after_ls.append(after)
    
    df['Before']=before_ls # Save edit information
    df['After']=after_ls
    df['AA Number']=num_ls

    basic = ['R', 'K', 'H'] # Organize data by conservation
    acidic = ['D', 'E']
    polar = ['S', 'T', 'Y', 'N', 'Q', 'C']
    nonpolar = ['A', 'V', 'L', 'I', 'M', 'F', 'W', 'P', 'G']
    
    change = []
    initial_aa = []
    resulting_aa = []
    if aa_properties is not None: 
        before_aa_prop_ls = []
        after_aa_prop_ls = []
    for (before,after) in t.zip_cols(df=df, cols=['Before','After']):

        if len(before)==1 and len(after)==1 and not bool(re.search(r"\d", after)): # Substitution (changed to)
            # Initial and resulting AA (only 1 substitution)
            initial_aa.append(before)
            resulting_aa.append(after)
            
            # Change
            if (before not in basic) and (after in basic): change.append('Basic')
            elif (before not in acidic) and (after in acidic): change.append('Acidic')
            elif (before not in polar) and (after in polar): change.append('Polar')
            elif (before not in nonpolar) and (after in nonpolar): change.append('Nonpolar')
            else: change.append('Conserved')
            if aa_properties is not None: 
                before_aa_prop_dc = dict()
                after_aa_prop_dc = dict()
                for prop in aa_properties:
                    if prop in aa_properties:
                        before_aa_prop_dc[prop] = aa_props[before][prop] if before in aa_props else before
                        after_aa_prop_dc[prop] = aa_props[after][prop] if after in aa_props else after
                    else:
                        print(f"Warning: '{prop}' not recognized. Skipping...")
                before_aa_prop_ls.append(before_aa_prop_dc)
                after_aa_prop_ls.append(after_aa_prop_dc)

        elif len(before)==1 and len(after)>1 and not bool(re.search(r"\d", after)): # Insertion (changed to)
            # Initial and resulting AA (only +1 insertion)
            if len(after)==2:
                initial_aa.append(before)
                resulting_aa.append(f'ins{after[1]}')
            else:                
                initial_aa.append(None)
                resulting_aa.append(None)

            # Change
            if after[-1] in basic: change.append('Basic')
            elif after[-1] in acidic: change.append('Acidic')
            elif after[-1] in polar: change.append('Polar')
            elif after[-1] in nonpolar: change.append('Nonpolar')
            else: change.append('Conserved')
            if aa_properties is not None:
                before_aa_prop_dc = dict()
                after_aa_prop_dc = dict()
                for prop in aa_properties:
                    if prop in aa_properties:
                        before_aa_prop_dc[prop] = ""
                        after_aa_prop_dc[prop] = aa_props[after[-1]][prop] if after[-1] in aa_props else after[-1]
                    else:
                        print(f"Warning: '{prop}' not recognized. Skipping...")
                before_aa_prop_ls.append(before_aa_prop_dc)
                after_aa_prop_ls.append(after_aa_prop_dc)

        elif len(before)>1 and len(after)==1 and not bool(re.search(r"\d", after)): # Deletion (removed... inverse)
            # Initial and resulting AA (only -1 deletion)
            if len(before)==2:
                initial_aa.append(before[0])
                resulting_aa.append('del')
            else:
                initial_aa.append(None)
                resulting_aa.append(None)
            
            # Change
            if before[0] in basic: change.append('Acidic')
            elif before[0] in acidic: change.append('Basic')
            elif before[0] in polar: change.append('Nonpolar')
            elif before[0] in nonpolar: change.append('Polar')
            else: change.append('Conserved')
            if aa_properties is not None: 
                before_aa_prop_dc = dict()
                after_aa_prop_dc = dict()
                for prop in aa_properties:
                    if prop in aa_properties:
                        before_aa_prop_dc[prop] = aa_props[before[0]][prop] if before[0] in aa_props else before[0]
                        after_aa_prop_dc[prop] = ""
                    else:
                        print(f"Warning: '{prop}' not recognized. Skipping...")
                before_aa_prop_ls.append(before_aa_prop_dc)
                after_aa_prop_ls.append(after_aa_prop_dc)
        
        else: # Complex (multiple changes)
            # Initial and resulting AA (not 1 substitution, +1 insertion, or -1 deletion)
            initial_aa.append(None)
            resulting_aa.append(None)

            # Change
            change.append('Complex')
            if aa_properties is not None: 
                before_aa_prop_ls.append({})
                after_aa_prop_ls.append({})

    df['Initial AA'] = initial_aa
    df['Resulting AA'] = resulting_aa
    df['Change'] = change
    if aa_properties is not None: 
        df['Before_AA_Properties'] = before_aa_prop_ls
        df['After_AA_Properties'] = after_aa_prop_ls
    return df

def make_label_info(label: str, before_aa_dict: dict, after_aa_dict: dict, 
                    patients: str=None, cancer_types: str=None, 
                    secondary_structure: str=None, uniprot_ptm: str=None, phosphositeplus: str=None,
                    protein_contacts: str=None, nucleic_contacts: str=None,
                    protein_neighbors: str=None, nucleic_neighbors: str=None,
                    font_size: int=16) -> str:
    '''
    make_label_info(): include additional info for labels including aa property changes and patient information
    
    Parameters:
    label (str): Label for the table
    before_aa_dict (dict): Dictionary of aa properties before the change
    after_aa_dict (dict): Dictionary of aa properties after the change
    patients (str, optional): Patient information to include in the label (Default: None)
    cancer_types (str, optional): Cancer type information to include in the label (Default: None)
    secondary_structure (str, optional): Secondary structure information to include in the label (Default: None)
    uniprot_ptm (str, optional): UniProt post-translational modification information to include in the label (Default: None)
    phosphositeplus (str, optional): PhosphoSitePlus post-translational modification information to include in the label (Default: None)
    protein_contacts (str, optional): PDB protein contact information to include in the label (Default: None)
    nucleic_contacts (str, optional): PDB nucleic acid contact information to include in the label (Default: None)
    protein_neighbors (str, optional): PDB protein neighbor information to include in the label (Default: None)
    nucleic_neighbors (str, optional): PDB nucleic acid neighbor information to include in the label (Default: None)
    font_size (int, optional): Font size for the label text (Default: 16)

    Dependencies: aa_props
    '''
    # Get union of AA property keys to be safe if dicts differ slightly
    keys = sorted(set(before_aa_dict.keys()) | set(after_aa_dict.keys()))
    
    # Create table rows for each AA property
    rows = []
    for k in keys:
        # Get before and after values, defaulting to "–" if not present
        bv = before_aa_dict.get(k, "–")
        av = after_aa_dict.get(k, "–")

        # Format key names
        if k == 'hydrophobicity': k = 'Hydrophobicity (Kyte–Doolittle)'
        elif k == 'polarity': k = 'Polarity (Zimmerman Index)'
        elif k == 'charge': k = 'Charge'
        elif k == 'pKa_C_term': k = 'pKa (C-terminal)'
        elif k == 'pKa_N_term': k = 'pKa (N-terminal)'
        elif k == 'pKa_side_chain': k = 'pKa (Side Chain)'
        elif k == 'vdw_volume': k = 'Van der Waals Volume (Å)'

        # Add row to HTML table
        rows.append(
            f"<tr>"
            f"<th style='padding:0px 0px; text-align:left;'>{k}</th>"
            f"<td style='padding:0px 4px;'>{bv}</td>"
            f"<td style='padding:0px 4px;'>{av}</td>"
            f"</tr>"
        )
    rows_html = "\n".join(rows)
    
    # Create full HTML text with AA property changes (table) and optional patient/cancer info
    text = f"""
<div style="background-color: rgba(255,255,255,1); padding:4px; border-radius:4px;">
  <table style='font-size:{font_size}px; border-collapse:collapse;'>
    <thead>
      <tr>
        <th style='padding:0px 0px; text-align:left;'>Property</th>
        <th style='padding:0px 4px;'>Before</th>
        <th style='padding:0px 4px;'>After</th>
      </tr>
    </thead>
    <tbody>
      <br><span style='font-size:{font_size}px'><b><u>{label}</u></b></span>
"""
    if patients is not None and cancer_types is not None:
        text += f"""<br><span style='font-size:{font_size}px'><b>Patients:</b> {int(patients)}</span>"""
        num = cancer_types.count(',') + 1
        if num <= 1:
            text += f"""<br><span style='font-size:{font_size}px'><b>Cancer Types:</b> {cancer_types}</span>"""
        else:
            text += f"""<br><span style='font-size:{font_size}px'><b>Cancer Types:</b> {','.join(cancer_types.split(',')[0:2])},</span>"""
            text += f"""<br><span style='font-size:{font_size}px'>{',<br>'.join(t.split_nth(','.join(cancer_types.split(',')[2:]), ',',2))}</span>"""
    if secondary_structure is not None:
        text += f"""<br><span style='font-size:{font_size}px'><b>2° Structure:</b> {secondary_structure}</span>"""
    if uniprot_ptm is not None:
        text += f"""<br><span style='font-size:{font_size}px'><b>PTM (UniProt):</b> {uniprot_ptm}</span>"""
    if phosphositeplus is not None:
        text += f"""<br><span style='font-size:{font_size}px'><b>PTM (PhosphoSitePlus [Refs]):</b> {phosphositeplus}</span>"""
    if protein_contacts is not None and isinstance(protein_contacts, str):
        num = protein_contacts.count('),') + 1
        if num <= 0:
            text += f"""<br><span style='font-size:{font_size}px'><b>AA Contacts:</b> {protein_contacts}</span>"""
        else:
            text += f"""<br><span style='font-size:{font_size}px'><b>AA Contacts:</b> {protein_contacts.split('),')[0]}),</span>"""
            text += f"""<br><span style='font-size:{font_size}px'>{'),<br>'.join(t.split_nth('),'.join(protein_contacts.split('),')[1:]), '),',2))}</span>"""
    if nucleic_contacts is not None and isinstance(nucleic_contacts, str):
        num = nucleic_contacts.count('),') + 1
        if any(base in nucleic_contacts for base in ['dA','dC','dG','dT']):
            if num <= 0:
                text += f"""<br><span style='font-size:{font_size}px'><b>DNA Contacts:</b> {nucleic_contacts}</span>"""
            else:
                text += f"""<br><span style='font-size:{font_size}px'><b>DNA Contact:</b> {nucleic_contacts.split('),')[0]}),</span>"""
                text += f"""<br><span style='font-size:{font_size}px'>{'),<br>'.join(t.split_nth('),'.join(nucleic_contacts.split('),')[1:]), '),',2))}</span>"""
        else:
            if num <= 0:
                text += f"""<br><span style='font-size:{font_size}px'><b>RNA Contacts:</b> {nucleic_contacts}</span>"""
            else:
                text += f"""<br><span style='font-size:{font_size}px'><b>RNA Contacts:</b> {nucleic_contacts.split('),')[0]}),</span>"""
                text += f"""<br><span style='font-size:{font_size}px'>{'),<br>'.join(t.split_nth('),'.join(nucleic_contacts.split('),')[1:]), '),',2))}</span>"""
    if protein_neighbors is not None and isinstance(protein_neighbors, str):
        num = protein_neighbors.count('),') + 1
        if num <= 0:
            text += f"""<br><span style='font-size:{font_size}px'><b>AA Neighbors (CoM):</b> {protein_neighbors}</span>"""
        else:
            text += f"""<br><span style='font-size:{font_size}px'><b>AA Neighbors (CoM):</b> {protein_neighbors.split('),')[0]}),</span>"""
            text += f"""<br><span style='font-size:{font_size}px'>{'),<br>'.join(t.split_nth('),'.join(protein_neighbors.split('),')[1:]), '),',3))}</span>"""
    if nucleic_neighbors is not None and isinstance(nucleic_neighbors, str):
        num = nucleic_neighbors.count('),') + 1
        if any(base in nucleic_neighbors for base in ['dA','dC','dG','dT']):
            if num <= 0:
                text += f"""<br><span style='font-size:{font_size}px'><b>DNA Neighbors (CoM):</b> {nucleic_neighbors}</span>"""
            else:
                text += f"""<br><span style='font-size:{font_size}px'><b>DNA Neighbors (CoM):</b> {nucleic_neighbors.split('),')[0]}),</span>"""
                text += f"""<br><span style='font-size:{font_size}px'>{'),<br>'.join(t.split_nth('),'.join(nucleic_neighbors.split('),')[1:]), '),',3))}</span>"""
        else:
            if num <= 0:
                text += f"""<br><span style='font-size:{font_size}px'><b>RNA Neighbors (CoM):</b> {nucleic_neighbors}</span>"""
            else:
                text += f"""<br><span style='font-size:{font_size}px'><b>RNA Neighbors (CoM):</b> {nucleic_neighbors.split('),')[0]}),</span>"""
                text += f"""<br><span style='font-size:{font_size}px'>{'),<br>'.join(t.split_nth('),'.join(nucleic_neighbors.split('),')[1:]), '),',3))}</span>"""

    text += f"""
      {rows_html}
    </tbody>
  </table>
</div>
"""
    return text

def add_label_info(df: pd.DataFrame, label: str='Edit', label_size: int=16, label_info: bool=True, 
                   aa_properties: bool | list=True, cBioPortal: str=None, only_clinical: bool=False, UniProt: str=None, 
                   PhosphoSitePlus: str=None, PDB_contacts: str=None, PDB_neighbors: str=None, DSSP: str=None, chain_id: str=None) -> pd.DataFrame:
    ''' 
    add_label_info(): AA properties for conservation (change to); plus additional info from cBioPortal, UniProt, PhosphoSitePlus, PDB if specified
    
    Parameters:
    df (dataframe): plot dataframe
    label (str, optional): label column name (Default: 'Edit'). Can't be None.
    label_size (int, optional): label font size (Default: 16)
    label_info (bool, optional): include additional info for labels if .html plot (Default: True)
    aa_properties (bool |list, optional): use aa_properties to format labels (Default: True). Options: True | False; ['hydrophobicity', 'polarity', 'charge', 'vdw_volume', 'pKa_C_term', 'pKa_N_term', 'pKa_side_chain']
    cBioPortal (str, optional): gene name (if saved to ~/.config/edms/cBioPortal_mutations) or file path for cBioPortal mutation data processed through edms.dat.cBioPortal.mutations()
    only_clinical (bool, optional): only include clinical mutations from cBioPortal (Default: False)
    UniProt (str, optional): UniProt accession (if saved to ~/.config/edms/UniProt) or file path for UniProt flat file. See edms.dat.uniprot.retrieve() or edms uniprot retrieve -h for more information.
    PhosphoSitePlus (str, optional): UniProt accession
    PDB_contacts (str, optional): PDB ID (if saved to ~/.config/edms/PDB) or file path for PDB structure file. See edms.dat.pdb.retrieve() or edms uniprot retrieve -h for more information.
    PDB_neighbors (str, optional): PDB ID (if saved to ~/.config/edms/PDB) or file path for PDB structure file. See edms.dat.pdb.retrieve() or edms uniprot retrieve -h for more information.
    DSSP (str, optional): PDB ID (if saved to ~/.config/edms/DSSP) or file path for DSSP file. See edms.dat.dssp.retrieve() or edms dssp retrieve -h for more information.
    chain_id (str, optional): PDB chain ID to use for neighbor calculations (Default: None)

    Dependencies: make_label_info(), pandas
    '''
    # Determine AA properties to include
    if isinstance(aa_properties, list) and len(aa_properties) == 1 and str(aa_properties[0]).lower() in ['true', 'false']:  # From CLI (i.e., -aa False)
        aa_properties = str(aa_properties[0]).lower() == 'true'
    elif isinstance(aa_properties, str) and aa_properties.lower() in ['true', 'false']:
        aa_properties = aa_properties.lower() == 'true'

    if aa_properties == True:
        aa_properties = ['hydrophobicity', 'polarity', 'charge', 'vdw_volume', 'pKa_side_chain']  # All except terminal pKa
    elif aa_properties == False:  # No AA properties
        aa_properties = None
    else:
        if any([prop not in ['hydrophobicity', 'polarity', 'charge', 'vdw_volume', 'pKa_C_term', 'pKa_N_term', 'pKa_side_chain'] for prop in aa_properties]):  # Validate list entries
            raise ValueError("aa_properties list can only contain: 'hydrophobicity', 'polarity', 'charge', 'vdw_volume', 'pKa_C_term', 'pKa_N_term', 'pKa_side_chain'")
    df = edit_change(df=df, edit=label, aa_properties=aa_properties)

    # Assign cBioPortal mutation & indications
    if cBioPortal is not None:
        # Load cBioPortal mutation data
        try: # from file path
            cBioPortal_df = io.get(pt=cBioPortal)
        except:
            try: # from config
                for cBioPortal_file in os.listdir(os.path.expanduser('~/.config/edms/cBioPortal_mutations/')):
                    if cBioPortal.lower() in cBioPortal_file.lower():
                        cBioPortal_df = io.get(pt=os.path.expanduser(f"~/.config/edms/cBioPortal_mutations/{cBioPortal_file}"))
                        break
            except:
                raise FileNotFoundError(f"cBioPortal mutation data file not found: {cBioPortal}.\nPlease provide a valid gene name (if saved to {os.path.expanduser('~/.config/edms/cBioPortal_mutations/')} or file path for cBioPortal mutation data processed through edms.dat.cBioPortal.mutations()")

        # Merge cBioPortal mutation data with volcano plot data
        cBioPortal_df.rename(columns={'counts':'Patients'}, inplace=True)
        df = pd.merge(df, cBioPortal_df[['Edit Change','Patients','Cancer Types']], how='left', left_on=label, right_on='Edit Change')
        df.fillna({'Patients':0, 'Cancer Types':'None'}, inplace=True)
        if only_clinical:
            df = df[df['Patients']!=0].reset_index(drop=True)

    # Assign UniProt secondary structure & PTMs
    if UniProt is not None:
        # Load UniProt flat file data
        try: # from filepath
            #UniProt_ss = uniprot.secondary_structure_from_flat_file(obj=UniProt)
            UniProt_ptms = uniprot.ptms_from_flat_file(obj=UniProt)
        except:
            try: # from config
                for UniProt_file in os.listdir(os.path.expanduser('~/.config/edms/UniProt/')):
                    if UniProt.lower() in UniProt_file.lower():
                        #UniProt_ss = uniprot.secondary_structure_from_flat_file(obj=f'{os.path.expanduser("~/.config/edms/UniProt")}/{UniProt_file}')
                        UniProt_ptms = uniprot.ptms_from_flat_file(obj=f'{os.path.expanduser("~/.config/edms/UniProt")}/{UniProt_file}')
                        break
            except:
                raise FileNotFoundError(f"UniProt flat file not found: {UniProt}.\nPlease provide a valid filename or UniProt accession (if saved to {os.path.expanduser('~/.config/edms/UniProt/')}) or file path for UniProt flat file. See edms.dat.uniprot.retrieve_flat_file() or edms uniprot retrieve -h for more information.")

        # Merge UniProt ptm data with volcano plot data
        ptms_ls = []
        for aa_num in df['AA Number']:
            # Find PTMs
            found_ptm = 0
            ptm = f""
            for start,end,desc in t.zip_cols(df=UniProt_ptms, cols=['start','end','normalized_description']):
                if aa_num>=start and aa_num<=end:
                    ptm += f"{desc}; "
                    found_ptm += 1
                    break
            ptms_ls.append(ptm[:-2] if found_ptm>0 else None)

        df['UniProt PTM'] = ptms_ls
    
    # Assign PhosphoSitePlus PTMs
    if PhosphoSitePlus is not None:
        # Load PhosphoSitePlus file & filter for specified UniProt accession
        PhosphoSitePlus_ptms = load_resource_csv(filename='PhosphoSitePlus.csv')
        PhosphoSitePlus_ptms = PhosphoSitePlus_ptms[PhosphoSitePlus_ptms['ACC_ID']==PhosphoSitePlus].reset_index(drop=True)
        if PhosphoSitePlus_ptms.empty:
            print(f"Warning: No PhosphoSitePlus data found. Check UniProt accession: {PhosphoSitePlus}")
        
        # Merge PhosphoSitePlus ptm data with volcano plot data
        ptms_ls = []
        for aa_num in df['AA Number']:
            
            # Find PTMs
            found_ptm = 0
            ptm = f""
            for start,end,desc,ref in t.zip_cols(df=PhosphoSitePlus_ptms, cols=['start','end','normalized_description', 'references']):
                if aa_num==start or aa_num==end:
                    ptm += f"{desc} [{ref}]; "
                    found_ptm += 1
                    break
            ptms_ls.append(ptm[:-2] if found_ptm>0 else None)
        
        df['PhosphoSitePlus PTM'] = ptms_ls
    
    # Assign PDB structure contacts
    if PDB_contacts is not None:
        # Load PDB structure data
        try: # from filepath
            protein_contacts = pdb.compute_residue_contacts(PDB_contacts, "protein", "protein")
            nucleic_contacts = pdb.compute_residue_contacts(PDB_contacts, "nucleic", "nucleic", exclude_backbone_backbone=False)
        except:
            try: # from config
                for PDB_contacts_file in os.listdir(os.path.expanduser('~/.config/edms/PDB/')):
                    if PDB_contacts.lower() in PDB_contacts_file.lower() and PDB_contacts_file.endswith('.pdb'):
                        protein_contacts = pdb.compute_residue_contacts(f'{os.path.expanduser("~/.config/edms/PDB")}/{PDB_contacts_file}', "protein", "protein")
                        nucleic_contacts = pdb.compute_residue_contacts(f'{os.path.expanduser("~/.config/edms/PDB")}/{PDB_contacts_file}', "nucleic", "nucleic", exclude_backbone_backbone=False)
                        break
            except:
                raise FileNotFoundError(f"PDB file with .pdb extension was not found: {PDB_contacts_file}.\nPlease provide a valid filename or PDB id (if saved to {os.path.expanduser('~/.config/edms/PDB/')}) or file path for PDB structure file")
        
        # Merge PDB structure data with volcano plot data
        protein_contacts_ls = []
        nucleic_contacts_ls = []
        for aa_num in df['AA Number']:

            # Find protein neighbors
            protein_contacts_aa_num = protein_contacts[protein_contacts['query_resid']==aa_num]
            protein_contacts_aa_num_text = ', '.join([f'({protein_contacts_aa_num['query_atom'].values[i]}➔{protein_contacts_aa_num['partner_atom'].values[i]}, {SeqUtils.seq1(protein_contacts_aa_num['partner_resname'].values[i])}{protein_contacts_aa_num['partner_resid'].values[i]}, {protein_contacts_aa_num['min_atom_distance'].values[i]:.1f} Å)' for i in range(len(protein_contacts_aa_num))])
            if protein_contacts_aa_num_text=='':
                protein_contacts_ls.append(None)
            else:
                protein_contacts_ls.append(protein_contacts_aa_num_text)
            
            # Find nucleic neighbors
            nucleic_contacts_aa_num = nucleic_contacts[nucleic_contacts['query_resid']==aa_num]
            nucleic_contacts_aa_num_text = ', '.join([f'({nucleic_contacts_aa_num['query_atom'].values[i]}➔{nucleic_contacts_aa_num['partner_atom'].values[i]}, {nucleic_contacts_aa_num['partner_resname'].values[i].replace('D','d')}{nucleic_contacts_aa_num['partner_resid'].values[i]}, {nucleic_contacts_aa_num['min_atom_distance'].values[i]:.1f} Å)' for i in range(len(nucleic_contacts_aa_num))])
            if nucleic_contacts_aa_num_text=='':
                nucleic_contacts_ls.append(None)
            else:
                nucleic_contacts_ls.append(nucleic_contacts_aa_num_text)

        df['AA Contacts'] = protein_contacts_ls
        df['DNA Contacts'] = nucleic_contacts_ls

    # Assign PDB structure neighbors
    if PDB_neighbors is not None:
        # Load PDB structure data
        try: # from filepath
            protein_neighbors = pdb.compute_residue_neighbors(PDB_neighbors, "protein", "protein")
            nucleic_neighbors = pdb.compute_residue_neighbors(PDB_neighbors, "nucleic", "nucleic")
        except:
            try: # from config
                for PDB_neighbors_file in os.listdir(os.path.expanduser('~/.config/edms/PDB/')):
                    if PDB_neighbors.lower() in PDB_neighbors_file.lower() and PDB_neighbors_file.endswith('.pdb'):
                        protein_neighbors = pdb.compute_residue_neighbors(f'{os.path.expanduser("~/.config/edms/PDB")}/{PDB_neighbors_file}', "protein", "protein")
                        nucleic_neighbors = pdb.compute_residue_neighbors(f'{os.path.expanduser("~/.config/edms/PDB")}/{PDB_neighbors_file}', "nucleic", "nucleic")
                        break
            except:
                raise FileNotFoundError(f"PDB file with .pdb extension was not found: {PDB_neighbors_file}.\nPlease provide a valid filename or PDB id (if saved to {os.path.expanduser('~/.config/edms/PDB/')}) or file path for PDB structure file")

        # Merge PDB structure data with volcano plot data
        protein_neighbors_ls = []
        nucleic_neighbors_ls = []
        for aa_num in df['AA Number']:

            # Find protein neighbors
            protein_neighbors_aa_num = protein_neighbors[protein_neighbors['query_resid']==aa_num]
            protein_neighbors_aa_num_text = ', '.join([f'{SeqUtils.seq1(protein_neighbors_aa_num['partner_resname'].values[i])}{protein_neighbors_aa_num['partner_resid'].values[i]} ({protein_neighbors_aa_num['distance'].values[i]:.1f} Å)' for i in range(len(protein_neighbors_aa_num))])
            if protein_neighbors_aa_num_text=='':
                protein_neighbors_ls.append(None)
            else:
                protein_neighbors_ls.append(protein_neighbors_aa_num_text)
            
            # Find nucleic neighbors
            nucleic_neighbors_aa_num = nucleic_neighbors[nucleic_neighbors['query_resid']==aa_num]
            nucleic_neighbors_aa_num_text = ', '.join([f'{nucleic_neighbors_aa_num['partner_resname'].values[i].replace('D','d')}{nucleic_neighbors_aa_num['partner_resid'].values[i]} ({nucleic_neighbors_aa_num['distance'].values[i]:.1f} Å)' for i in range(len(nucleic_neighbors_aa_num))])
            if nucleic_neighbors_aa_num_text=='':
                nucleic_neighbors_ls.append(None)
            else:
                nucleic_neighbors_ls.append(nucleic_neighbors_aa_num_text)

        df['AA Neighbors'] = protein_neighbors_ls
        df['DNA Neighbors'] = nucleic_neighbors_ls

    if DSSP is not None and chain_id is not None:
        # Load DSSP data
        try: # from filepath
            secondary_structure = dssp.parse_segments(DSSP, chain_id=chain_id)
        except:
            try: # from config
                for DSSP_file in os.listdir(os.path.expanduser('~/.config/edms/DSSP/')):
                    if DSSP.lower() in DSSP_file.lower() and DSSP_file.endswith('.dssp'):
                        secondary_structure = dssp.parse_segments(f'{os.path.expanduser("~/.config/edms/DSSP")}/{DSSP_file}', chain_id=chain_id)
                        break
            except:
                raise FileNotFoundError(f"DSSP file not found: {DSSP_file}.\nPlease provide a valid filename or DSSP/PDB id (if saved to {os.path.expanduser('~/.config/edms/DSSP/')}) or file path for DSSP structure file")
        
        secondary_structure_ls = []
        for aa_num in df['AA Number']:
            found = False
            for start,end,name in t.zip_cols(df=secondary_structure, cols=['start','end','ss_name']):
                if aa_num>=start and aa_num<=end:
                    secondary_structure_ls.append(name)
                    found = True
                    break
            if found==False:
                secondary_structure_ls.append("unresolved")
        
        df['2° structure'] = secondary_structure_ls

    # Make label_info
    if label_info == True:

        # Temporarily make None columns that don't exist
        if aa_properties is None:
            df['Before_AA_Properties'] = [{} for _ in range(len(df))]
            df['After_AA_Properties'] = [{} for _ in range(len(df))]
        if cBioPortal is None:
            df['Patients'] = [None]*len(df)
            df['Cancer Types'] = [None]*len(df)
        if UniProt is None:
            df['UniProt PTM'] = [None]*len(df)
        if PhosphoSitePlus is None:
            df['PhosphoSitePlus PTM'] = [None]*len(df)
        if PDB_contacts is None:
            df['AA Contacts'] = [None]*len(df)
            df['DNA Contacts'] = [None]*len(df)
        if PDB_neighbors is None:
            df['AA Neighbors'] = [None]*len(df)
            df['DNA Neighbors'] = [None]*len(df)
        if DSSP is None or chain_id is None:
            df['2° structure'] = [None]*len(df)
        
        # Make label info based on available data
        df[f'{label}_info'] = [make_label_info(label, before, after, patients, cancers, structure, uniprot_ptm, phosphositeplus_ptm, protein_contacts, nucleic_contacts,protein_neighbors, nucleic_neighbors, font_size=label_size) 
                                for label, before, after, patients, cancers, structure, uniprot_ptm, phosphositeplus_ptm, protein_contacts, nucleic_contacts, protein_neighbors, nucleic_neighbors in 
                                t.zip_cols(df=df, cols=[label,'Before_AA_Properties','After_AA_Properties','Patients','Cancer Types','2° structure','UniProt PTM','PhosphoSitePlus PTM','AA Contacts','DNA Contacts','AA Neighbors','DNA Neighbors'])]
        
        # Remove temporary None columns
        if aa_properties is None:
            df.drop(columns=['Before_AA_Properties','After_AA_Properties'], inplace=True)
        if cBioPortal is None:
            df.drop(columns=['Patients','Cancer Types'], inplace=True)
        if UniProt is None:
            df.drop(columns=['UniProt PTM'], inplace=True)
        if PhosphoSitePlus is None:
            df.drop(columns=['PhosphoSitePlus PTM'], inplace=True)
        if PDB_contacts is None:
            df.drop(columns=['AA Contacts','DNA Contacts'], inplace=True)
        if PDB_neighbors is None:
            df.drop(columns=['AA Neighbors','DNA Neighbors'], inplace=True)
        if DSSP is None or chain_id is None:
            df.drop(columns=['2° structure'], inplace=True)

    if DSSP is None or chain_id is None:
        return df
    else:
        return df,secondary_structure

# Plot methods
def cat(graph: str, df: pd.DataFrame | str, x: str='', y: str='', cats_order: list = None, cats_exclude: list|str = None, cols: str=None, cols_order: list=None, cols_exclude: list|str=None, PDB_pt: str=None, line: float | list[float] = None,
        facetx: str = None, facety: str = None, facetx_order: list = None, facety_order: list = None, subplot_titles: str | list = 'facet_values',
        file: str=None, palette_or_cmap: str | list | dict | mcolors.Colormap='colorblind', palette_shift: int=0, alpha: float=1.0, dodge: bool=True, jitter: bool=True, size: float=5, edgecol: str='black', lw: int=1, errorbar: str = 'sd', errwid: int = 1, errcap: float = 0.1,
        figsize: tuple=(6,6), title: str='', title_size: int = 12, title_weight: str='bold', title_font: str='Arial',
        x_axis: str='', x_axis_size=12, x_axis_weight: str='bold', x_axis_font: str='Arial', x_axis_scale: str='linear', x_axis_dims: tuple | list[tuple]=(0,0), x_axis_pad: int=None, x_ticks_size: int = 12, x_ticks_rot: int=0, x_ticks_font: str='Arial', x_ticks: list=[],
        y_axis: str='', y_axis_size=12, y_axis_weight: str='bold', y_axis_font: str='Arial', y_axis_scale: str='linear', y_axis_dims: tuple | list[tuple]=(0,0), y_axis_pad: int=None, y_ticks_size: int = 12, y_ticks_rot: int=0, y_ticks_font: str='Arial', y_ticks: list=[],
        legend_title: str='', legend_title_size: int=12, legend_title_weight: str='bold', legend_size: int = 12, legend_bbox_to_anchor=(1,1), legend_loc: str='upper left', legend_items: tuple=(0,0), legend_ncol: int=1, legend_mode: str='figure',
        legend_columnspacing: int=0, legend_handletextpad: float=0.5, legend_labelspacing: float=0.5, legend_borderpad: float=0.5, legend_handlelength: float=1, html_size_multiplier: float=1.5,
        dpi: int=0, transparent: bool=True, show: bool=True, space_capitalize: bool=True,
        **kwargs):
    ''' 
    cat: creates categorical graphs
    
    Parameters:
    graph (str): graph type (bar, box, violin, swarm, strip, point, count, bar_strip, box_strip, violin_strip, bar_swarm, box_swarm, violin_swarm)
    df (dataframe | str): pandas dataframe (or file path)
    x (str, optional): x-axis column name
    y (str, optional): y-axis column name
    cats_order (list, optional): category column values order (x- or y-axis)
    cats_exclude (list | str, optional): category column values exclude (x- or y-axis)
    cols (str, optional): color column name
    cols_order (list, optional): color column values order
    cols_exclude (list | str, optional): color column values exclude
    PDB_pt (str, optional): PDB ID (if saved to ~/.config/edms/PDB) or file path for PDB structure file. See edms.dat.pdb.retrieve() or edms uniprot retrieve -h for more information.
    line (float | list[float], optional): add horizontal line(s) at y value(s) or vertical line(s) at x value(s)
    facetx (str, optional): column name for facet columns (creates one subplot per category in this column, arranged in separate columns)
    facety (str, optional): column name for facet rows (creates one subplot per category in this column, arranged in separate rows)
    facetx_order (list, optional): order of facet columns
    facety_order (list, optional): order of facet rows
    subplot_titles (str | list, optional): Subplot titles can be set to facet values (Default: 'facet_values'), facet labels with values ('facet_labels'), custom titles (must provide same number of titles as subplots), or none
    file (str, optional): output plot file path
    palette_or_cmap (str | list | dict | Colormap, optional): seaborn palette name, matplotlib color map
                                                            (name or object), list of colors, or {category: color} dictionary
    palette_shift (int, optional): shift palette_or_cmap colors by n (Default: 0; i.e., 1 starts at the 2nd color & -1 shifts the other direction)
    alpha (float, optional): Alpha (transparency) for scatter points (0 to 1)
    dodge (bool, optional): whether to separate points by color category
    jitter (bool, optional): whether to add jitter to points (for strip plots)
    size (float, optional): Marker size for scatter points
    edgecol (str, optional): point edge color
    lw (int, optional): line width
    errorbar (str, optional): error bar type (sd)
    errwid (int, optional): error bar line width
    errcap (int, optional): error bar cap line width
    figsize (tuple, optional): figure size
    title (str, optional): plot title
    title_size (int, optional): plot title font size
    title_weight (str, optional): plot title bold, italics, etc.
    title_font (str, optional): plot title font
    x_axis (str, optional): x-axis name
    x_axis_size (int, optional): x-axis name font size
    x_axis_weight (str, optional): x-axis name bold, italics, etc.
    x_axis_font (str, optional): x-axis font
    x_axis_scale (str, optional): x-axis scale linear, log, etc.
    x_axis_dims (tuple | list[tuple], optional): x-axis dimensions (start, end); a list sets 1 per facetx column or 1 per panel (row-major), where (0,0) autoscales
    x_axis_pad (int, optional): x-axis label padding
    x_ticks_size (int, optional): x-axis ticks font size
    x_ticks_rot (int, optional): x-axis ticks rotation
    x_ticks_font (str, optional): x-ticks font
    x_ticks (list, optional): x-axis tick values
    y_axis (str, optional): y-axis name
    y_axis_size (int, optional): y-axis name font size
    y_axis_weight (str, optional): y-axis name bold, italics, etc.
    y_axis_font (str, optional): y-axis font
    y_axis_scale (str, optional): y-axis scale linear, log, etc.
    y_axis_dims (tuple | list[tuple], optional): y-axis dimensions (start, end); a list sets 1 per facety row or 1 per panel (row-major), where (0,0) autoscales
    y_axis_pad (int, optional): y-axis label padding
    y_ticks_size (int, optional): y-axis ticks font size
    y_ticks_rot (int, optional): y-axis ticks rotation
    y_ticks_font (str, optional): y_ticks font
    y_ticks (list, optional): y-axis tick values
    legend_title (str, optional): legend title
    legend_title_size (str, optional): legend title font size
    legend_title_weight (str, optional): legend title bold, italics, etc.
    legend_size (str, optional): legend font size
    legend_bbox_to_anchor (tuple, optional): coordinates for bbox anchor
    legend_loc (str): legend location
    legend_items (tuple, optional): legend items to show (start, end)
    legend_ncol (tuple, optional): # of columns
    legends_items (tuple, optional): legend items to show (start, end)
    legend_mode (str, optional): legend mode (options: "figure", "first", "none")
    legend_columnspacing (int, optional): space between columns (Default: 0; only for html plots)
    legend_handletextpad (float, optional): space between marker and text (Default: 0.5; only for html plots)
    legend_labelspacing (float, optional): vertical space between entries (Default: 0.5; only for html plots)
    legend_borderpad (float, optional): padding inside legend box (Default: 0.5; only for html plots)
    legend_handlelength (float, optional): marker length (Default: 1; only for html plots)
    html_size_multiplier (float, optional): legend size multiplier for html plots (Default: 1.0)
    dpi (int, optional): dots per inch for saving the plot
    transparent (bool, optional): whether to make the background transparent when saving the plot (Default: True)
    show (bool, optional): show plot (Default: True)
    space_capitalize (bool, optional): use re_un_cap() method when applicable (Default: True)
    
    Dependencies: os, matplotlib, seaborn, & plot
    '''
    # Get dataframe from file path if needed
    if type(df)==str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    # Sort data by genotype position
    if cats_order is None:
        cats = ''
        if x!='': # Check that x column is numeric
            if df[x].apply(lambda row: isinstance(row, (int, float))).all()==True: 
                cats = y
        if y!='' and cats=='': # Check that y column is numeric
            if df[y].apply(lambda row: isinstance(row, (int, float))).all()==True: 
                cats = x
        if cats=='': pass # No numeric column found
        genotypes = list(df[cats].value_counts().keys())
        positions = list()
        for geno in genotypes:
            numbers = re.findall(r'\d+\.?\d*', geno)
            if 'Edit' == geno: positions.append(1000002) # Places Edit near the end
            elif 'Indel' == geno: positions.append(1000003) # Places Indel near the end
            elif 'Not WT' == geno: positions.append(1000004) # Places Not WT near the end
            elif 'WT' == geno: positions.append(1000005) # Places WT at the end
            else:
                if len(numbers)==0: positions.append(1000000) # If no numbers found, place near the end
                else: positions.append(sum([float(n) for n in numbers])/len(numbers))
        assign = pd.DataFrame({'positions':positions,
                               'genotypes':genotypes})
        cols_order = list(assign.sort_values(by='positions')['genotypes'])

    p.cat(graph=graph,df=df,x=x,y=y,cats_order=cats_order,cats_exclude=cats_exclude,cols=cols,cols_order=cols_order,cols_exclude=cols_exclude,PDB_pt=PDB_pt,line=line,
          facetx=facetx,facety=facety,facetx_order=facetx_order,facety_order=facety_order,subplot_titles=subplot_titles,
          file=file,palette_or_cmap=palette_or_cmap,palette_shift=palette_shift,alpha=alpha,dodge=dodge,jitter=jitter,size=size,edgecol=edgecol,lw=lw,errorbar=errorbar,errwid=errwid,errcap=errcap,
          figsize=figsize,title=title,title_size=title_size,title_weight=title_weight,title_font=title_font,
          x_axis=x_axis,x_axis_size=x_axis_size,x_axis_weight=x_axis_weight,x_axis_font=x_axis_font,x_axis_scale=x_axis_scale,x_axis_dims=x_axis_dims,x_axis_pad=x_axis_pad,x_ticks_size=x_ticks_size,x_ticks_rot=x_ticks_rot,x_ticks_font=x_ticks_font,x_ticks=x_ticks,
          y_axis=y_axis,y_axis_size=y_axis_size,y_axis_weight=y_axis_weight,y_axis_font=y_axis_font,y_axis_scale=y_axis_scale,y_axis_dims=y_axis_dims,y_axis_pad=y_axis_pad,y_ticks_size=y_ticks_size,y_ticks_rot=y_ticks_rot,y_ticks_font=y_ticks_font,y_ticks=y_ticks,
          legend_title=legend_title,legend_title_size=legend_title_size,legend_title_weight=legend_title_weight,legend_size=legend_size,legend_bbox_to_anchor=legend_bbox_to_anchor,legend_loc=legend_loc,legend_items=legend_items,legend_ncol=legend_ncol,legend_mode=legend_mode,
          legend_columnspacing=legend_columnspacing,legend_handletextpad=legend_handletextpad,legend_labelspacing=legend_labelspacing,legend_borderpad=legend_borderpad,legend_handlelength=legend_handlelength,html_size_multiplier=html_size_multiplier,
          dpi=dpi,transparent=transparent,show=show,space_capitalize=space_capitalize,**kwargs)

def stack(df: pd.DataFrame | str, x: str='fastq_file', y: str='fraction', cols: str='Edit', cutoff_group: str='fastq_file', cutoff_value: float=0, cutoff_keep: bool=True, 
          cols_order: list=[], x_order: list=[], facetx: str = None, facety: str = None, facetx_order: list = None, facety_order: list = None, subplot_titles: str | list = 'facet_values', PDB_pt: str=None,
          file: str=None, palette_or_cmap: str | list | dict | mcolors.Colormap='tab20', palette_shift: int=0, repeats: int=1, errcap: int=4, vertical: bool=True,
          figsize: tuple=(6,6), title: str='Editing Outcomes', title_size: int = 12, title_weight: str='bold', title_font: str='Arial',
          x_axis: str='', x_axis_size: int=12, x_axis_weight: str='bold', x_axis_font: str='Arial', x_axis_pad: int=None, x_ticks_size: int = 12, x_ticks_rot: int=0, x_ticks_font: str='Arial',
          y_axis: str='', y_axis_size: int=12, y_axis_weight: str='bold', y_axis_font: str='Arial', y_axis_dims: tuple | list[tuple]=(0,0), y_axis_pad: int=None, y_ticks_size: int = 12, y_ticks_rot: int=0, y_ticks_font: str='Arial',
          legend_title: str='', legend_title_size: int=12, legend_title_weight: str='bold', legend_size: int=12,legend_bbox_to_anchor: tuple=(1,1), legend_loc: str='upper left', legend_ncol: int=1, legend_mode: str = "figure",
          legend_columnspacing: int=0, legend_handletextpad: float=0.5, legend_labelspacing: float=0.5, legend_borderpad: float=0.5, legend_handlelength: float=1, html_size_multiplier: float=1.5,
          dpi: int=0, transparent: bool=True, show: bool=True, space_capitalize: bool=True, **kwargs):
    ''' 
    stack(): creates stacked bar plot

    Parameters:
    df (dataframe | str): pandas dataframe (or file path)
    x (str, optional): x-axis column name (Default: 'fastq_file')
    y (str, optional): y-axis column name (Default: 'fraction')
    cols (str, optional): color column name (Default: 'Edit')
    cutoff_group (str, optional): column name to group by when applying cutoff (Default: 'fastq_file')
    cutoff_value (float, optional): y-axis values needs be greater than (Default: 0)
    cutoff_keep (bool, optional): keep cutoff group even if below cutoff (Default: True)
    cols_order (list, optional): color column values order
    x_order (list, optional): x-axis column values order
    facetx (str, optional): column name for x-axis faceting
    facety (str, optional): column name for y-axis faceting
    facetx_order (list, optional): order of x-axis facet values
    facety_order (list, optional): order of y-axis facet values
    subplot_titles (str | list, optional): Subplot titles can be set to facet values (Default: 'facet_values'), facet labels with values ('facet_labels'), custom titles (must provide same number of titles as subplots), or none
    PDB_pt (str, optional): PDB ID (if saved to ~/.config/edms/PDB) or file path for PDB structure file. See edms.dat.pdb.retrieve() or edms uniprot retrieve -h for more information.
    file (str, optional): output plot file path
    palette_or_cmap (str | list | dict | Colormap, optional): seaborn palette name, matplotlib color map
                                                            (name or object), list of colors, or {category: color} dictionary
    palette_shift (int, optional): shift palette_or_cmap colors by n (Default: 0; i.e., 1 starts at the 2nd color & -1 shifts the other direction)
    repeats (int, optional): number of color palette or map repeats (Default: 1)
    errcap (int, optional): error bar cap line width
    vertical (bool, optional): vertical orientation; otherwise horizontal (Default: True)
    figsize (tuple, optional): figure size
    title (str, optional): plot title
    title_size (int, optional): plot title font size
    title_weight (str, optional): plot title bold, italics, etc.
    title_font (str, optional): plot title font
    x_axis (str, optional): x-axis name
    x_axis_size (int, optional): x-axis name font size
    x_axis_weight (str, optional): x-axis name bold, italics, etc.
    x_axis_font (str, optional): x-axis font
    x_axis_pad (int, optional): x-axis label padding
    x_ticks_size (int, optional): x-axis ticks font size
    x_ticks_rot (int, optional): x-axis ticks rotation
    x_ticks_font (str, optional): x-ticks font
    y_axis (str, optional): y-axis name
    y_axis_size (int, optional): y-axis name font size
    y_axis_weight (str, optional): y-axis name bold, italics, etc.
    y_axis_font (str, optional): y-axis font
    y_axis_dims (tuple | list[tuple], optional): y-axis dimensions (start, end); a list sets 1 per facety row or 1 per panel (row-major), where (0,0) autoscales
    y_axis_pad (int, optional): y-axis label padding
    y_ticks_size (int, optional): y-axis ticks font size
    y_ticks_rot (int, optional): y-axis ticks rotation
    y_ticks_font (str, optional): y-ticks font
    legend_title (str, optional): legend title
    legend_title_size (str, optional): legend title font size
    legend_title_weight (str, optional): legend title bold, italics, etc.
    legend_size (str, optional): legend font size
    legend_bbox_to_anchor (tuple, optional): coordinates for bbox anchor
    legend_loc (str): legend location
    legend_ncol (tuple, optional): # of columns
    legend_mode (str, optional): legend mode (options: "figure", "first", "none")
    legend_columnspacing (int, optional): space between columns (Default: 0; only for html plots)
    legend_handletextpad (float, optional): space between marker and text (Default: 0.5; only for html plots)
    legend_labelspacing (float, optional): vertical space between entries (Default: 0.5; only for html plots)
    legend_borderpad (float, optional): padding inside legend box (Default: 0.5; only for html plots)
    legend_handlelength (float, optional): marker length (Default: 1; only for html plots)
    html_size_multiplier (float, optional): legend size multiplier for html plots (Default: 1.0)
    dpi (int, optional): dots per inch for saving the plot
    transparent (bool, optional): whether to make the background transparent when saving the plot (Default: True)
    show (bool, optional): show plot (Default: True)
    space_capitalize (bool, optional): use re_un_cap() method when applicable (Default: True)
    
    Dependencies: re, os, pandas, numpy, matplotlib.pyplot & plot
    '''
    # Get dataframe from file path if needed
    if type(df)==str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    # Omit smaller than cutoff and convert it to <cutoff
    if cutoff_group in df.columns and cutoff_value>0: # If cutoff group and value specified
        df_cut=df[df[y]>=cutoff_value]
        if cutoff_keep==True: # Keep cutoff group even if below cutoff
            df_other=df[df[y]<cutoff_value]
            for group in list(df_other[cutoff_group].value_counts().keys()):
                df_temp = df_other[df_other[cutoff_group]==group]
                df_temp[y]=sum(df_temp[y])
                df_temp[cols]=f'<{cutoff_value}'
                df_cut = pd.concat([df_cut,df_temp.iloc[:1]])
    else: # Otherwise use full dataframe
        df_cut=df

    # Sort pivot table columns by genotype position
    if cols_order==[]:
        genotypes = list(df_cut[cols].value_counts().keys())
        positions = list()
        for geno in genotypes:
            numbers = re.findall(r'\d+\.?\d*', geno)
            if geno==f'<{cutoff_value}':positions.append(1000001) # Places <cutoff near the end
            elif 'Edit' == geno: positions.append(1000002) # Places Edit near the end
            elif 'Indel' == geno: positions.append(1000003) # Places Indel near the end
            elif 'Not WT' == geno: positions.append(1000004) # Places Not WT near the end
            elif 'WT' == geno: positions.append(1000005) # Places WT at the end
            else:
                if len(numbers)==0: positions.append(1000000) # If no numbers found, place near the end
                else: positions.append(sum([float(n) for n in numbers])/len(numbers))
        assign = pd.DataFrame({'positions':positions,
                               'genotypes':genotypes})
        cols_order = list(assign.sort_values(by='positions')['genotypes'])

    # Make stacked barplot
    p.stack(df=df_cut,x=x,y=y,cols=cols,cutoff_group=cutoff_group,cutoff_value=0,cutoff_keep=cutoff_keep,cols_order=cols_order,x_order=x_order,facetx=facetx,facety=facety,facetx_order=facetx_order,facety_order=facety_order,subplot_titles=subplot_titles,
            file=file,palette_or_cmap=palette_or_cmap,palette_shift=palette_shift,repeats=repeats,errcap=errcap,vertical=vertical,
            figsize=figsize,title=title,title_size=title_size,title_weight=title_weight,title_font=title_font,
            x_axis=x_axis,x_axis_size=x_axis_size,x_axis_weight=x_axis_weight,x_axis_font=x_axis_font,x_axis_pad=x_axis_pad,x_ticks_size=x_ticks_size,x_ticks_rot=x_ticks_rot,x_ticks_font=x_ticks_font,
            y_axis=y_axis,y_axis_size=y_axis_size,y_axis_weight=y_axis_weight,y_axis_font=y_axis_font,y_axis_dims=y_axis_dims,y_axis_pad=y_axis_pad,y_ticks_size=y_ticks_size,y_ticks_rot=y_ticks_rot,y_ticks_font=y_ticks_font,
            legend_title=legend_title,legend_title_size=legend_title_size,legend_title_weight=legend_title_weight,legend_size=legend_size,legend_bbox_to_anchor=legend_bbox_to_anchor,legend_loc=legend_loc,legend_ncol=legend_ncol,legend_mode=legend_mode,
            legend_columnspacing=legend_columnspacing, legend_handletextpad=legend_handletextpad, legend_labelspacing=legend_labelspacing, legend_borderpad=legend_borderpad, legend_handlelength=legend_handlelength,html_size_multiplier=html_size_multiplier,
            dpi=dpi,transparent=transparent,show=show,space_capitalize=space_capitalize,PDB_pt=PDB_pt,**kwargs)

def vol(df: pd.DataFrame | str, x: str, y: str, size: str=None, size_dims: tuple=None, label: str='Edit', label_size: int=16,
        label_info: bool=True, aa_properties: bool | list=True, cBioPortal: str=None, only_clinical: bool=False, UniProt: str=None, PhosphoSitePlus: str=None, PDB_contacts: str=None, PDB_neighbors: str=None, DSSP: str=None, chain_id: str=None,
        x_threshold: float = 0, y_threshold: float = 0, bidirectional_x_threshold: bool = True, bidirectional_y_threshold: bool = False,
        facetx: str = None, facety: str = None, facetx_order: list = None, facety_order: list = None, subplot_titles: str | list = 'facet_values',
        file: str=None, color: str='lightgray', alpha: float=0.5, edgecol: str='black', vertical: bool=True,
        figsize: tuple=(6,6), title: str='', title_size: int = 12, title_weight: str='bold', title_font: str='Arial',
        x_axis: str='', x_axis_size: int=12, x_axis_weight: str='bold', x_axis_font: str='Arial', x_axis_dims: tuple | list[tuple]=(0,0), x_axis_pad: int=None, x_ticks_size: int = 12, x_ticks_rot: int=0, x_ticks_font: str='Arial', x_ticks: list=[],
        y_axis: str='', y_axis_size: int=12, y_axis_weight: str='bold', y_axis_font: str='Arial', y_axis_dims: tuple | list[tuple]=(0,0), y_axis_pad: int=None, y_ticks_size: int = 12, y_ticks_rot: int=0, y_ticks_font: str='Arial', y_ticks: list=[],
        legend_title: str='',legend_title_size: int=12, legend_title_weight: str='bold', legend_size: int = 12, legend_bbox_to_anchor: tuple=(1,1), legend_loc: str='upper left', legend_ncol: int=1, legend_mode = "figure",
        legend_columnspacing: int=-4, legend_handletextpad: float=0.5, legend_labelspacing: float=0.5, legend_borderpad: float=0.5, legend_handlelength: float=0.5, html_size_multiplier: float=1.5, 
        display_legend: bool=True, display_labels: str | list | bool = None, display_lines: bool=False, display_axis: bool=True, return_df: bool=True, dpi: int = 0, transparent: bool=True, show: bool=True, space_capitalize: bool=True,
        **kwargs) -> pd.DataFrame:
    ''' 
    vol(): creates volcano plot
    
    Parameters:
    df (dataframe | str): pandas dataframe (or file path) from st.compare()
    x (str): x-axis column name (i.e., log2(FC))
    y (str): y-axis column name (i.e., -log10(pval), tstat, etc.)
    cols (str, optional): color column name
    size (str | bool, optional): size column name (Default: pval; specify False for no size)
    size_dims (tuple, optional): (minimum,maximum) values in size column (Default: None)
    label (str, optional): label column name (Default: 'Edit'). Can't be None.
    label_size (int, optional): label font size (Default: 16)
    label_info (bool, optional): include additional info for labels if .html plot (Default: True)
    aa_properties (bool |list, optional): use aa_properties to format labels (Default: True). Options: True | False; ['hydrophobicity', 'polarity', 'charge', 'vdw_volume', 'pKa_C_term', 'pKa_N_term', 'pKa_side_chain']
    cBioPortal (str, optional): gene name (if saved to ~/.config/edms/cBioPortal_mutations) or file path for cBioPortal mutation data processed through edms.dat.cBioPortal.mutations()
    only_clinical (bool, optional): only show clinical mutations from cBioPortal (Default: False)
    UniProt (str, optional): UniProt accession (if saved to ~/.config/edms/UniProt) or file path for UniProt flat file. See edms.dat.uniprot.retrieve() or edms uniprot retrieve -h for more information.
    PhosphoSitePlus (str, optional): UniProt accession
    PDB_contacts (str, optional): PDB ID (if saved to ~/.config/edms/PDB) or file path for PDB structure file. See edms.dat.pdb.retrieve() or edms uniprot retrieve -h for more information.
    PDB_neighbors (str, optional): PDB ID (if saved to ~/.config/edms/PDB) or file path for PDB structure file. See edms.dat.pdb.retrieve() or edms uniprot retrieve -h for more information.
    DSSP (str, optional): DSSP ID (if saved to ~/.config/edms/DSSP) or file path for DSSP structure file. See edms.dat.dssp.retrieve() or edms dssp retrieve -h for more information.
    Chain_id (str, optional): chain ID for DSSP structure file (Default: None)
    x_threshold (float, optional): x-axis threshold (Default: 0)
    y_threshold (float, optional): y-axis threshold (Default: 0)
    bidirectional_x_threshold (float, optional): both positive and negative x-axis thresholds (Default: True)
    bidirectional_y_threshold (float, optional): both positive and negative y-axis thresholds (Default: False)
    facetx (str, optional): column name for facet columns (creates one subplot per category in this column, arranged in separate columns)
    facety (str, optional): column name for facet rows (creates one subplot per category in this column, arranged in separate rows)
    facetx_order (list, optional): order of facet columns
    facety_order (list, optional): order of facet rows
    subplot_titles (str | list, optional): Subplot titles can be set to facet values (Default: 'facet_values'), facet labels with values ('facet_labels'), custom titles (must provide same number of titles as subplots), or none
    file (str, optional): output plot file path
    color (str, optional): matplotlib color for nonsignificant values
    alpha (float, optional): transparency for nonsignificant values (Default: 0.5)
    edgecol (str, optional): point edge color
    vertical (bool, optional): vertical orientation; otherwise horizontal (Default: True)
    figsize (tuple, optional): figure size
    title (str, optional): plot title
    title_size (int, optional): plot title font size
    title_weight (str, optional): plot title bold, italics, etc.
    title_font (str, optional): plot title font
    x_axis (str, optional): x-axis name
    x_axis_size (int, optional): x-axis name font size
    x_axis_weight (str, optional): x-axis name bold, italics, etc.
    x_axis_font (str, optional): x-axis font
    x_axis_dims (tuple | list[tuple], optional): x-axis dimensions (start, end); a list sets 1 per facetx column or 1 per panel (row-major), where (0,0) autoscales
    x_axis_pad (int, optional): x-axis label padding
    x_ticks_size (int, optional): x-axis ticks font size
    x_ticks_rot (int, optional): x-axis ticks rotation
    x_ticks_font (str, optional): x-axis ticks font
    x_ticks (list, optional): x-axis tick values
    y_axis (str, optional): y-axis name
    y_axis_size (int, optional): y-axis name font size
    y_axis_weight (str, optional): y-axis name bold, italics, etc.
    y_axis_font (str, optional): y-axis font
    y_axis_dims (tuple | list[tuple], optional): y-axis dimensions (start, end); a list sets 1 per facety row or 1 per panel (row-major), where (0,0) autoscales
    y_axis_pad (int, optional): y-axis label padding
    y_ticks_size (int, optional): y-axis ticks font size
    y_ticks_rot (int, optional): y-axis ticks rotation
    y_ticks_font (str, optional): y-axis ticks font
    y_ticks (list, optional): y-axis tick values
    legend_title (str, optional): legend title
    legend_title_size (str, optional): legend title font size
    legend_title_weight (str, optional): legend title bold, italics, etc.
    legend_size (str, optional): legend font size
    legend_bbox_to_anchor (tuple, optional): coordinates for bbox anchor
    legend_loc (str): legend location
    legend_ncol (tuple, optional): # of columns
    legend_mode (str, optional): legend mode (options: "figure", "first", "none")
    legend_columnspacing (int, optional): space between columns (Default: -4; only for html plots)
    legend_handletextpad (float, optional): space between marker and text (Default: 0.5; only for html plots)
    legend_labelspacing (float, optional): vertical space between entries (Default: 0.5; only for html plots)
    legend_borderpad (float, optional): padding inside legend box (Default: 0.5; only for html plots)
    legend_handlelength (float, optional): marker length (Default: 0.5; only for html plots)
    html_size_multiplier (float, optional): size multiplier for html plots (Default: 1.5)
    display_legend (bool, optional): display legend on plot (Default: True)
    display_labels (str | list | bool, optional): display labels for values if label column specified (Options: 'all', [], f'{x} & {y}', f'{x}', f'{y}', 'neither', True or False)
    display_lines (bool, optional): display lines for threshold (Default: False)
    display_axis (bool, optional): display x- and y-axis lines (Default: True)
    dpi (int, optional): figure dpi (Default: 1200 for non-HTML, 150 for HTML)
    transparent (bool, optional): whether to make the background transparent when saving the plot (Default: True)
    return_df (bool, optional): return dataframe (Default: True)
    show (bool, optional): show plot (Default: True)
    space_capitalize (bool, optional): use re_un_cap() method when applicable (Default: True)
    
    Dependencies: os, matplotlib, seaborn, pandas, & edit_change()
    '''
    # Get dataframe from file path if needed
    if type(df)==str:
        df = io.get(pt=df)
    else:
        df = df.copy()
    
    # Organize data by conservation (changed to)
    stys_order = ['Conserved','Basic','Acidic','Polar','Nonpolar','Complex']
    mark_order = ['D','^','v','<','>','o']
    
    # Add label info: AA properties for conservation (change to); plus additional info from cBioPortal, UniProt, PhosphoSitePlus, PDB, and DSSP if specified
    secondary_structure = None
    if DSSP is not None and chain_id is not None:
        df, secondary_structure = add_label_info(df=df, label=label, label_size=label_size, label_info=label_info,
                            aa_properties=aa_properties, cBioPortal=cBioPortal, only_clinical=only_clinical, UniProt=UniProt, 
                            PhosphoSitePlus=PhosphoSitePlus, PDB_contacts=PDB_contacts, PDB_neighbors=PDB_neighbors, DSSP=DSSP, chain_id=chain_id)
    else:
        df = add_label_info(df=df, label=label, label_size=label_size, label_info=label_info,
                            aa_properties=aa_properties, cBioPortal=cBioPortal, only_clinical=only_clinical, UniProt=UniProt, 
                            PhosphoSitePlus=PhosphoSitePlus, PDB_contacts=PDB_contacts, PDB_neighbors=PDB_neighbors)

    PDB_pt = None if PDB_contacts is None else PDB_contacts
    PDB_pt = PDB_pt if PDB_pt is not None else PDB_neighbors

    if file is not None:
        if file.endswith('.html') == True:
            if label_info == True:
                if isinstance(display_labels, list): # Match specified labels to their detailed _info labels
                    display_labels = df.loc[df[label].isin(display_labels), f'{label}_info'].tolist()
                label = f'{label}_info'
            if legend_ncol == 1: legend_ncol = 3

    # Volcano plot
    p.vol(df=df, x=x, y=y, size=size, stys='Change', size_dims=size_dims, label=label, stys_order=stys_order, mark_order=mark_order,
          x_threshold=x_threshold, y_threshold=y_threshold, bidirectional_x_threshold=bidirectional_x_threshold, bidirectional_y_threshold=bidirectional_y_threshold,
          facetx=facetx, facety=facety, facetx_order=facetx_order, facety_order=facety_order, subplot_titles=subplot_titles,
          file=file, color=color, alpha=alpha, edgecol=edgecol, vertical=vertical,
          figsize=figsize, title=title, title_size=title_size, title_weight=title_weight, title_font=title_font, 
          x_axis=x_axis, x_axis_size=x_axis_size, x_axis_weight=x_axis_weight, x_axis_font=x_axis_font, x_axis_dims=x_axis_dims, x_axis_pad=x_axis_pad, x_ticks_size = x_ticks_size, x_ticks_rot=x_ticks_rot, x_ticks_font=x_ticks_font, x_ticks=x_ticks,
          y_axis=y_axis, y_axis_size=y_axis_size, y_axis_weight=y_axis_weight, y_axis_font=y_axis_font, y_axis_dims=y_axis_dims, y_axis_pad=y_axis_pad, y_ticks_size=y_ticks_size, y_ticks_rot=y_ticks_rot, y_ticks_font=y_ticks_font, y_ticks=y_ticks,
          legend_title=legend_title, legend_title_size=legend_title_size, legend_title_weight=legend_title_weight, legend_size=legend_size, legend_bbox_to_anchor=legend_bbox_to_anchor, legend_loc=legend_loc, legend_ncol=legend_ncol, legend_mode=legend_mode,
          legend_columnspacing=legend_columnspacing, legend_handletextpad=legend_handletextpad, legend_labelspacing=legend_labelspacing, legend_borderpad=legend_borderpad, legend_handlelength=legend_handlelength, html_size_multiplier=html_size_multiplier,
          display_legend=display_legend, display_labels=display_labels, display_lines=display_lines, display_axis=display_axis, return_df=return_df, dpi=dpi, show=show, transparent=transparent, space_capitalize=space_capitalize,
          PDB_pt=PDB_pt,
          **kwargs)

def torn(df: pd.DataFrame | str, y: str, x: str='AA Number', size: str=None, size_dims: tuple=None, label: str='Edit', label_size: int=16,
        label_info: bool=True, aa_properties: bool | list=True, cBioPortal: str=None, only_clinical: bool=False, UniProt: str=None, PhosphoSitePlus: str=None, PDB_contacts: str=None, PDB_neighbors: str=None, DSSP: str=None, chain_id: str=None, ss_h: int=None, ss_y: int=None,
        facetx: str = None, facety: str = None, facetx_order: list = None, facety_order: list = None, subplot_titles: str | list = 'facet_values',
        y_err: str = None, err_capsize: float = 0.2, err_alpha: float = 1.0, err_color: str = 'black',
        file: str=None, edgecol: str='black', figsize: tuple=(6,6), title: str='', title_size: int = 12, title_weight: str='bold', title_font: str='Arial',
        x_axis: str='', x_axis_size: int=12, x_axis_weight: str='bold', x_axis_font: str='Arial', x_axis_dims: tuple | list[tuple]=(0,0), x_axis_pad: int=None, x_ticks_size: int = 12, x_ticks_rot: int=0, x_ticks_font: str='Arial', x_ticks: list=[],
        y_axis: str='', y_axis_size: int=12, y_axis_weight: str='bold', y_axis_font: str='Arial', y_axis_dims: tuple | list[tuple]=(0,0), y_axis_pad: int=None, y_ticks_size: int = 12, y_ticks_rot: int=0, y_ticks_font: str='Arial', y_ticks: list=[],
        legend_title: str='',legend_title_size: int=12, legend_title_weight: str='bold', legend_size: int = 12, legend_bbox_to_anchor: tuple=(1,1), legend_loc: str='upper left', legend_ncol: int=1, legend_mode: str = "figure",
        legend_columnspacing: int=-3, legend_handletextpad: float=0.5, legend_labelspacing: float=0.5, legend_borderpad: float=0.5, legend_handlelength: float=0.5, html_size_multiplier: float=1.5,
        display_legend: bool=True, display_labels: bool | list = False, display_axis: bool=True, return_df: bool=True, dpi: int = 0, transparent: bool=True, show: bool=True, space_capitalize: bool=True,
        **kwargs) -> pd.DataFrame:
    '''
    torn(): creates tornado plot
    
    Parameters:
    df (dataframe | str): pandas dataframe (or file path) from st.compare()
    y (str): y-axis column name (i.e., log2(FC))
    x (str): x-axis column name (Default: 'AA Number')
    size (str | bool, optional): size column name (Default: None)
    size_dims (tuple, optional): (minimum,maximum) values in size column (Default: None)
    label (str, optional): label column name (Default: 'Edit'). Can't be None.
    label_size (int, optional): label font size (Default: 16)
    label_info (bool, optional): include additional info for labels if .html plot (Default: True)
    aa_properties (bool |list, optional): use aa_properties to format labels (Default: True). Options: True | False; ['hydrophobicity', 'polarity', 'charge', 'vdw_volume', 'pKa_C_term', 'pKa_N_term', 'pKa_side_chain']
    cBioPortal (str, optional): gene name (if saved to ~/.config/edms/cBioPortal_mutations) or file path for cBioPortal mutation data processed through edms.dat.cBioPortal.mutations()
    only_clinical (bool, optional): only show clinical mutations from cBioPortal (Default: False)
    UniProt (str, optional): UniProt accession (if saved to ~/.config/edms/UniProt) or file path for UniProt flat file. See edms.dat.uniprot.retrieve() or edms uniprot retrieve -h for more information.
    PhosphoSitePlus (str, optional): UniProt accession
    PDB_contacts (str, optional): PDB ID (if saved to ~/.config/edms/PDB) or file path for PDB structure file. See edms.dat.pdb.retrieve() or edms uniprot retrieve -h for more information.
    PDB_neighbors (str, optional): PDB ID (if saved to ~/.config/edms/PDB) or file path for PDB structure file. See edms.dat.pdb.retrieve() or edms uniprot retrieve -h for more information.
    DSSP (str, optional): PDB ID (if saved to ~/.config/edms/DSSP) or file path for DSSP file. See edms.dat.dssp.retrieve() or edms dssp retrieve -h for more information.
    chain_id (str, optional): Chain identifier to isolate for secondary structure analysis (Default: None)
    ss_h (int, optional): height for secondary structure in the plot (Default: autogenerate)
    ss_y (int, optional): y position for secondary structure in the plot (Default: autogenerate)
    facetx (str, optional): column name for facet columns (creates one subplot per category in this column, arranged in separate columns)
    facety (str, optional): column name for facet rows (creates one subplot per category in this column, arranged in seperate rows)
    facetx_order (list, optional): order of facet columns
    facety_order (list, optional): order of facet rows
    subplot_titles (str | list, optional): Subplot titles can be set to facet values (Default: 'facet_values'), facet labels with values ('facet_labels'), custom titles (must provide same number of titles as subplots), or none
    y_err (str, optional): column name for y error bars (i.e., standard error of y)
    err_capsize (float, optional): error bar cap size (Default: 0.2)
    err_alpha (float, optional): error bar transparency (Default: 1.0)
    err_color (str, optional): error bar color (Default: 'black')
    file (str, optional): output plot file path
    edgecol (str, optional): point edge color
    figsize (tuple, optional): figure size
    title (str, optional): plot title
    title_size (int, optional): plot title font size
    title_weight (str, optional): plot title bold, italics, etc.
    title_font (str, optional): plot title font
    x_axis (str, optional): x-axis name
    x_axis_size (int, optional): x-axis name font size
    x_axis_weight (str, optional): x-axis name bold, italics, etc.
    x_axis_font (str, optional): x-axis font
    x_axis_dims (tuple | list[tuple], optional): x-axis dimensions (start, end); a list sets 1 per facetx column or 1 per panel (row-major), where (0,0) autoscales
    x_axis_pad (int, optional): x-axis label padding
    x_ticks_size (int, optional): x-axis ticks font size
    x_ticks_rot (int, optional): x-axis ticks rotation
    x_ticks_font (str, optional): x-axis ticks font
    x_ticks (list, optional): x-axis tick values
    y_axis (str, optional): y-axis name
    y_axis_size (int, optional): y-axis name font size
    y_axis_weight (str, optional): y-axis name bold, italics, etc.
    y_axis_font (str, optional): y-axis font
    y_axis_dims (tuple | list[tuple], optional): y-axis dimensions (start, end); a list sets 1 per facety row or 1 per panel (row-major), where (0,0) autoscales
    y_axis_pad (int, optional): y-axis label padding
    y_ticks_size (int, optional): y-axis ticks font size
    y_ticks_rot (int, optional): y-axis ticks rotation
    y_ticks_font (str, optional): y-axis ticks font
    y_ticks (list, optional): y-axis tick values
    legend_title (str, optional): legend title
    legend_title_size (str, optional): legend title font size
    legend_title_weight (str, optional): legend title bold, italics, etc.
    legend_size (str, optional): legend font size
    legend_bbox_to_anchor (tuple, optional): coordinates for bbox anchor
    legend_loc (str): legend location
    legend_ncol (tuple, optional): # of columns
    legend_mode (str, optional): legend mode (options: "figure", "first", "none")
    legend_columnspacing (int, optional): space between columns (Default: -3; only for html plots)
    legend_handletextpad (float, optional): space between marker and text (Default: 0.5; only for html plots)
    legend_labelspacing (float, optional): vertical space between entries (Default: 0.5; only for html plots)
    legend_borderpad (float, optional): padding inside legend box (Default: 0.5; only for html plots)
    legend_handlelength (float, optional): marker length (Default: 0.5; only for html plots)
    html_size_multiplier (float, optional): size multiplier for html plots (Default: 1.5)
    display_legend (bool, optional): display legend on plot (Default: True)
    display_labels (bool | list, optional): display labels (Default: False); specify true or list of labels
    display_axis (bool, optional): display x-axis line (Default: True)
    dpi (int, optional): figure dpi (Default: 1200 for non-HTML, 150 for HTML)
    return_df (bool, optional): return dataframe (Default: True)
    show (bool, optional): show plot (Default: True)
    transparent (bool, optional): whether to make the background transparent when saving the plot (Default: True)
    space_capitalize (bool, optional): use re_un_cap() method when applicable (Default: True)

    Dependencies: os, matplotlib, seaborn, pandas, & edit_change()
    '''
    # Get dataframe from file path if needed
    if type(df) == str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    # Check error bar column
    if y_err is not None and y_err not in df.columns:
        raise ValueError(f"y_err column '{y_err}' not found in dataframe columns: {list(df.columns)}")

    # Set global autoscale limits if not provided; include error bar extents in y-axis limits
    # (lists hold 1 entry per facet column/row/panel)
    x_axis_dims, y_axis_dims = _norm_axis_dims(x_axis_dims), _norm_axis_dims(y_axis_dims)
    def _autoscale(df_dims, x_dims, y_dims, fill: bool = True):
        x_dims, y_dims = autoscale_xy(
            df=df_dims, x=x, y=y if y_err is None else None, x_axis_dims=x_dims, y_axis_dims=y_dims,
            x_axis_scale='linear', y_axis_scale='linear'
        )
        if y_err is not None:
            _, y_dims = autoscale_xy(
                df=pd.DataFrame({y: pd.concat([df_dims[y] - df_dims[y_err], df_dims[y] + df_dims[y_err]], ignore_index=True).dropna()}),
                x=None, y=y, x_axis_dims=x_dims, y_axis_dims=y_dims,
                x_axis_scale='linear', y_axis_scale='linear'
            )
        if fill and x_dims == (0, 0): # Panel dims for list entries of (0,0)
            x_dims = (min(df_dims[x]), max(df_dims[x]))
        if fill and y_dims == (0, 0):
            y_dims = (min(df_dims[y]), max(df_dims[y]))
        return x_dims, y_dims
    x_axis_dims, y_axis_dims = _autoscale(df, x_axis_dims, y_axis_dims, fill=False)

    # Organize data by conservation (changed to)
    stys = 'Change'
    stys_order = ['Conserved', 'Basic', 'Acidic', 'Polar', 'Nonpolar', 'Complex']
    mark_order = ['D', '^', 'v', '<', '>', 'o']

    # Add label info: AA properties for conservation (change to); plus additional info from cBioPortal, UniProt, PhosphoSitePlus, PDB, and DSSP if specified
    secondary_structure = None
    if DSSP is not None and chain_id is not None:
        df, secondary_structure = add_label_info(
            df=df, label=label, label_size=label_size, label_info=label_info,
            aa_properties=aa_properties, cBioPortal=cBioPortal,
            only_clinical=only_clinical, UniProt=UniProt,
            PhosphoSitePlus=PhosphoSitePlus,
            PDB_contacts=PDB_contacts, PDB_neighbors=PDB_neighbors,
            DSSP=DSSP, chain_id=chain_id
        )
    else:
        df = add_label_info(
            df=df, label=label, label_size=label_size, label_info=label_info,
            aa_properties=aa_properties, cBioPortal=cBioPortal,
            only_clinical=only_clinical, UniProt=UniProt,
            PhosphoSitePlus=PhosphoSitePlus,
            PDB_contacts=PDB_contacts, PDB_neighbors=PDB_neighbors
        )

    PDB_pt = None if PDB_contacts is None else PDB_contacts
    PDB_pt = PDB_pt if PDB_pt is not None else PDB_neighbors

    # Determine if we are saving to HTML (for interactive behavior)
    is_html = file is not None and file.endswith('.html')
    tip_label = label
    if is_html: # Match title fontsize for html plots
        title_size = title_size * html_size_multiplier
        x_axis_size = x_axis_size * html_size_multiplier
        y_axis_size = y_axis_size * html_size_multiplier
        x_ticks_size = x_ticks_size * html_size_multiplier
        y_ticks_size = y_ticks_size * html_size_multiplier
        legend_title_size = legend_title_size * html_size_multiplier
        legend_size = legend_size * html_size_multiplier * 0.75

        if label_info: # Detailed labels for html plots
            tip_label = f'{label}_info' # Tooltip text; keep label for matching display_labels

    # Organize data by specified 'size' column, typically input abundance
    sizes = (1, 100)
    size_norm = None
    _vmin, _vmax = None, None

    if size in [False, 'False', 'false', None]:
        size = None
    else:
        if size is not None and size in df.columns:
            if size_dims is not None: # Filter by size dimensions
                df = df[(df[size] >= size_dims[0]) & (df[size] <= size_dims[1])].copy()

            if display_legend: # Shared size normalization across all scatter calls so marker areas are consistent
                if size_dims is None:
                    _vmin = df[size].min()
                    _vmax = df[size].max()
                else:
                    _vmin, _vmax = size_dims

                if _vmin == _vmax: # Guard against degenerate case where all values are equal
                    _vmax = _vmin + 1e-12

                size_norm = mcolors.Normalize(vmin=_vmin, vmax=_vmax)

    # Set dimensions
    if x_axis_dims == (0, 0):
        x_axis_dims = (min(df[x]), max(df[x]))
    if y_axis_dims == (0, 0):
        y_axis_dims = (min(df[y]), max(df[y]))
    x_axis_dims_all, y_axis_dims_all = x_axis_dims, y_axis_dims

    # Generate figure
    col_vals = _facet_values(df, facetx, order=facetx_order)
    row_vals = _facet_values(df, facety, order=facety_order)
    ncols = len(col_vals)
    nrows = len(row_vals)
    faceting = _is_faceted(facetx, facety)

    fig, axes = plt.subplots(
        nrows=nrows,
        ncols=ncols,
        figsize=figsize,
        sharex=_axis_dims_share(x_axis_dims, 'x', nrows, ncols, facety is not None),
        sharey=_axis_dims_share(y_axis_dims, 'y', nrows, ncols, facetx is not None),
    )
    axes = np.array(axes).reshape(nrows, ncols)

    # Plotting function for torn() to allow for shared legend across facets and consistent formatting
    def _add_torn_legend(ax):
        if not display_legend or size_norm is None or size is None:
            return

        legend_title_props = FontProperties(
            weight=legend_title_weight,
            size=legend_title_size
        )

        if stys is not None and mark_order is not None and stys_order is not None:
            legend_vals = np.linspace(_vmin, _vmax, len(mark_order))

            for lv, mark, sty in zip(legend_vals, mark_order, stys_order):
                ax.scatter(
                    [], [],
                    s=np.interp(lv, [_vmin, _vmax], sizes),
                    color='lightgray',
                    label=f'{lv:.2g}; {sty}',
                    marker=mark
                )

            _legend_title = legend_title if legend_title != '' else f'{size}; {stys}'

        else:
            legend_vals = np.linspace(_vmin, _vmax, 5)

            for lv in legend_vals:
                ax.scatter(
                    [], [],
                    s=np.interp(lv, [_vmin, _vmax], sizes),
                    color='lightgray',
                    label=f'{lv:.2g}'
                )

            _legend_title = legend_title if legend_title != '' else size

        if is_html:
            bbox = legend_bbox_to_anchor
            ncol = legend_ncol

            if bbox == (1, 1):
                bbox = (-0.1, -0.2)
            if ncol == 1:
                ncol = 3

            ax.legend(
                title=_legend_title,
                title_fontproperties=legend_title_props,
                fontsize=legend_size,
                bbox_to_anchor=bbox,
                loc=legend_loc,
                ncol=ncol,
                columnspacing=legend_columnspacing,
                handletextpad=legend_handletextpad,
                labelspacing=legend_labelspacing,
                borderpad=legend_borderpad,
                handlelength=legend_handlelength
            )
        else:
            ax.legend(
                title=_legend_title,
                title_fontproperties=legend_title_props,
                fontsize=legend_size,
                bbox_to_anchor=legend_bbox_to_anchor,
                loc=legend_loc,
                ncol=legend_ncol
            )

    def _format_ticks(ax):
        plt.sca(ax)

        if x_ticks == []:
            if x_ticks_rot == 0:
                plt.xticks(rotation=x_ticks_rot, ha='center', va='top',
                           fontfamily=x_ticks_font, fontsize=x_ticks_size)
            elif x_ticks_rot == 90:
                plt.xticks(rotation=x_ticks_rot, ha='right', va='center',
                           fontfamily=x_ticks_font, fontsize=x_ticks_size)
            else:
                plt.xticks(rotation=x_ticks_rot, ha='right',
                           fontfamily=x_ticks_font, fontsize=x_ticks_size)
        else:
            if x_ticks_rot == 0:
                plt.xticks(ticks=x_ticks, labels=x_ticks, rotation=x_ticks_rot,
                           ha='center', va='top',
                           fontfamily=x_ticks_font, fontsize=x_ticks_size)
            elif x_ticks_rot == 90:
                plt.xticks(ticks=x_ticks, labels=x_ticks, rotation=x_ticks_rot,
                           ha='right', va='center',
                           fontfamily=x_ticks_font, fontsize=x_ticks_size)
            else:
                plt.xticks(ticks=x_ticks, labels=x_ticks, rotation=x_ticks_rot,
                           ha='right',
                           fontfamily=x_ticks_font, fontsize=x_ticks_size)

        if y_ticks == []:
            plt.yticks(rotation=y_ticks_rot, fontfamily=y_ticks_font, fontsize=y_ticks_size)
        else:
            plt.yticks(ticks=y_ticks, labels=y_ticks, rotation=y_ticks_rot,
                       fontfamily=y_ticks_font, fontsize=y_ticks_size)

    def _draw_secondary_structure(ax, df_sub):
        if secondary_structure is None:
            return

        _ss_h = ss_h if ss_h is not None else 0.5
        _ss_y = ss_y if ss_y is not None else min(df_sub[y]) - 1.0

        for ss_description in secondary_structure['ss_description'].unique():
            ss_df = secondary_structure[secondary_structure['ss_description'] == ss_description]

            if is_html:
                ss_spans = [
                    (row.start - 1, row.end - row.start + 1)
                    for _, row in ss_df.iterrows()
                ]
                ax.broken_barh(
                    ss_spans,
                    (_ss_y, _ss_h),
                    label=ss_description,
                    facecolors=ss_df['ss_color'].iloc[0]
                )
            else:
                for xmin, xmax in t.zip_cols(df=ss_df, cols=['start', 'end']):
                    ax.axvspan(
                        xmin - 0.5,
                        xmax + 0.5,
                        facecolor=ss_df['ss_color'].iloc[0],
                        alpha=0.15,
                        edgecolor='none',
                        zorder=0
                    )

    def _draw_labels(ax, df_sub):
        if display_labels is None or display_labels is False or display_labels in ['false', 'False']: # Explicitly set to false, so don't display labels
            return

        elif display_labels is True or display_labels in ['True', 'true']: # Display all labels
            if is_html:
                pts = ax.scatter(
                    x=df_sub[x],
                    y=df_sub[y],
                    s=20,
                    alpha=0,
                    zorder=10 # Above lines (zorder=2) so they don't block hover
                )
                labels_list = df_sub[tip_label].fillna("").astype(str).tolist()
                tooltip = p.SafeHTMLTooltip(pts, labels_list)
                clicker = p.ClickTooltip(pts, labels_list)
                mpld3.plugins.connect(fig, tooltip, clicker)
            else:
                for ii, lab in enumerate(df_sub[label]):
                    ax.text(
                        x=df_sub.iloc[ii][x],
                        y=df_sub.iloc[ii][y],
                        s=lab
                    )
        
        elif isinstance(display_labels, list): # Display specific labels
            
            df_sub_labels = df_sub[df_sub[label].isin(display_labels)]

            if is_html:
                pts = ax.scatter(
                    x=df_sub_labels[x],
                    y=df_sub_labels[y],
                    s=20,
                    alpha=0,
                    zorder=10 # Above lines (zorder=2) so they don't block hover
                )
                labels_list = df_sub_labels[tip_label].fillna("").astype(str).tolist()
                tooltip = p.SafeHTMLTooltip(pts, labels_list)
                clicker = p.ClickTooltip(pts, labels_list)
                mpld3.plugins.connect(fig, tooltip, clicker)
            else:
                for ii, lab in enumerate(df_sub_labels[label]):
                    ax.text(
                        x=df_sub_labels.iloc[ii][x],
                        y=df_sub_labels.iloc[ii][y],
                        s=lab
                    )

        else: # Unrecognized display_labels option
            raise(ValueError("display_labels must be a boolean or a list. Set to True to display all labels, False to display no labels, or a list of specific labels to display."))

    def _draw_panel(df_sub: pd.DataFrame, ax, *, c=None, r=None, i=0, j=0):
        x_axis_dims, y_axis_dims = _facet_panel_dims(
            df, x_axis_dims_all, y_axis_dims_all, i=i, j=j, c=c, r=r, nrows=nrows, ncols=ncols,
            facetx=facetx, facety=facety, autoscale=_autoscale
        )
        plt.sca(ax)

        _size = size if display_legend else None

        if not isinstance(display_labels, list): # Normal Plotting behavior, not displaying specific labels
            sns.scatterplot(
                data=df_sub[df_sub[y] < 0],
                x=x,
                y=y,
                hue=y,
                edgecolor=edgecol,
                palette='Blues_r',
                style=stys,
                style_order=stys_order if stys_order else None,
                markers=mark_order if mark_order else None,
                size=_size,
                sizes=sizes,
                size_norm=size_norm,
                legend=False,
                ax=ax,
                **kwargs
            )

            sns.scatterplot(
                data=df_sub[df_sub[y] >= 0],
                x=x,
                y=y,
                hue=y,
                edgecolor=edgecol,
                palette='Reds',
                style=stys,
                style_order=stys_order if stys_order else None,
                markers=mark_order if mark_order else None,
                size=_size,
                sizes=sizes,
                size_norm=size_norm,
                legend=False,
                ax=ax,
                **kwargs
            )
        
        else: # Displaying specific labels, so plot non-labeled points in light gray and then points with specific labels in color
            sns.scatterplot(
                data=df_sub[df_sub[label].isin(display_labels) == False],
                x=x,
                y=y,
                color='lightgray',
                edgecolor=edgecol,
                style=stys,
                style_order=stys_order if stys_order else None,
                markers=mark_order if mark_order else None,
                size=_size,
                sizes=sizes,
                size_norm=size_norm,
                legend=False,
                ax=ax,
                **kwargs
            )

            df_sub_labels = df_sub[df_sub[label].isin(display_labels)]

            sns.scatterplot(
                data=df_sub_labels[df_sub_labels[y] < 0],
                x=x,
                y=y,
                hue=y,
                edgecolor=edgecol,
                palette='Blues_r',
                style=stys,
                style_order=stys_order if stys_order else None,
                markers=mark_order if mark_order else None,
                size=_size,
                sizes=sizes,
                size_norm=size_norm,
                legend=False,
                ax=ax,
                **kwargs
            )

            sns.scatterplot(
                data=df_sub_labels[df_sub_labels[y] >= 0],
                x=x,
                y=y,
                hue=y,
                edgecolor=edgecol,
                palette='Reds',
                style=stys,
                style_order=stys_order if stys_order else None,
                markers=mark_order if mark_order else None,
                size=_size,
                sizes=sizes,
                size_norm=size_norm,
                legend=False,
                ax=ax,
                **kwargs
            )

        # Add y error bars if specified
        if y_err is not None:
            ax.errorbar(
                df_sub[x],
                df_sub[y],
                yerr=df_sub[y_err],
                fmt='none',
                ecolor=err_color,
                alpha=err_alpha,
                capsize=err_capsize,
                zorder=0
            )

        if display_axis:
            ax.plot(
                [x_axis_dims[0], x_axis_dims[1]],
                [0, 0],
                color='black',
                linestyle='-',
                linewidth=1
            )

        _draw_secondary_structure(ax, df_sub)
        _add_torn_legend(ax)
        _draw_labels(ax, df_sub)

        x_axis_panel, y_axis_panel = _facet_axis_labels(
            x_axis,
            y_axis,
            x_default=x,
            y_default=y,
            facetx=facetx,
            facety=facety,
            c=c,
            r=r,
            j=j,
            i=i,
            ncols=ncols,
            nrows=nrows,
            space_capitalize=space_capitalize
        )

        ax.set_xlabel(
            x_axis_panel,
            fontsize=x_axis_size,
            fontweight=x_axis_weight,
            fontfamily=x_axis_font,
            labelpad=x_axis_pad
        )
        ax.set_ylabel(
            y_axis_panel,
            fontsize=y_axis_size,
            fontweight=y_axis_weight,
            fontfamily=y_axis_font,
            labelpad=y_axis_pad
        )

        ax.set_xlim(x_axis_dims[0], x_axis_dims[1])
        ax.set_ylim(y_axis_dims[0], y_axis_dims[1])

        _format_ticks(ax)

    for i, r in enumerate(row_vals):
        for j, c in enumerate(col_vals):
            ax = axes[i, j]
            df_sub = _subset_for_facet(df, facetx=facetx, facety=facety, c=c, r=r)

            if len(df_sub) == 0:
                ax.set_visible(False)
                continue

            _draw_panel(df_sub, ax, c=c, r=r, i=i, j=j)

            panel_title = _subplot_title(
                idx=i * ncols + j,
                c=c,
                r=r,
                facetx=facetx,
                facety=facety,
                subplot_titles=subplot_titles,
                title=title
            )

            if panel_title != '':
                ax.set_title(
                    panel_title,
                    fontsize=title_size,
                    fontweight=title_weight,
                    fontfamily=title_font
                )

            if legend_mode != "figure":
                _handle_panel_legend(
                    ax,
                    legend_mode=legend_mode,
                    i=i,
                    j=j
                )
            _hide_inner_axis_labels(ax, i=i, j=j, nrows=nrows, ncols=ncols)

    if title == '' and file is not None:
        title = re_un_cap(".".join(file.split(".")[:-1])) if space_capitalize else ".".join(file.split(".")[:-1])

    if title != '' and faceting:
        fig.suptitle(title, fontsize=title_size, fontweight=title_weight, family=title_font)
    
    if display_legend and legend_mode == "figure":
        if legend_title != '':
            _legend_title = legend_title
        elif size is not None:
            _legend_title = f'{size}; {stys}'
        else:
            _legend_title = stys

        _make_figure_legend(
            fig,
            axes,
            legend_title=_legend_title,
            legend_title_size=legend_title_size,
            legend_title_weight=legend_title_weight,
            legend_size=legend_size,
            legend_bbox_to_anchor=legend_bbox_to_anchor,
            legend_loc=legend_loc,
            legend_items=(0, 0),
            legend_ncol=legend_ncol
        )

    fig.tight_layout()

    _final_save_show(
        fig,
        file=file,
        dpi=dpi,
        transparent=transparent,
        PDB_pt=PDB_pt,
        icon='tornado',
        show=show
    )

    plt.close()

    if return_df:
        return df
    return fig, axes

def corr(df: pd.DataFrame | str, cond_col: str, cond_vals: list, scores_col: str, size: str =None, size_dims: tuple=None,
        conservative: bool=True, method: str='pearson', weighted: bool=True, label: str='Edit', label_size: int=16,
        label_info: bool=True, aa_properties: bool | list=True, cBioPortal: str=None, only_clinical: bool=False, UniProt: str=None, PhosphoSitePlus: str=None, PDB_contacts: str=None, PDB_neighbors: str=None, DSSP: str=None, chain_id: str=None,
        file: str=None, edgecol: str='black', figsize: tuple=(6,6), title: str='', title_size: int = 12, title_weight: str='bold', title_font: str='Arial',
        x_axis: str='', x_axis_size: int=12, x_axis_weight: str='bold', x_axis_font: str='Arial', x_axis_dims: tuple=(0,0), x_axis_pad: int=None, x_ticks_size: int = 12, x_ticks_rot: int=0, x_ticks_font: str='Arial', x_ticks: list=[],
        y_axis: str='', y_axis_size: int=12, y_axis_weight: str='bold', y_axis_font: str='Arial', y_axis_dims: tuple=(0,0), y_axis_pad: int=None, y_ticks_size: int = 12, y_ticks_rot: int=0, y_ticks_font: str='Arial', y_ticks: list=[],
        legend_title: str='',legend_title_size: int=12, legend_title_weight: str = 'bold', legend_size: int = 12, legend_bbox_to_anchor: tuple=(1,1), legend_loc: str='upper left', legend_ncol: int=1,
        legend_columnspacing: int=-4, legend_handletextpad: float=0.5, legend_labelspacing: float=0.5, legend_borderpad: float=0.5, legend_handlelength: float=0.5, html_size_multiplier: float=1.5,
        display_legend: bool=True, display_labels: bool=True, display_axis: bool=True, return_df: bool=True, dpi: int = 0, transparent: bool=True, show: bool=True, space_capitalize: bool=True,
        **kwargs) -> pd.DataFrame:
    ''' 
    corr(): creates correlation plot
    
    Parameters:
    df (dataframe | str): pandas dataframe (or file path) from st.compare()
    cond_col (str): condition column name for comparison
    cond_vals (list): two condition values for comparison (x and y-axis)
    scores_col (str): column name for values to correlate (e.g. log2(FC))
    size (str, optional): size column name (Default: None)
    size_dims (tuple, optional): (minimum,maximum) values in size column (Default: None)
    conservative (bool, optional): use conservative approach for p-value and size column (minimum value, default: True); alternatively, use combined evidence approach (sum values)
    method (str, optional): correlation method (Default: 'pearson'). Options: 'pearson', 'spearman', 'kendall'
    weighted (bool, optional): weighted correlation by size column (Default: True)
    label (str, optional): label column name (Default: 'Edit'). Can't be None.
    label_size (int, optional): label font size (Default: 16)
    label_info (bool, optional): include additional info for labels if .html plot (Default: True)
    aa_properties (bool |list, optional): use aa_properties to format labels (Default: True). Options: True | False; ['hydrophobicity', 'polarity', 'charge', 'vdw_volume', 'pKa_C_term', 'pKa_N_term', 'pKa_side_chain']
    cBioPortal (str, optional): gene name (if saved to ~/.config/edms/cBioPortal_mutations) or file path for cBioPortal mutation data processed through edms.dat.cBioPortal.mutations()
    only_clinical (bool, optional): only show clinical mutations from cBioPortal (Default: False)
    UniProt (str, optional): UniProt accession (if saved to ~/.config/edms/UniProt) or file path for UniProt flat file. See edms.dat.uniprot.retrieve() or edms uniprot retrieve -h for more information.
    PhosphoSitePlus (str, optional): UniProt accession
    PDB_contacts (str, optional): PDB ID (if saved to ~/.config/edms/PDB) or file path for PDB structure file. See edms.dat.pdb.retrieve() or edms uniprot retrieve -h for more information.
    PDB_neighbors (str, optional): PDB ID (if saved to ~/.config/edms/PDB) or file path for PDB structure file. See edms.dat.pdb.retrieve() or edms uniprot retrieve -h for more information.
    DSSP (str, optional): DSSP ID (if saved to ~/.config/edms/DSSP) or file path for DSSP structure file. See edms.dat.dssp.retrieve() or edms dssp retrieve -h for more information.
    chain_id (str, optional): chain ID for DSSP structure file (Default: None)
    file (str, optional): output plot file path
    edgecol (str, optional): point edge color
    figsize (tuple, optional): figure size
    title (str, optional): plot title
    title_size (int, optional): plot title font size
    title_weight (str, optional): plot title bold, italics, etc.
    title_font (str, optional): plot title font
    x_axis (str, optional): x-axis name
    x_axis_size (int, optional): x-axis name font size
    x_axis_weight (str, optional): x-axis name bold, italics, etc.
    x_axis_font (str, optional): x-axis font
    x_axis_dims (tuple, optional): x-axis dimensions (start, end)
    x_axis_pad (int, optional): x-axis label padding
    x_ticks_size (int, optional): x-axis ticks font size
    x_ticks_rot (int, optional): x-axis ticks rotation
    x_ticks_font (str, optional): x-axis ticks font
    x_ticks (list, optional): x-axis tick values
    y_axis (str, optional): y-axis name
    y_axis_size (int, optional): y-axis name font size
    y_axis_weight (str, optional): y-axis name bold, italics, etc.
    y_axis_font (str, optional): y-axis font
    y_axis_dims (tuple, optional): y-axis dimensions (start, end)
    y_axis_pad (int, optional): y-axis label padding
    y_ticks_size (int, optional): y-axis ticks font size
    y_ticks_rot (int, optional): y-axis ticks rotation
    y_ticks_font (str, optional): y-axis ticks font
    y_ticks (list, optional): y-axis tick values
    legend_title (str, optional): legend title
    legend_title_size (str, optional): legend title font size
    legend_title_weight (str, optional): legend title bold, italics, etc
    legend_size (str, optional): legend font size
    legend_bbox_to_anchor (tuple, optional): coordinates for bbox anchor
    legend_loc (str): legend location
    legend_ncol (tuple, optional): # of columns
    legend_columnspacing (int, optional): space between columns (Default: -4; only for html plots)
    legend_handletextpad (float, optional): space between marker and text (Default: 0.5; only for html plots)
    legend_labelspacing (float, optional): vertical space between entries (Default: 0.5; only for html plots)
    legend_borderpad (float, optional): padding inside legend box (Default: 0.5; only for html plots)
    legend_handlelength (float, optional): marker length (Default: 0.5; only for html plots)
    html_size_multiplier (float, optional): size multiplier for html plots (Default: 1.5)
    display_legend (bool, optional): display legend on plot (Default: True)
    display_labels (bool, optional): display labels for significant values (Default: True)
    display_axis (bool, optional): display x- and y-axis lines (Default: True)
    dpi (int, optional): figure dpi (Default: 1200 for non-HTML, 150 for HTML)
    transparent (bool, optional): whether to make the background transparent when saving the plot (Default: True)
    return_df (bool, optional): return dataframe (Default: True)
    show (bool, optional): show plot (Default: True)
    space_capitalize (bool, optional): use re_un_cap() method when applicable (Default: True)
    
    Dependencies: os, matplotlib, seaborn, pandas, & edit_change()
    '''
    # Get dataframe from file path if needed
    if type(df)==str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    # Organize data by conservation (changed to)
    stys_order = ['Conserved','Basic','Acidic','Polar','Nonpolar','Complex']
    mark_order = ['D','^','v','<','>','o']

    # Split dataframe into two conditions for correlation plot
    df1 = df[df[cond_col]==cond_vals[0]].copy()
    df2 = df[df[cond_col]==cond_vals[1]].copy()

    if size in df.columns: # include size column
        df = pd.merge(df1[[scores_col,size,label,cond_col]], 
                    df2[[scores_col,size,label,cond_col]], 
                    on=label, how='inner',
                    suffixes=(f'_{cond_vals[0]}', f'_{cond_vals[1]}'))
        del df1, df2
        df[f'sum({size})'] = df[f'{size}_{cond_vals[0]}'] + df[f'{size}_{cond_vals[1]}']
        df[f'min({size})'] = df[[f'{size}_{cond_vals[0]}', f'{size}_{cond_vals[1]}']].min(axis=1)

    else: # no size column
        df = pd.merge(df1[[scores_col,label,cond_col]], 
                    df2[[scores_col,label,cond_col]], 
                    on=label, how='inner',
                    suffixes=(f'_{cond_vals[0]}', f'_{cond_vals[1]}'))
        del df1, df2
    
    df[f'magnitude({scores_col})'] = [np.sqrt(scores_0**2 + scores_1**2) for scores_0, scores_1 in t.zip_cols(df=df, cols=[f'{scores_col}_{cond_vals[0]}',f'{scores_col}_{cond_vals[1]}'])]

    # Set global autoscale limits if not provided
    x_axis_dims, y_axis_dims = autoscale_xy(
        df=df, x=f'{scores_col}_{cond_vals[0]}', y=f'{scores_col}_{cond_vals[1]}', 
        x_axis_dims=x_axis_dims, y_axis_dims=y_axis_dims,
        x_axis_scale='linear', y_axis_scale='linear'
    )

    # Use min or sum based on conservative
    if conservative==True:
        min_or_sum = 'min'
    else:
        min_or_sum = 'sum'

    # Add label info: AA properties for conservation (change to); plus additional info from cBioPortal, UniProt, PhosphoSitePlus, PDB, and DSSP if specified
    secondary_structure = None
    if DSSP is not None and chain_id is not None:
        df, secondary_structure = add_label_info(df=df, label=label, label_size=label_size, label_info=label_info,
                            aa_properties=aa_properties, cBioPortal=cBioPortal, only_clinical=only_clinical, UniProt=UniProt, 
                            PhosphoSitePlus=PhosphoSitePlus, PDB_contacts=PDB_contacts, PDB_neighbors=PDB_neighbors, DSSP=DSSP, chain_id=chain_id)
    else:
        df = add_label_info(df=df, label=label, label_size=label_size, label_info=label_info,
                            aa_properties=aa_properties, cBioPortal=cBioPortal, only_clinical=only_clinical, UniProt=UniProt, 
                            PhosphoSitePlus=PhosphoSitePlus, PDB_contacts=PDB_contacts, PDB_neighbors=PDB_neighbors)
    
    PDB_pt = None if PDB_contacts is None else PDB_contacts
    PDB_pt = PDB_pt if PDB_pt is not None else PDB_neighbors

    # Determine if we are saving to HTML (for interactive behavior)
    if file is not None:
        is_html = file.endswith('.html')

        if is_html == True:
            # Match title fontsize for html plots
            title_size=title_size*html_size_multiplier
            x_axis_size=x_axis_size*html_size_multiplier
            y_axis_size=y_axis_size*html_size_multiplier
            x_ticks_size=x_ticks_size*html_size_multiplier
            y_ticks_size=y_ticks_size*html_size_multiplier
            legend_title_size=legend_title_size*html_size_multiplier
            legend_size=legend_size*html_size_multiplier*.75

            # Detailed labels for html plots
            if label_info == True:
                label = f'{label}_info'

    else:
        is_html = False

    # Organize data by specified 'size' column, typically input abundance
    sizes=(1,100)
    size_norm = None
    if size in [False,'False','false', None]: # No size
        size = None

    else:
        if f'{size}_{cond_vals[0]}' in df.columns and f'{size}_{cond_vals[1]}' in df.columns:
            size = f'{min_or_sum}({size})'

            # Filter by size dimensions
            if size_dims is not None: 
                df = df[(df[size]>=size_dims[0])&(df[size]<=size_dims[1])]

            # Shared size normalization across all scatter calls so marker areas are consistent
            _vmin, _vmax = None, None
            if display_legend:
                if size_dims is None:
                    _vmin = df[size].min()
                    _vmax = df[size].max()
                else:
                    _vmin = size_dims[0]
                    _vmax = size_dims[1]
                # Guard against degenerate case where all values are equal
                if _vmin == _vmax:
                    _vmax = _vmin + 1e-12
                size_norm = mcolors.Normalize(vmin=_vmin, vmax=_vmax)

    # Set dimensions
    if x_axis_dims==(0,0): x_axis_dims=(min(df[f'{scores_col}_{cond_vals[0]}']),max(df[f'{scores_col}_{cond_vals[0]}']))
    if y_axis_dims==(0,0): y_axis_dims=(min(df[f'{scores_col}_{cond_vals[1]}']),max(df[f'{scores_col}_{cond_vals[1]}']))

    # Generate figure
    fig, ax = plt.subplots(figsize=figsize)

    # with data
    if display_legend==False: size=None
    stys='Change'
    sns.scatterplot( # bottom left
        data=df[(df[f'{scores_col}_{cond_vals[0]}']<=0) & (df[f'{scores_col}_{cond_vals[1]}']<=0)],
        x=f'{scores_col}_{cond_vals[0]}', y=f'{scores_col}_{cond_vals[1]}',
        hue=f'magnitude({scores_col})', edgecolor=edgecol, palette='Blues', 
        style=stys, style_order=stys_order if stys_order else None, markers=mark_order if mark_order else None,
        size=size if display_legend else None, sizes=sizes, size_norm=size_norm,
        legend=False,
        ax=ax, **kwargs)
    sns.scatterplot( # top left
        data=df[(df[f'{scores_col}_{cond_vals[0]}']<=0) & (df[f'{scores_col}_{cond_vals[1]}']>0)],
        x=f'{scores_col}_{cond_vals[0]}', y=f'{scores_col}_{cond_vals[1]}',
        hue=f'magnitude({scores_col})', edgecolor=edgecol, palette='Greens', 
        style=stys, style_order=stys_order if stys_order else None, markers=mark_order if mark_order else None,
        size=size if display_legend else None, sizes=sizes, size_norm=size_norm,
        legend=False,
        ax=ax, **kwargs)
    sns.scatterplot( # bottom right
        data=df[(df[f'{scores_col}_{cond_vals[0]}']>0) & (df[f'{scores_col}_{cond_vals[1]}']<=0)],
        x=f'{scores_col}_{cond_vals[0]}', y=f'{scores_col}_{cond_vals[1]}',
        hue=f'magnitude({scores_col})', edgecolor=edgecol, palette='Oranges', 
        style=stys, style_order=stys_order if stys_order else None, markers=mark_order if mark_order else None,
        size=size if display_legend else None, sizes=sizes, size_norm=size_norm, 
        legend=False,
        ax=ax, **kwargs)
    sns.scatterplot( # top right
        data=df[(df[f'{scores_col}_{cond_vals[0]}']>0) & (df[f'{scores_col}_{cond_vals[1]}']>0)],
        x=f'{scores_col}_{cond_vals[0]}', y=f'{scores_col}_{cond_vals[1]}',
        hue=f'magnitude({scores_col})', edgecolor=edgecol, palette='Reds', 
        style=stys, style_order=stys_order if stys_order else None, markers=mark_order if mark_order else None,
        size=size if display_legend else None, sizes=sizes, size_norm=size_norm, 
        legend=False,
        ax=ax, **kwargs)

    # with x- & y-axis lines
    if display_axis == True:
        ax.plot([x_axis_dims[0], x_axis_dims[1]], [0,0], color='black', linestyle='-', linewidth=1)
        ax.plot([0,0], [y_axis_dims[0], y_axis_dims[1]], color='black', linestyle='-', linewidth=1)

    # with correlation line and coefficient
    if weighted==True and size not in [False,'False','false', None]: # weighted
        coeff = st.weighted_correlation(
            df=df,
            x=f'{scores_col}_{cond_vals[0]}',
            y=f'{scores_col}_{cond_vals[1]}',
            weight=size,
            method=method)
        
        a,b = st.weighted_corr_line(df=df, ax=ax,
                                    x=f'{scores_col}_{cond_vals[0]}', 
                                    y=f'{scores_col}_{cond_vals[1]}', 
                                    weight=size)

    else: # unweighted
        coeff = st.weighted_correlation(
            df=df,
            x=f'{scores_col}_{cond_vals[0]}',
            y=f'{scores_col}_{cond_vals[1]}',
            method=method)
        
        a,b = st.corr_line(df=df, ax=ax,
                            x=f'{scores_col}_{cond_vals[0]}', 
                            y=f'{scores_col}_{cond_vals[1]}')

    # correlation equation string
    m = "?"
    if method == 'pearson': m = "R"
    if method == 'spearman': m = "ρ"
    if method == 'kendall': m = "τ"

    if is_html:
        if np.isfinite(a) and np.isfinite(b):
            if a >= 0:
                corr_eq = f" (y = {b:.2f}·x + {a:.2f}; {m}² = {coeff**2:.2g})"
            else:
                corr_eq = f" (y = {b:.2f}·x - {abs(a):.2f}; {m}² = {coeff**2:.2g})"
        else:
            corr_eq = f" (undefined; {m}² = {coeff**2:.2g})"
    else:
        if np.isfinite(a) and np.isfinite(b):
            if a >= 0:
                corr_eq = f"\n(y = {b:.2f}·x + {a:.2f}; {m}² = {coeff**2:.2g})"
            else:
                corr_eq = f"\n(y = {b:.2f}·x - {abs(a):.2f}; {m}² = {coeff**2:.2g})"
        else:
            corr_eq = f"\n(undefined; {m}² = {coeff**2:.2g})"

    # with legend
    if display_legend == True:
        if size_norm is not None and size is not None: # Add consistent size legend with 5 representative values
            legend_title_props = FontProperties(weight=legend_title_weight, size=legend_title_size)
            if stys is not None and mark_order is not None and stys_order is not None: # Add stys legend too
                legend_vals = np.linspace(_vmin, _vmax, len(mark_order))
                for lv,mark,sty in zip(legend_vals,mark_order,stys_order):
                    plt.scatter([], [], s=np.interp(lv, [_vmin, _vmax], sizes), color='lightgray', label=f'{lv:.2g}; {sty}', marker=mark)
                if is_html:
                    if legend_bbox_to_anchor == (1,1): legend_bbox_to_anchor = (-0.1,-0.15)
                    if legend_ncol == 1: legend_ncol = 3
                    plt.legend(title=legend_title if legend_title!='' else f'{size}; {stys}', 
                                title_fontproperties=legend_title_props, fontsize=legend_size,
                                bbox_to_anchor=legend_bbox_to_anchor, loc=legend_loc, ncol=legend_ncol,
                                columnspacing=legend_columnspacing,    # space between columns
                                handletextpad=legend_handletextpad,    # space between marker and text
                                labelspacing=legend_labelspacing,      # vertical space between entries
                                borderpad=legend_borderpad,            # padding inside legend box
                                handlelength=legend_handlelength)      # marker length
                else:
                    plt.legend(title=legend_title if legend_title!='' else f'{size}; {stys}', 
                                title_fontproperties=legend_title_props, fontsize=legend_size,
                                bbox_to_anchor=legend_bbox_to_anchor, loc=legend_loc, ncol=legend_ncol)
                
            else:
                legend_vals = np.linspace(_vmin, _vmax, 5)
                for lv in legend_vals:
                    plt.scatter([], [], s=np.interp(lv, [_vmin, _vmax], sizes), color='lightgray', label=f'{lv:.2g}')
                plt.legend(title=legend_title if legend_title!='' else size, 
                            title_fontproperties=legend_title_props, fontsize=legend_size,
                            bbox_to_anchor=legend_bbox_to_anchor, loc=legend_loc, ncol=legend_ncol)
    
    # with labels
    if display_labels == True:
        if is_html:
            # For HTML, show labels interactively as tooltips instead of static text
            pts = ax.scatter(
                x=df[f'{scores_col}_{cond_vals[0]}'],
                y=df[f'{scores_col}_{cond_vals[1]}'],
                s=20,
                alpha=0,
                zorder=10 # Above lines (zorder=2) so they don't block hover
            )
            labels_list = df[label].fillna("").astype(str).tolist()
            tooltip = p.SafeHTMLTooltip(pts, labels_list)
            clicker = p.ClickTooltip(pts, labels_list)
            mpld3.plugins.connect(fig, tooltip, clicker)
        else:
            # For static images, keep labels as always-visible text
            for i, l in enumerate(df[label]):
                plt.text(
                    x=df.iloc[i][f'{scores_col}_{cond_vals[0]}'],
                    y=df.iloc[i][f'{scores_col}_{cond_vals[1]}'],
                    s=l
                )
    
    # Set x axis
    if x_axis=='': x_axis=f'{scores_col}_{cond_vals[0]}'
    plt.xlabel(x_axis, fontsize=x_axis_size, fontweight=x_axis_weight,fontfamily=x_axis_font, labelpad=x_axis_pad)
    if x_ticks==[]: 
        if x_ticks_rot==0: plt.xticks(rotation=x_ticks_rot,ha='center',va='top',fontfamily=x_ticks_font,fontsize=x_ticks_size)
        elif x_ticks_rot == 90: plt.xticks(rotation=x_ticks_rot,ha='right',va='center',fontfamily=x_ticks_font,fontsize=x_ticks_size)
        else: plt.xticks(rotation=x_ticks_rot,ha='right',fontfamily=x_ticks_font,fontsize=x_ticks_size)
    else: 
        if x_ticks_rot==0: plt.xticks(ticks=x_ticks,labels=x_ticks,rotation=x_ticks_rot, ha='center',va='top',fontfamily=x_ticks_font,fontsize=x_ticks_size)
        elif x_ticks_rot == 90: plt.xticks(ticks=x_ticks,labels=x_ticks,rotation=x_ticks_rot,ha='right',va='center',fontfamily=x_ticks_font,fontsize=x_ticks_size)
        else: plt.xticks(ticks=x_ticks,labels=x_ticks,rotation=x_ticks_rot,ha='right',fontfamily=x_ticks_font,fontsize=x_ticks_size)

    # Set y axis
    if y_axis=='': y_axis=f'{scores_col}_{cond_vals[1]}'
    plt.ylabel(y_axis, fontsize=y_axis_size, fontweight=y_axis_weight,fontfamily=y_axis_font, labelpad=y_axis_pad)

    if y_ticks==[]: plt.yticks(rotation=y_ticks_rot,fontfamily=y_ticks_font,fontsize=y_ticks_size)
    else: plt.yticks(ticks=y_ticks,labels=y_ticks,rotation=y_ticks_rot,fontfamily=y_ticks_font,fontsize=y_ticks_size)

    # Set title
    if title=='' and file is not None: 
        if space_capitalize: title=re_un_cap(".".join(file.split(".")[:-1]))
        else: ".".join(file.split(".")[:-1])
    title += corr_eq
    plt.title(title, fontsize=title_size, fontweight=title_weight, family=title_font)

    # Save & show fig; return dataframe
    p.save_fig(file=file, fig=fig, dpi=dpi, transparent=transparent, PDB_pt=PDB_pt, icon='scatter')
    if show:
        ext = file.split('.')[-1].lower() if file is not None else ''
        if ext not in ('html', 'json'):
            plt.show()
        else:
            mpld3.show(fig)
    if return_df:
        return df

def heat(df: pd.DataFrame | str, scores_col: str, wt_prot: str, wt_res: int, cutoff_col: str=None, cutoff: float=0, aa: str='aa', label: str='Edit',
        facetx: str=None, facety: str=None, facetx_order: list=None, facety_order: list=None, subplot_titles: str="facet_values",
        file: str=None, edgecol: str='black', lw: int=1, center: float=0, cmap: str="seismic", cmap_WT: str='forestgreen', cmap_not_WT: str='lightgray', sq: bool=False, 
        cbar: bool=True, cbar_label: str=None, cbar_label_size: int=None, cbar_label_weight: str='bold', cbar_tick_size: int=None, cbar_shrink: float=None, cbar_aspect: int=None, cbar_pad: float=None, cbar_orientation: str=None, cbar_mode: str = "figure",
        title: str='', title_size: int=12, title_weight: str='bold', title_font: str='Arial',  figsize: tuple=(6,6), vertical: bool=True,
        x_axis: str='', x_axis_size: int=12, x_axis_weight: str='bold', x_axis_font: str='Arial', x_axis_pad: int=None, x_ticks_size: int = 12, x_ticks_rot: int=None, x_ticks_font: str='Arial',
        y_axis: str='', y_axis_size: int=12, y_axis_weight: str='bold', y_axis_font: str='Arial', y_axis_pad: int=None, y_ticks_size: int = 12, y_ticks_rot: int=None, y_ticks_font: str='Arial',
        dpi: int=0, transparent: bool=True, show: bool=True, space_capitalize: bool = True, **kwargs):
    ''' 
    heat(): creates heatmap plot
    
    Parameters:
    df (dataframe | str): pandas dataframe (or file path) from st.compare()
    scores_col (str): scores column name (e.g. 'log2(FC)')
    wt_prot (str): WT protein sequence
    wt_res (int): WT protein sequence residue start number
    cutoff_col (str, optional): Cutoff column name for masking low-abundance values
    cutoff (float, optional): Cutoff for masking low-abundance values
    aa (str, optional): AA saturation mutagenesis (Options: 'aa' [default], 'aa_subs', 'aa_ins', 'aa_dels'). The 'aa' option makes all amino acid substitutions ('aa_subs'), +1 amino acid insertions ('aa_ins'), and -1 amino acid deletions ('aa_dels').
    label (str, optional): label column name (Default: 'Edit'). Can't be None.
    facetx (str, optional): column name for facet columns (creates one subplot per category in this column, arranged in separate columns)
    facety (str, optional): column name for facet rows (creates one subplot per category in this column, arranged in seperate rows)
    facetx_order (list, optional): order of facet columns
    facety_order (list, optional): order of facet rows
    subplot_titles (str, optional): Subplot titles can be set to facet values (Default: 'facet_values'), facet labels with values ('facet_labels'), custom titles (must provide same number of titles as subplots), or none
    file (str, optional): output plot file path
    edgecol (str, optional): point edge color
    lw (int, optional): line width
    center (float, optional): center value for colormap
    cmap (str, optional): matplotlib color map
    sq (bool, optional): square dimensions (Default: False)
    cmap_WT (str, optional): color for WT values in colorbar
    cmap_not_WT (str, optional): color for non-WT values in colorbar
    cbar (bool, optional): show colorbar (Default: True)
    cbar_label (str, optional): colorbar label
    cbar_label_size (int, optional): colorbar label font size
    cbar_label_weight (str, optional): colorbar label bold, normal, & heavy
    cbar_tick_size (int, optional): colorbar tick font size
    cbar_shrink (float, optional): colorbar shrink factor
    cbar_aspect (int, optional): colorbar aspect ratio
    cbar_pad (float, optional): colorbar padding
    cbar_orientation (str, optional): colorbar orientation ('vertical' | 'horizontal')
    cbar_mode (str, optional): colorbar mode ('figure', 'each', 'none')
    title (str, optional): plot title
    title_size (int, optional): plot title font size
    title_weight (str, optional): plot title bold, italics, etc.
    title_font (str, optional): plot title font
    figsize (tuple, optional): figure size per subplot
    vertical (bool, optional): vertical orientation; otherwise horizontal (Default: True)
    x_axis (str, optional): x-axis name
    x_axis_size (int, optional): x-axis name font size
    x_axis_weight (str, optional): x-axis name bold, italics, etc.
    x_axis_font (str, optional): x-axis font
    x_axis_pad (int, optional): x-axis label padding
    x_ticks_size (int, optional): x-axis ticks font size
    x_ticks_rot (int, optional): x-axis ticks rotation
    x_ticks_font (str, optional): x-ticks font
    y_axis (str, optional): y-axis name
    y_axis_size (int, optional): y-axis name font size
    y_axis_weight (str, optional): y-axis name bold, italics, etc.
    y_axis_font (str, optional): y-axis font
    y_axis_pad (int, optional): y-axis label padding
    y_ticks_size (int, optional): y-axis ticks font size
    y_ticks_rot (int, optional): y-axis ticks rotation
    y_ticks_font (str, optional): y-ticks font
    transparent (bool, optional): whether to make the background transparent when saving the plot (Default: True)
    dpi (int, optional): figure dpi (Default: 1200 for non-HTML, 150 for HTML)
    show (bool, optional): show plot (Default: True)
    space_capitalize (bool, optional): use re_un_cap() method when applicable (Default: True)
    
    Dependencies: matplotlib, seaborn, pandas, & aa_props
    '''
    # Get dataframe from file path if needed
    if type(df)==str:
        df = io.get(pt=df)
    else:
        df = df.copy()
    
    # cbar kwargs
    cbar_kws = dict()
    if cbar_label is not None: cbar_kws['label'] = cbar_label
    else: cbar_kws['label'] = scores_col
    if cbar_shrink is not None: cbar_kws['shrink'] = cbar_shrink
    if cbar_aspect is not None: cbar_kws['aspect'] = cbar_aspect
    if cbar_pad is not None: cbar_kws['pad'] = cbar_pad
    if cbar_orientation is not None: cbar_kws['orientation'] = cbar_orientation

    # Add label info: Before, Number, After, AA properties
    df = add_label_info(df=df, label=label)
    df.drop(columns=[f'{label}_info'], inplace=True)

    # No cutoff column: placeholder that never masks values
    if cutoff_col is None:
        cutoff_col = '_cutoff'
        df[cutoff_col] = np.inf

    # Determine if we are saving to HTML (for interactive behavior)
    if file is not None:
        is_html = file.endswith('.html')
        
        if is_html == True:
            # Match title fontsize for html plots
            x_axis_size=title_size
            y_axis_size=title_size
            x_ticks_size=title_size
            y_ticks_size=title_size

    else:
        is_html = False

    # Set DMS Before & After
    before_ls = []
    after_ls = []

    for (before,after) in t.zip_cols(df=df, cols=['Before','After']):
        
        if len(before)==1 and len(after)==1: # Substitution
            before_ls.append(before)
            after_ls.append(after)

        elif len(before)==1 and len(after)>1: # Insertion
            before_ls.append(before)
            after_ls.append(f"ins{after[1:]}")
        
        elif len(before)>1 and len(after)==1: # Deletion
            before_ls.append(before[:-1])
            if before_ls[-1]==before[0]:
                after_ls.append("del")
            else:
                after_ls.append(f"{before[:-1]}del")

        else: # Complex (multiple changes)
            before_ls.append(before)
            after_ls.append(after)
            
    df['DMS_Before'] = before_ls
    df['DMS_After'] = after_ls

    def dms_region(df_temp: pd.DataFrame, aa_: str) -> pd.DataFrame:
        '''
        dms_region(): Extracts DMS grid data for specified amino acid changes
        '''
        wt_nums = np.arange(wt_res,wt_res+len(wt_prot))

        df_ls = []
        for num in wt_nums: # Iterate through WT protein sequence
            vals=dict() # Create dictionary with all amino acid changes for a given residue
            
            # Create all amino acid changes
            if aa_=='aa_subs': # Substitutions
                vals['DMS_Before']=[wt_prot[num-wt_res]]*len(list(aa_props.keys()))
                vals['AA Number']=[num]*len(list(aa_props.keys()))
                vals['DMS_After']=list(aa_props.keys())
                vals['DMS_Before_Number']=[f"{wt_prot[num-wt_res]}{num}"]*len(list(aa_props.keys()))
            
            elif aa_=='aa_ins': # Insertions
                vals['DMS_Before']=[wt_prot[num-wt_res]]*(len(list(aa_props.keys()))-1)
                vals['AA Number']=[num]*(len(list(aa_props.keys()))-1)
                vals['DMS_After']=[f"ins{aa}" for aa in list(aa_props.keys()) if aa!='*']
                vals['DMS_Before_Number']=[f"{wt_prot[num-wt_res]}{num}"]*(len(list(aa_props.keys()))-1)
            
            elif aa_=='aa_dels': # Deletions
                vals['DMS_Before']=[wt_prot[num-wt_res]]
                vals['AA Number']=[num]
                vals['DMS_After']=["del"]
                vals['DMS_Before_Number']=[f"{wt_prot[num-wt_res]}{num}"]
            
            # Extract scores, label info, and comparison count mean for each amino acid change
            scores_ls=[]
            #label_ls=[]
            cutoff_ls=[]
            
            # Filter to specific residue and WT amino acid
            df_temp2 = df_temp[(df_temp['AA Number']==num) & (df_temp['DMS_Before']==wt_prot[num-wt_res])]

            for DMS_after in vals['DMS_After']:

                # Filter to specific amino acid change
                df_temp3 = df_temp2[df_temp2['DMS_After'] == DMS_after]
                if df_temp3.empty == False: # Present
                    scores_ls.append(df_temp3[scores_col].to_list()[0])
                    #label_ls.append(df_temp3[label].to_list()[0])
                    cutoff_ls.append(df_temp3[cutoff_col].to_list()[0])

                    if df_temp3.shape[0]>1:
                        print(f"Warning: Multiple entries found for {wt_prot[num-wt_res]}{num}{DMS_after}. Using first entry.")

                else: # Absent
                    scores_ls.append(None)
                    #label_ls.append('')
                    cutoff_ls.append(-1)

            vals[scores_col]=scores_ls
            #vals[label]=label_ls
            vals[cutoff_col]=cutoff_ls
            df_ls.append(pd.DataFrame(vals))

        return pd.concat(df_ls, ignore_index=True)
    
    # Global value normalization
    vmin = df[scores_col].min()
    vmax = df[scores_col].max()

    # Build facet layout
    col_vals = _facet_values(df, facetx, order=facetx_order)
    row_vals = _facet_values(df, facety, order=facety_order)
    ncols = len(col_vals)
    nrows = len(row_vals)
    faceting = (facetx is not None) or (facety is not None)

    fig, axes = plt.subplots(
        nrows=nrows,
        ncols=ncols,
        figsize=figsize,
        sharex=facety is not None,
        sharey=facetx is not None
    )
    axes = np.array(axes).reshape(nrows, ncols)

    # Figure-level colorbar
    cbar_ax = None
    draw_fig_cbar = cbar and cbar_mode == "figure"

    if draw_fig_cbar:
        if cbar_orientation == "horizontal":
            cbar_ax = fig.add_axes([0.25, 0.04, 0.5, 0.03])
        else:
            cbar_ax = fig.add_axes([0.92, 0.15, 0.03, 0.7])


    def _build_dms_grid(df_temp: pd.DataFrame):
        df2 = pd.DataFrame()

        if aa == 'aa_subs' or aa == 'aa':
            df2 = pd.concat([
                df2,
                dms_region(
                    df_temp=df_temp[
                        (df_temp['DMS_Before'].str.len() == 1) &
                        (df_temp['DMS_After'].str.len() == 1)
                    ],
                    aa_='aa_subs'
                )
            ], ignore_index=True)

        if aa == 'aa_ins' or aa == 'aa':
            df2 = pd.concat([
                df2,
                dms_region(
                    df_temp=df_temp[df_temp['DMS_After'].str.startswith('ins')],
                    aa_='aa_ins'
                )
            ], ignore_index=True)

        if aa == 'aa_dels' or aa == 'aa':
            df2 = pd.concat([
                df2,
                dms_region(
                    df_temp=df_temp[df_temp['DMS_After'] == 'del'],
                    aa_='aa_dels'
                )
            ], ignore_index=True)

        if aa == 'aa':
            index = list(aa_props.keys()) + ['del'] + [f"ins{key}" for key in aa_props.keys() if key != '*']
        elif aa == 'aa_subs':
            index = list(aa_props.keys())
        elif aa == 'aa_ins':
            index = [f"ins{key}" for key in aa_props.keys() if key != '*']
        elif aa == 'aa_dels':
            index = ['del']
        else:
            raise ValueError("aa must be one of: 'aa', 'aa_subs', 'aa_ins', 'aa_dels'")

        df2_scores = (
            pd.pivot(df2, columns='AA Number', index='DMS_After', values=scores_col)
            .astype(float)
            .reindex(index)
        )

        df2_cutoff = (
            pd.pivot(df2, columns='AA Number', index='DMS_After', values=cutoff_col)
            .astype(float)
            .reindex(index)
        )

        mask_not_WT = np.zeros(df2_scores.shape, dtype=bool)
        mask_WT = np.zeros(df2_scores.shape, dtype=bool)

        nrows_, ncols_ = df2_scores.shape
        for ii in range(nrows_):
            for jj in range(ncols_):
                aa_num = df2_scores.columns[jj]
                ref_row = df2[df2['AA Number'] == aa_num].reset_index(drop=True)

                if ref_row.empty:
                    mask_not_WT[ii, jj] = True
                    continue

                wt_after = ref_row.iloc[0]['DMS_Before']

                if df2_scores.index[ii] == wt_after:
                    mask_WT[ii, jj] = True
                elif np.isnan(df2_scores.iat[ii, jj]) or df2_cutoff.iat[ii, jj] < cutoff:
                    mask_not_WT[ii, jj] = True

        return df2, df2_scores, mask_not_WT, mask_WT


    def _format_cbar(ax):
        if len(ax.collections) == 0:
            return

        cb = ax.collections[0].colorbar
        if cb is None:
            return

        _center = center
        if _center is None:
            _center = (vmin + vmax) / 2

        cb.set_label(
            cbar_label if cbar_label is not None else scores_col,
            fontsize=cbar_label_size,
            fontweight=cbar_label_weight
        )
        cb.set_ticks([vmin, _center, vmax])

        if cbar_tick_size is not None:
            cb.ax.tick_params(labelsize=cbar_tick_size)

    def _draw_panel(df_sub: pd.DataFrame, ax, *, c=None, r=None, i=0, j=0, draw_cbar=False):
        df2, df2_scores, mask_not_WT, mask_WT = _build_dms_grid(df_sub)

        panel_cbar_ax = cbar_ax if draw_fig_cbar and draw_cbar else None

        if vertical:
            sns.heatmap(
                df2_scores,
                mask=mask_not_WT | mask_WT,
                cbar_kws=cbar_kws,
                cmap=cmap,
                center=center,
                vmin=vmin,
                vmax=vmax,
                ax=ax,
                linecolor=edgecol,
                linewidths=lw,
                cbar=draw_cbar,
                cbar_ax=panel_cbar_ax,
                square=sq,
                **kwargs
            )

            sns.heatmap(
                mask_not_WT,
                mask=~mask_not_WT,
                cmap=[cmap_not_WT],
                ax=ax,
                linecolor=edgecol,
                linewidths=lw,
                cbar=False,
                square=sq,
                **kwargs
            )

            sns.heatmap(
                mask_WT,
                mask=~mask_WT,
                cmap=[cmap_WT],
                ax=ax,
                linecolor=edgecol,
                linewidths=lw,
                cbar=False,
                square=sq,
                **kwargs
            )

            x_axis_panel, y_axis_panel = _facet_axis_labels(
                x_axis,
                y_axis,
                x_default="AA",
                y_default="Change",
                facetx=facetx,
                facety=facety,
                c=c,
                r=r,
                j=j,
                i=i,
                ncols=ncols,
                nrows=nrows,
                space_capitalize=space_capitalize
            )

            ax.set_xlabel(x_axis_panel, fontsize=x_axis_size, fontweight=x_axis_weight, fontfamily=x_axis_font, labelpad=x_axis_pad)
            ax.set_ylabel(y_axis_panel, fontsize=y_axis_size, fontweight=y_axis_weight, fontfamily=y_axis_font, labelpad=y_axis_pad)

            ax.set_xticks(np.arange(df2_scores.shape[1]) + 0.5)
            ax.set_xticklabels(df2['DMS_Before_Number'].unique())

            _xrot = 45 if x_ticks_rot is None else x_ticks_rot
            _yrot = 0 if y_ticks_rot is None else y_ticks_rot

            if _xrot == 0:
                plt.setp(ax.get_xticklabels(), rotation=_xrot, ha="center", va="top", rotation_mode="anchor", fontname=x_ticks_font, fontsize=x_ticks_size)
            elif _xrot == 90:
                plt.setp(ax.get_xticklabels(), rotation=_xrot, ha="right", va="center", rotation_mode="anchor", fontname=x_ticks_font, fontsize=x_ticks_size)
            else:
                plt.setp(ax.get_xticklabels(), rotation=_xrot, ha="right", rotation_mode="anchor", fontname=x_ticks_font, fontsize=x_ticks_size)

            ax.set_yticks(np.arange(df2_scores.shape[0]) + 0.5)
            ax.set_yticklabels(df2_scores.index)
            plt.setp(ax.get_yticklabels(), rotation=_yrot, va="center", ha="right", rotation_mode="anchor", fontname=y_ticks_font, fontsize=y_ticks_size)

        else:
            sns.heatmap(
                df2_scores.T,
                mask=(mask_not_WT | mask_WT).T,
                cbar_kws=cbar_kws,
                cmap=cmap,
                center=center,
                vmin=vmin,
                vmax=vmax,
                ax=ax,
                linecolor=edgecol,
                linewidths=lw,
                cbar=draw_cbar,
                cbar_ax=panel_cbar_ax,
                square=sq,
                **kwargs
            )

            sns.heatmap(
                mask_not_WT.T,
                mask=~mask_not_WT.T,
                cmap=[cmap_not_WT],
                ax=ax,
                linecolor=edgecol,
                linewidths=lw,
                cbar=False,
                square=sq,
                **kwargs
            )

            sns.heatmap(
                mask_WT.T,
                mask=~mask_WT.T,
                cmap=[cmap_WT],
                ax=ax,
                linecolor=edgecol,
                linewidths=lw,
                cbar=False,
                square=sq,
                **kwargs
            )

            x_axis_panel, y_axis_panel = _facet_axis_labels(
                x_axis,
                y_axis,
                x_default="AA",
                y_default="Change",
                facetx=facetx,
                facety=facety,
                c=c,
                r=r,
                j=j,
                i=i,
                ncols=ncols,
                nrows=nrows,
                space_capitalize=space_capitalize
            )

            ax.set_ylabel(x_axis_panel, fontsize=x_axis_size, fontweight=x_axis_weight, fontfamily=x_axis_font, labelpad=x_axis_pad)
            ax.set_xlabel(y_axis_panel, fontsize=y_axis_size, fontweight=y_axis_weight, fontfamily=y_axis_font, labelpad=y_axis_pad)

            ax.set_yticks(np.arange(df2_scores.shape[1]) + 0.5)
            ax.set_yticklabels(df2['DMS_Before_Number'].unique())

            _xrot = 0 if x_ticks_rot is None else x_ticks_rot
            _yrot = 45 if y_ticks_rot is None else y_ticks_rot

            plt.setp(ax.get_yticklabels(), rotation=_xrot, va="center", ha="right", rotation_mode="anchor", fontname=x_ticks_font, fontsize=x_ticks_size)

            ax.set_xticks(np.arange(df2_scores.shape[0]) + 0.5)
            ax.set_xticklabels(df2_scores.index)

            if _yrot == 0:
                plt.setp(ax.get_xticklabels(), rotation=_yrot, ha="center", va="top", rotation_mode="anchor", fontname=y_ticks_font, fontsize=y_ticks_size)
            elif _yrot == 90:
                plt.setp(ax.get_xticklabels(), rotation=_yrot, ha="right", va="center", rotation_mode="anchor", fontname=y_ticks_font, fontsize=y_ticks_size)
            else:
                plt.setp(ax.get_xticklabels(), rotation=_yrot, ha="right", rotation_mode="anchor", fontname=y_ticks_font, fontsize=y_ticks_size)

        if draw_cbar:
            _format_cbar(ax)

        ax.set_facecolor("white")

    first_cbar_drawn = False

    for i, r in enumerate(row_vals):
        for j, c in enumerate(col_vals):
            ax = axes[i, j]

            df_sub = _subset_for_facet(df, facetx=facetx, facety=facety, c=c, r=r)

            if len(df_sub) == 0:
                ax.set_visible(False)
                continue

            draw_cbar = False
            if cbar:
                if cbar_mode == "each":
                    draw_cbar = True
                elif cbar_mode == "figure" and not first_cbar_drawn:
                    draw_cbar = True
                    first_cbar_drawn = True

            _draw_panel(df_sub, ax, c=c, r=r, i=i, j=j, draw_cbar=draw_cbar)

            panel_title = _subplot_title(idx=i * ncols + j, c=c, r=r, 
                                        facetx=facetx, facety=facety, subplot_titles=subplot_titles, title=title)

            if panel_title != '':
                ax.set_title(
                    panel_title,
                    fontsize=title_size,
                    fontweight=title_weight,
                    fontfamily=title_font
                )

            if faceting:
                _hide_inner_axis_labels(ax, i=i, j=j, nrows=nrows, ncols=ncols)

    if title == '' and file is not None:
        title = p.re_un_cap(".".join(file.split(".")[:-1]))

    if title != '' and faceting:
        fig.suptitle(title, fontsize=title_size, fontweight=title_weight, fontfamily=title_font)
    elif title != '' and not faceting:
        axes[0, 0].set_title(title, fontsize=title_size, fontweight=title_weight, fontfamily=title_font)

    if draw_fig_cbar:
        if cbar_orientation == "horizontal":
            fig.tight_layout(rect=[0, 0.08, 1, 1])
        else:
            fig.tight_layout(rect=[0, 0, 0.9, 1])
    else:
        fig.tight_layout()

    p.save_fig(file=file, fig=fig, dpi=dpi, transparent=transparent, icon='heat')

    if show:
        ext = file.split('.')[-1].lower() if file is not None else ''
        if ext not in ('html', 'json'):
            plt.show()
        else:
            mpld3.show(fig)

    plt.close()

    return fig, axes
