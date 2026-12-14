# Endogenous Deep Mutational Scans (EDMS)
## Command Line Interface
```shell
edms -h # or edms <TAB>
```

## Package Organization
- gen: input/output, data wrangling, generating plots, and statistics.
    ```shell
    import edms.gen.com as com
    import edms.gen.html as ht
    import edms.gen.image as im
    import edms.gen.io as io
    import edms.gen.plot as p
    import edms.gen.stat as st
    import edms.gen.tidy as t
    ```
- bio: molecular biology & tissue culture workflows.
    ```shell
    import edms.bio.clone as cl
    import edms.bio.dms as dms
    import edms.bio.fastq as fq
    import edms.bio.genbank as gb
    import edms.bio.nanopore as nanopore
    import edms.bio.ngs as ngs
    import edms.bio.pe as pe
    import edms.bio.pegLIT as pegLIT
    import edms.bio.primedesign as primedesign
    import edms.bio.qPCR as qPCR
    import edms.bio.sanger as sanger
    import edms.bio.signature as signature
    import edms.bio.transfect as tf
    ```
- data: interacting with databases.
    ```shell
    import edms.data.cBioPortal as cBP
    import edms.data.cosmic as co
    import edms.data.cvar as cv
    import edms.data.pdb as pdb
    import edms.data.uniprot as uniprot
    ```

## Whole-plasmid nanopore QC

`edms nanopore` scores a barcode-free whole-plasmid nanopore run of a cloned plasmid
library: one pool per nanopore sample, each pool demultiplexed by
[SAVEMONEY](https://doi.org/10.7554/eLife.88794) against its own designed references plus
the parental vector. It answers three questions per well — is the right plasmid in there,
is the functional cassette clean, and what should the bench do about it — and ends in a
clickable HTML page, two worklists and a set of figures.

```shell
edms nanopore stage -c MYLIB.json        # before sequencing: build cluster_src/
edms nanopore run -c MYLIB.json          # after it: every scoring stage, in order
edms nanopore worklist -c MYLIB.json     # or re-run one stage on its own
```

`stage` builds the SAVEMONEY input tree — `fasta/`, `fastq/` and `samples.csv`, with the
cluster path prefix baked in — from the nanopore sheet. It is not part of `run`, which
scores a run that already exists.

The scoring stages, in pipeline order:

| stage | what it does |
|---|---|
| `qc` | per-plasmid read counts, insert comparison, verdict |
| `cassette` | the cassette scored element by element against a background measured from the same consensus |
| `artifacts` | is a flagged difference real, or nanopore consensus smoothing |
| `empty` | consensuses that are backbone with no insert (vector self-ligation) |
| `rescue` | every design found in every pool's raw reads, independent of SAVEMONEY |
| `master` | one row per well, every analysis joined onto the plate map |
| `worklist` | one disposition per well: confirmed / sanger / re-pick / pick-again |
| `plots` | plate map, by-pool and cassette figures, as png + pdf + svg |
| `report` | one self-contained HTML page |

### The cassette is configuration, not code

The only library-specific part is the layout of the insert. A run configuration declares it
as an ordered list of elements: a **constant** element carries its literal sequence and is
located in the insert by search, a **variable** element takes the gap between its
neighbours, and `critical` marks an element whose failure changes what the plasmid does.

An epegRNA cassette has two critical elements that fail independently — the spacer chooses
the target site, the 3' extension carries the edit — separated by a constant scaffold:

```json
"cassette": {
  "elements": [
    {"name": "spacer",   "kind": "variable", "critical": true},
    {"name": "scaffold", "kind": "constant", "seq": "GTTTAAGAGCTATGCTGG..."},
    {"name": "ext",      "kind": "variable", "label": "RTT + PBS",
     "error_label": "RTT/PBS", "critical": true}
  ],
  "windows": [
    {"name": "insert",   "pad": 0},
    {"name": "flank100", "pad": 100, "verdict": "flank",
     "error_label": "the flanking vector"}
  ]
}
```

An ngRNA cassette, with one variable region, is the same thing with one element. Scoring
them separately is what separates a clone that edits the wrong locus from one that edits
the right locus with the wrong sequence; collapsing them into a single window hides the
failure that matters most.

Because 706 epegRNA designs can share only 36 spacers, a spacer does not identify a design.
`rescue` therefore anchors on a constant element and reads the identifying element beside
it, which is one pass over the raw reads rather than one per design:

```json
"rescue": {"anchor": "scaffold", "side": "after", "probe": "ext", "k": 25}
```

Start from the annotated template, which documents every key:

```shell
python -c "import edms.resources, shutil, importlib.resources as r; shutil.copy(r.files(edms.resources)/'nanopore_qc.json', 'MYLIB.json')"
```

### Stage the bare backbone, not just the parental

`vector` lists the reference stems that are **not** designed plasmids; each is reported
present or absent rather than scored. List both the parental vector and the bare backbone,
and stage both:

```json
"vector": ["pMUZ358_8", "bMUZ358_8"],
"stage": {"extra": ["template/pMUZ358_8.fasta", "template/bMUZ358_8.fasta"], ...}
```

The two fail differently at the bench. The parental carries a stuffer that codes for a red
fluorescent protein, so an uncut or re-closed parental makes a red colony and is skipped
when picking. Self-ligated **bare backbone** makes a white colony and gets picked, which
makes it the failure mode that actually survives into the plate — and it is the one that is
easy to leave out of the reference set, because it is not a plasmid anyone ordered.

Run `30-1415026868` gave each pool 12 designs plus the parental only. With no reference of
its own, backbone reads attached to whichever designed plasmid was nearest: `eMUZ380_274`
drew 426 reads in a well that was never inoculated, while the parental reference drew 148
across all 32 pools combined. Staging the backbone makes SAVEMONEY report self-ligation
directly instead.

The `empty` stage still exists and still matters: it matches consensuses against the bare
backbone, which is the only way to catch self-ligation in a run already sequenced without
that reference — including this one.

### What it is checked against

The epegRNA run `30-1415026868` (384 wells, 32 pools, 383 designed references) reproduces
byte for byte from the package plus a config. On that run, 38 designs whose transformation
plates threw red colonies were never inoculated and the list was withheld until after the
analysis: the pipeline called **none of those 39 empty wells a clone, and raised no false
alarm among the 310 it confirmed**. Read count alone is not evidence that a well holds
anything — SAVEMONEY will build a consensus for a reference whose plasmid is absent, and
one of those empty wells drew 426 reads — so it is the insert comparison and the
empty-backbone test that catch them.


## PyPI Instructions
### Install
1. Install edms from PyPI
    ```shell
    pip install edms
    ```
2. Check edms install
    ```shell
    edms -h
    ```
3. Optional: Set up edms autocomplete
    ```shell
    edms autocomplete
    # Follow CLI instructions
    ```
4. Optional: edms fastq {extract_umis,trim_motifs,make_sams,make_bams,bam_umi_tags,group_umis,consensus_umis,bam_to_fastq} need umi_tools, cutadapt, samtools, bowtie2, and fgbio in a seperate environment
    ```shell
    conda create -n umi_tools umi_tools cutadapt samtools bowtie2 fgbio
    ```

### Update
1. Update edms from PyPI
    ```shell
    pip install --upgrade edms
    ```

## GitHub Instructions
### Install
1. Download Anaconda:
    - Mac: https://docs.anaconda.com/anaconda/install/mac-os/
    - Windows: https://docs.anaconda.com/anaconda/install/windows/
    - Linux: https://docs.anaconda.com/anaconda/install/linux/
2. Download Git: https://github.com/git-guides/install-git
3. Clone edms from github:
    ```shell
    cd ~
    mkdir git
    cd git
    git clone https://github.com/marczepeda/edms.git
    cd edms 
    ```
4. Make the environment and install edms:
    ```shell
    conda env create -f edms.yml # When conda asks you to proceed, type "y"
    conda activate edms
    pip install -e . # Include the "."
    edms autocomplete # Optional: set up edms autocomplete; follow CLI instructions
    conda deactivate
    ```
5. Optional: edms fastq {extract_umis,trim_motifs,make_sams,make_bams,bam_umi_tags,group_umis,consensus_umis,bam_to_fastq} need umi_tools, cutadapt, samtools, bowtie2, and fgbio in a seperate environment
    ```shell
    conda create -n umi_tools umi_tools cutadapt samtools bowtie2 fgbio
    ```

### Update
1. Enter the environment and uninstall edms:
    ```shell
    cd ~/git/edms
    conda activate edms
    pip uninstall -y edms
    rm -rf build/ dist/ *.egg-info
    ```
2. Pull latest version from github and install edms:
    ```shell
    git pull origin main
    pip install -e . # Include the "."
    conda deactivate
    ```

## PE Strategies
| Strategy | Description | Reference |
|----------|-------------|---------- |
| PE1 | Cas9(H840A) - M-MLV RT<br>+ pegRNA | [Search-and-replace genome editing without double-strand breaks or donor DNA](https://www.nature.com/articles/s41586-019-1711-4) |
| PE2 | Cas9(H840A) – M-MLV RT(D200N/L603W/T330P/T306K/W313F)<br>+ pegRNA | [Search-and-replace genome editing without double-strand breaks or donor DNA](https://www.nature.com/articles/s41586-019-1711-4) |
| PE3 | Cas9(H840A) – M-MLV RT(D200N/L603W/T330P/T306K/W313F)<br>+ ngRNA (targets non-edited strand) | [Search-and-replace genome editing without double-strand breaks or donor DNA](https://www.nature.com/articles/s41586-019-1711-4) |
| PE4 | Cas9(H840A) – M-MLV RT(D200N/L603W/T330P/T306K/W313F)<br>+ MLH1dn (MMR evasion) | [Enhanced prime editing systems by manipulating cellular determinants of editing outcomes](https://www.cell.com/cell/fulltext/S0092-8674(21)01065-5?_returnURL=https%3A%2F%2Flinkinghub.elsevier.com%2Fretrieve%2Fpii%2FS0092867421010655%3Fshowall%3Dtrue) |
| PE5 | Cas9(H840A) – M-MLV RT(D200N/L603W/T330P/T306K/W313F)<br>+ MLH1dn (MMR evasion)<br>+ ngRNA (targets non-edited strand) | [Enhanced prime editing systems by manipulating cellular determinants of editing outcomes](https://www.cell.com/cell/fulltext/S0092-8674(21)01065-5?_returnURL=https%3A%2F%2Flinkinghub.elsevier.com%2Fretrieve%2Fpii%2FS0092867421010655%3Fshowall%3Dtrue) |
| PE6a-d | Cas9(H840A) – ...<br>PEa: ... - evo-Ec48 RT<br>PEb: ... - evo-Tf1 RT<br>PEc: ... - Tf1 RT variant<br>PEd: ... - M-MLV RT variant | [Phage-assisted evolution and protein engineering yield compact, efficient prime editors](https://www.cell.com/cell/fulltext/S0092-8674(23)00854-1?uuid=uuid%3Acdb9bfe9-fd83-4a51-8a65-51f2e8e5cfe2) |
| PE6e-f | Cas9(H840A) variants – ...<br>M-MLV RT(ΔRNAseH) | [Phage-assisted evolution and protein engineering yield compact, efficient prime editors](https://www.cell.com/cell/fulltext/S0092-8674(23)00854-1?uuid=uuid%3Acdb9bfe9-fd83-4a51-8a65-51f2e8e5cfe2) |
| PE7 | Cas9(H840A) – M-MLV RT(D200N/L603W/T330P/T306K/W313F) - La (RNA binding protein that stabilizes pegRNA)<br>+/- ngRNA (targets non-edited strand) | [Improving prime editing with an endogenous small RNA-binding protein](https://www.nature.com/articles/s41586-024-07259-6) |
| PEmax | Mammalian codon-optimized PE | [Enhanced prime editing systems by manipulating cellular determinants of editing outcomes](https://www.cell.com/cell/fulltext/S0092-8674(21)01065-5?_returnURL=https%3A%2F%2Flinkinghub.elsevier.com%2Fretrieve%2Fpii%2FS0092867421010655%3Fshowall%3Dtrue) |
| pegRNA | spacer - scaffold - RTT - PBS (makes the edit) | [Search-and-replace genome editing without double-strand breaks or donor DNA](https://www.nature.com/articles/s41586-019-1711-4) |
| epegRNA | spacer - scaffold - RTT - PBS - linker - tevoPreQ (makes the edit; more stable pegRNA) | [Engineered pegRNAs improve prime editing efficiency](https://www.nature.com/articles/s41587-021-01039-7) |
| ngRNA | spacer - scaffold (targets non-edited strand) | [Search-and-replace genome editing without double-strand breaks or donor DNA](https://www.nature.com/articles/s41586-019-1711-4) |
| MLH1dn | Dominant negative MLH1 (MMR evasion) | [Enhanced prime editing systems by manipulating cellular determinants of editing outcomes](https://www.cell.com/cell/fulltext/S0092-8674(21)01065-5?_returnURL=https%3A%2F%2Flinkinghub.elsevier.com%2Fretrieve%2Fpii%2FS0092867421010655%3Fshowall%3Dtrue) |
| silent mutations | Larger prime edits are more efficient through bypassing MMR | [Enhanced prime editing systems by manipulating cellular determinants of editing outcomes](https://www.cell.com/cell/fulltext/S0092-8674(21)01065-5?_returnURL=https%3A%2F%2Flinkinghub.elsevier.com%2Fretrieve%2Fpii%2FS0092867421010655%3Fshowall%3Dtrue) |
| La | Small RNA binding protein that stabilizes pegRNA | [Improving prime editing with an endogenous small RNA-binding protein](https://www.nature.com/articles/s41586-024-07259-6) |
| PE-eVLP | Engineered Virus-Like Particle for Prime Editors | [Engineered virus-like particles for transient delivery of prime editor ribonucleoprotein complexes in vivo](https://www.nature.com/articles/s41587-023-02078-y) |
| dNTPs | HSCs have low dNTP levels, limiting reverse transcription | [Enhancing prime editing in hematopoietic stem and progenitor cells by modulating nucleotide metabolism](https://www.nature.com/articles/s41587-024-02266-4) |
| Vpx | HSCs express SAMHD1 (triphosphohydrolase), which depletes dNTPs. Accessory lentiviral protein Vpx, encoded by HIV-2 and simian immunodeficiency viruses (SIVs), associates with the CRL4-DCAF1 E3 ubiquitin ligase to target SAMHD1 for proteasomal degradation. | [Enhancing prime editing in hematopoietic stem and progenitor cells by modulating nucleotide metabolism](https://www.nature.com/articles/s41587-024-02266-4) |
| MLH-SB | Small protein binder that disrupts MLH1 & PMS2 binding (MMR evasion) | [AI-generated small binder improves prime editing (Preprint)](https://www.biorxiv.org/content/10.1101/2024.09.11.612443v1.full) |