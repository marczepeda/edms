'''
Module: nanopore.py
Author: Marc Zepeda
Created: 2026-12-11
Description: Barcode-free whole-plasmid nanopore QC for cloned plasmid libraries (SAVEMONEY)

Scores a SAVEMONEY whole-plasmid run of a pooled plasmid library: one pool per
nanopore sample, every pool demultiplexed against its own designed references
plus the parental vector.  The cassette layout is configuration, not code, so a
library with one variable region (an ngRNA spacer) and a library with two that
fail independently (an epegRNA spacer and 3' extension) run through the same
pipeline.

Usage:
[Sequence helpers]
- read_fasta(): sequence of a .fasta file, upper case, newlines removed
- read_consensus(): sequence and phred of a SAVEMONEY consensus .fastq record
- revcom(): reverse complement
- edit_distance(): Needleman-Wunsch edit distance between two windows
- parse_log(): per-reference assignment table out of a SAVEMONEY .log
- frame(): rotate/orient a consensus so position 0 is the insert start
- cut(): circular slice of a sequence framed at the insert start

[Cassette layout]
- Element: one named stretch of the insert, constant or variable
- Window: a scored region spanning the whole insert plus padding
- Cassette: the element layout of one library's insert
- Config: a whole run - paths, cassette, thresholds, plate map, report
- load_config(): read a run configuration from .json

[Staging]
- stage(): build a SAVEMONEY cluster_src/ - fasta/, fastq/ and samples.csv

[Pipeline stages]
- qc(): per-plasmid read counts, insert comparison, verdict
- cassette_qc(): the cassette scored element by element against background
- artifacts(): is a flagged difference real, or consensus smoothing
- empty_backbone(): consensuses that are backbone with no insert
- identify(): name the design a wrong insert actually holds, and how surely
- rescue(): every design found in every pool's raw reads
- platemap(): well <-> design, parsed from the plate sheet
- master(): one row per well, every analysis joined
- worklist(): one disposition per well
- plots(): plate map, by-pool and cassette figures
- report(): one self-contained HTML page
- combine(): one answer per design across every run of a project
- run(): every scoring stage in order (not stage(), which runs before sequencing)

[What a well's colour and tick mean]
- STATUS / CONFIDENCE / HOLD_CONFIDENCE: the vocabularies, each with the rule
  that puts a well there, so a page can publish what a colour rests on
- bucket(): the outcome a well lands in
- confidence(): how much evidence stands behind that outcome
- hold_confidence(): how firmly a swapped well's new identity is established
- definitions() / definitions_html(): those rules, filled from a run's own
  thresholds and rendered for a page
- gif_path(): the SAVEMONEY alignment map behind one call, when it is on disk
'''
# Import packages
from __future__ import annotations

import csv
import glob
import gzip
import html as _html
import json
import os
import re
import statistics
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import quote

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import pandas as pd

from ..gen import plot as p
from ..utils import check_outpath

# Sequence helpers
_COMP = str.maketrans('ACGTN', 'TGCAN')


def read_fasta(path: str | Path) -> str:
    '''
    read_fasta(): sequence of a .fasta file, upper case, newlines removed

    Parameters:
    path (str | Path, required): .fasta file path
    '''
    with open(path) as f:
        return ''.join(line.strip() for line in f if not line.startswith('>')).upper()


def read_consensus(path: str | Path) -> tuple[str, str]:
    '''
    read_consensus(): sequence and phred of a SAVEMONEY consensus .fastq record

    Returns ('', '') when the file is missing or holds no record; SAVEMONEY
    writes a record with an empty sequence line for a reference nothing was
    assigned to, which is a plasmid absent from the pool rather than a
    consensus that failed to build.

    Parameters:
    path (str | Path, required): consensus .fastq file path
    '''
    if not os.path.exists(path):
        return '', ''
    lines = open(path).read().split('\n')
    if len(lines) < 4:
        return '', ''
    return lines[1].strip().upper(), lines[3].strip()


def revcom(seq: str) -> str:
    '''
    revcom(): reverse complement

    Parameters:
    seq (str, required): nucleotide sequence
    '''
    return seq.translate(_COMP)[::-1]


def edit_distance(a: str, b: str) -> int:
    '''
    edit_distance(): Needleman-Wunsch edit distance between two windows

    Only called when the windows are not already identical, so the cost of a
    pure-python aligner does not matter.

    Parameters:
    a (str, required): first window
    b (str, required): second window
    '''
    if a == b:
        return 0
    n, m = len(a), len(b)
    prev = list(range(m + 1))
    for i in range(1, n + 1):
        cur = [i] + [0] * m
        ai = a[i - 1]
        for j in range(1, m + 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ai != b[j - 1]))
        prev = cur
    return prev[m]


def parse_log(path: str | Path) -> tuple[dict, dict]:
    '''
    parse_log(): per-reference assignment table out of a SAVEMONEY .log

    Returns (totals, per_ref) where totals holds the TOTAL(...) block and
    per_ref maps '<ref>.fasta' -> {classified, assigned, not_assigned}.

    Parameters:
    path (str | Path, required): SAVEMONEY .log file path
    '''
    text = open(path).read()
    block = re.search(r'# assignment_summary\(str\)\n(.*?)(?:\n# |\Z)', text, re.S)
    if not block:
        return {}, {}

    totals, per_ref, current = {}, {}, None
    for line in block.group(1).split('\n'):
        if not line.strip():
            continue
        m = re.match(r'^TOTAL\((\d+)\)', line.strip())
        if m:
            totals['total'] = int(m.group(1))
            current = None
            continue
        # a counts row: "  classified   926   973   1899"
        m = re.match(r'^\s+(classified|assigned|not_assigned|multi_max|garbage)\s+(.*)$', line)
        if m:
            key, rest = m.group(1), m.group(2).split()
            nums = [int(x) for x in rest if x.lstrip('-').isdigit()]
            value = nums[-1] if nums else 0
            (per_ref[current] if current else totals)[key] = value
            continue
        # anything else at column 0 names a reference
        if not line.startswith(' '):
            current = line.strip()
            per_ref[current] = {}
    return totals, per_ref


def frame(ref: str, con: str, qual: str = '', anchor: int = 30) -> tuple[str, str]:
    '''
    frame(): rotate/orient a consensus so position 0 is the insert start

    The reference is built as insert + backbone, so the last `anchor` bases of
    the reference are the backbone 3' end, which precedes the insert on the
    circle.  Anchoring there survives rotation and a junction indel.  Returns
    ('', '') when the anchor is not found in either orientation.

    Parameters:
    ref (str, required): reference sequence (insert + backbone)
    con (str, required): consensus sequence
    qual (str, optional): consensus phred string, rotated alongside (Default: '')
    anchor (int, optional): anchor length taken from the reference 3' end (Default: 30)
    '''
    up = ref[-anchor:]
    for seq, q in ((con, qual), (revcom(con), qual[::-1])):
        doubled = seq + seq
        i = doubled.find(up)
        if i < 0:
            continue
        start = i + anchor
        return doubled[start:start + len(seq)], (q + q)[start:start + len(seq)] if q else ''
    return '', ''


def cut(seq: str, lo: int, hi: int, total: int) -> str:
    '''
    cut(): circular slice of a sequence framed at the insert start

    Parameters:
    seq (str, required): sequence framed so position 0 is the insert start
    lo (int, required): slice start, negative to reach back into the backbone
    hi (int, required): slice end
    total (int, required): length of the circle `seq` came from
    '''
    doubled = seq + seq
    if lo < 0:
        return doubled[total + lo:total] + doubled[:hi]
    return doubled[lo:hi]


# Cassette layout
@dataclass
class Element:
    '''
    Element: one named stretch of the insert, constant or variable

    A constant element carries its literal sequence and is located in the
    insert by search; a variable element takes whatever lies between its
    neighbours.  `critical` marks an element whose failure changes what the
    plasmid does, and so drives the verdict and the bench disposition.

    Attributes:
    name (str): column prefix, e.g. 'spacer'
    kind (str): 'variable' or 'constant'
    seq (str): literal sequence, constant elements only
    label (str): human label for figures and the detail panel, e.g. 'RTT + PBS'
    error_label (str): how a worklist names a failure here, e.g. 'RTT/PBS'
    critical (bool): failure here changes what the plasmid does
    '''
    name: str
    kind: str = 'variable'
    seq: str = ''
    label: str = ''
    error_label: str = ''
    critical: bool = False

    def __post_init__(self):
        if not self.label:
            self.label = self.name
        if not self.error_label:
            self.error_label = self.label
        self.seq = self.seq.upper()
        if self.kind not in ('variable', 'constant'):
            raise ValueError(f"Element '{self.name}': kind must be 'variable' or 'constant'")
        if self.kind == 'constant' and not self.seq:
            raise ValueError(f"Element '{self.name}': a constant element needs a seq")


@dataclass
class Window:
    '''
    Window: a scored region spanning the whole insert plus padding

    `insert` is the whole cassette (pad 0); a padded window reaches into the
    vector either side, which is where the two cloning junctions sit.  The last
    window is also the width used for the background control windows.

    Attributes:
    name (str): column prefix, e.g. 'flank100'
    pad (int): bases either side of the insert
    label (str): human label for the report
    error_label (str): how a worklist names a failure here
    verdict (str): verdict stem, e.g. 'flank' -> 'flank_error'
    '''
    name: str
    pad: int = 0
    label: str = ''
    error_label: str = ''
    verdict: str = ''

    def __post_init__(self):
        if not self.label:
            self.label = self.name
        if not self.error_label:
            self.error_label = self.label
        if not self.verdict:
            self.verdict = self.name


@dataclass
class Cassette:
    '''
    Cassette: the element layout of one library's insert

    Attributes:
    elements (list[Element]): the elements, 5' to 3', partitioning the insert
    windows (list[Window]): whole-insert windows, narrowest first
    anchor (int): anchor length used to frame a consensus
    n_control (int): background control windows per plasmid
    control_anchor (int): anchor length used to place a control window
    '''
    elements: list[Element] = field(default_factory=list)
    windows: list[Window] = field(default_factory=list)
    anchor: int = 30
    n_control: int = 8
    control_anchor: int = 25

    @property
    def critical(self) -> list[Element]:
        '''critical(): elements whose failure changes what the plasmid does, 5' to 3' '''
        return [e for e in self.elements if e.critical]

    @property
    def variables(self) -> list[Element]:
        '''variables(): the variable elements, 5' to 3' '''
        return [e for e in self.elements if e.kind == 'variable']

    @property
    def regions(self) -> list:
        '''regions(): every scored region - elements then windows, in order'''
        return list(self.elements) + list(self.windows)

    @property
    def element_verdicts(self) -> list[str]:
        '''element_verdicts(): the verdict names an element failure can produce'''
        names = []
        if len(self.critical) > 1:
            names.append('+'.join(e.name for e in self.critical) + '_error')
        names += [f'{e.name}_error' for e in self.elements]
        return names

    def by_name(self, name: str):
        '''
        by_name(): the element or window called `name`

        Parameters:
        name (str, required): element or window name
        '''
        for r in self.regions:
            if r.name == name:
                return r
        raise KeyError(f"'{name}' is not an element or window of this cassette")

    def spans(self, insert: str) -> dict[str, tuple[int, int]] | None:
        '''
        spans(): (start, end) of every element and window, in insert-start coordinates

        Constant elements are located in the insert by search, left to right;
        each variable element takes the gap before the next constant, and the
        last one runs to the end of the insert.  Returns None when a constant
        element is not in the design, which means the design does not have this
        cassette's layout.

        Parameters:
        insert (str, required): the designed insert sequence
        '''
        out, cursor, pending = {}, 0, None
        for e in self.elements:
            if e.kind == 'constant':
                i = insert.find(e.seq, cursor)
                if i < 0:
                    return None
                if pending is not None:
                    out[pending] = (cursor, i)
                    pending = None
                elif i != cursor:
                    return None
                out[e.name] = (i, i + len(e.seq))
                cursor = i + len(e.seq)
            else:
                if pending is not None:
                    raise ValueError('two variable elements in a row are not resolvable; '
                                     'separate them with a constant element')
                pending = e.name
        if pending is not None:
            out[pending] = (cursor, len(insert))
        for w in self.windows:
            out[w.name] = (-w.pad, len(insert) + w.pad)
        return out

    def verdict(self, above: list[str], n_control: int) -> str:
        '''
        verdict(): one cassette verdict, worst problem first

        A failure in a critical element outranks one anywhere else, because it
        is the difference between a plasmid that does the wrong thing and a
        plasmid that does the right thing with a scar.

        Parameters:
        above (list[str], required): names of the regions above background
        n_control (int, required): how many control windows the background rests on
        '''
        if n_control < 3:
            return 'no_background'
        if not above:
            return 'clean'
        hot = [e for e in self.critical if e.name in above]
        if len(hot) > 1:
            return '+'.join(e.name for e in hot) + '_error'
        if len(hot) == 1:
            return f'{hot[0].name}_error'
        for e in self.elements:
            if e.name in above:
                return f'{e.name}_error'
        return f'{self.windows[-1].verdict}_error'

    def label_of(self, verdict: str) -> str:
        '''
        label_of(): the human label a cassette verdict names, for a worklist line

        Parameters:
        verdict (str, required): a cassette verdict, e.g. 'spacer+ext_error'
        '''
        if not verdict.endswith('_error'):
            return ''
        stem = verdict[:-len('_error')]
        labels = []
        for part in stem.split('+'):
            try:
                labels.append(self.by_name(part).error_label)
            except KeyError:
                for w in self.windows:
                    if w.verdict == part:
                        labels.append(w.error_label)
                        break
                else:
                    return ''
        return ' and '.join(labels)


def _cassette(raw: dict, where: str = 'cassette') -> Cassette:
    '''
    _cassette(): build and check one cassette layout from its configuration block

    Parameters:
    raw (dict, required): the configuration block
    where (str, optional): its name in the configuration, for error messages
                           (Default: 'cassette')
    '''
    cas = Cassette(
        elements=[Element(**e) for e in raw.get('elements', [])],
        windows=[Window(**w) for w in raw.get('windows', [])],
        anchor=raw.get('anchor', 30),
        n_control=raw.get('n_control', 8),
        control_anchor=raw.get('control_anchor', 25),
    )
    if not cas.elements:
        raise ValueError(f'{where}.elements is required: declare the layout of your insert')
    if not cas.windows:
        cas.windows = [Window('insert'), Window('flank100', pad=100, verdict='flank',
                                                label='cassette ±100 bp',
                                                error_label='the flanking vector')]
    if not cas.critical:
        cas.elements[0].critical = True
    names = [e.name for e in cas.regions]
    if len(set(names)) != len(names):
        raise ValueError(f'{where} element and window names must be unique: {names}')
    kinds = [e.kind for e in cas.elements]
    for a, b in zip(kinds, kinds[1:]):
        if a == b == 'variable':
            raise ValueError('two variable elements in a row are not resolvable; '
                             'separate them with a constant element')
    return cas


@dataclass
class Library:
    '''
    Library: one source of designed plasmids in a run

    A pool can hold plasmids from more than one library, and two libraries
    rarely share a backbone, a cassette layout or an oligo sheet.  Every
    per-reference measurement - where the insert ends, which elements it is
    made of, what it was ordered as - therefore has to be taken from the
    library the reference belongs to rather than from the run as a whole.
    Using the run's backbone on a reference built from a different one moves
    the insert boundary by the difference between them, which silently scores
    a stretch of vector as though it were part of the design.

    The per-well stages that join everything together - master(), worklist(),
    plots(), report() - name their columns from the default library's
    cassette, so a second library should use a subset of its element and
    window names.  Reusing a name keeps one column per region across the run;
    inventing one leaves that library's measurements out of the joined table.

    Attributes:
    name (str): the library's key in the configuration
    match (str): regular expression a reference stem must match to belong here
    backbone (str): backbone .fasta for this library's references
    cassette (Cassette): this library's element layout
    designs (dict): this library's oligo sheet and how a design name is read off it
    '''
    name: str = ''
    match: str = ''
    backbone: str = ''
    cassette: Cassette = field(default_factory=Cassette)
    designs: dict = field(default_factory=dict)

    def design_name(self, raw: str) -> str:
        '''
        design_name(): the design name one of this library's oligo sheet IDs maps to

        Parameters:
        raw (str, required): the value of the sheet's id column
        '''
        m = re.search(self.designs.get('id_regex', r'\.(\d+)'), raw)
        if not m:
            return ''
        return self.designs.get('name_format', '{n}').format(n=m.group(1))


@dataclass
class Config:
    '''
    Config: a whole run - paths, cassette, thresholds, plate map, report

    Attributes:
    name (str): library name, used in figure and page titles
    out_dir (str): directory the outputs are written to
    prefix (str): file-name prefix for every output
    results_dir (str): directory holding the per-pool SAVEMONEY output folders
    fasta_dir (str): directory holding the reference .fasta files
    backbone (str): backbone .fasta; insert length = reference length - backbone length
    vector (str | list): reference stems that are not designed plasmids - the
                         parental vector and, where it was staged, the bare
                         backbone.  A comma-separated string or a list.
    fastq_dir (str): directory holding the raw per-pool .fastq[.gz], for rescue()
    gif (str): relative path template for the alignment GIF, with {pool} and {design}
    cassette (Cassette): the element layout
    designs (dict): the oligo sheet and how a design name is read off it
    libraries (dict): the other libraries this run's pools hold, each naming the
                      reference stems that belong to it and whichever of
                      `backbone`, `cassette` and `designs` differ from the run's
                      own.  A reference no entry matches belongs to the run's
                      own library, so a configuration without this block is a
                      one-library run and behaves exactly as before.
    plate (dict): the plate sheet, pool naming and the never-picked list
    stage (dict): the nanopore sheet, plasmid directory and extra references
                  stage() builds cluster_src/ from, before the run
    rescue_cfg (dict): what the raw-read scan anchors on and probes with
    thresholds (dict): read-count, ambiguity, artifact and rescue cut-offs
    report (dict): page title, narrative notes and the bench protocol
    combine (dict): for a configuration that pulls several runs together - the
                    runs to read, and how a design name says which library it is
    '''
    name: str = 'library'
    out_dir: str = '.'
    prefix: str = 'qc'
    results_dir: str = '.'
    fasta_dir: str = ''
    backbone: str = ''
    vector: str | list = ''
    fastq_dir: str = ''
    gif: str = ''
    cassette: Cassette = field(default_factory=Cassette)
    designs: dict = field(default_factory=dict)
    libraries: dict = field(default_factory=dict)
    plate: dict = field(default_factory=dict)
    stage: dict = field(default_factory=dict)
    rescue_cfg: dict = field(default_factory=dict)
    thresholds: dict = field(default_factory=dict)
    # A spacer cloned with one extra G at its 5' end still works: U6 and 7SK
    # both prefer a G there, and the extra base sits outside the protospacer
    # match.  Set this and such a well is confirmed rather than failed, with the
    # extra base recorded so it is never silently lost.
    accept_extra_5g: bool = False
    report: dict = field(default_factory=dict)
    combine: dict = field(default_factory=dict)
    base: str = '.'

    _THRESHOLDS = {'min_reads': 10, 'good_reads': 100, 'amb_frac': 0.3,
                   'backbone_identity': 0.99, 'artifact_strong_phred': 40,
                   'artifact_strong_errors': 5, 'artifact_weak_phred': 20,
                   'artifact_large_indel': 20,
                   'rescue_k': 25, 'rescue_min_reads': 10, 'foreign_min_reads': 10}

    def __post_init__(self):
        self.thresholds = {**self._THRESHOLDS, **(self.thresholds or {})}
        raw = self.vector if isinstance(self.vector, (list, tuple, set)) else \
            str(self.vector or '').split(',')
        self.vector = [str(v).strip() for v in raw if str(v).strip()]
        self._libs = None
        self._backbones = {}

    @property
    def vectors(self) -> set:
        '''
        vectors(): the reference stems that are not designed plasmids

        The parental vector is one; the bare backbone is the other, wherever a
        run staged it.  Staging the backbone matters because self-ligated
        backbone is the failure that survives picking - an uncut parental
        carries the stuffer and makes a red colony, so the bench skips it,
        while bare backbone makes a white one.  With no reference of its own
        those reads attach to whichever designed plasmid is nearest.  Neither
        stem is scored as a design: each is reported present or absent.
        '''
        return set(self.vector)

    @property
    def libs(self) -> list:
        '''
        libs(): every library in the run, the run's own last

        A configuration with no `libraries` block has exactly one library: the
        run's own backbone, cassette and oligo sheet.  That entry is also what
        a reference no pattern matches falls back to, which is why it is last.
        '''
        if self._libs is None:
            libs = []
            for name, spec in (self.libraries or {}).items():
                spec = spec or {}
                libs.append(Library(
                    name=str(name),
                    match=spec.get('match', ''),
                    backbone=spec.get('backbone') or self.backbone,
                    cassette=(_cassette(spec['cassette'], f'libraries.{name}.cassette')
                              if spec.get('cassette') else self.cassette),
                    designs={**(self.designs or {}), **(spec.get('designs') or {})}))
            libs.append(Library(name='', match='', backbone=self.backbone,
                                cassette=self.cassette, designs=self.designs or {}))
            self._libs = libs
        return self._libs

    def library_of(self, stem: str) -> Library:
        '''
        library_of(): the library a reference belongs to

        Parameters:
        stem (str, required): reference stem, e.g. 'nMUZ380_199'
        '''
        for lib in self.libs:
            if lib.match and re.search(lib.match, stem):
                return lib
        return self.libs[-1]

    def backbone_seq(self, stem: str) -> str:
        '''
        backbone_seq(): the backbone sequence of the library a reference belongs to

        Read once per backbone file and kept, since every reference of a
        library asks for the same one.

        Parameters:
        stem (str, required): reference stem

        Dependencies: library_of(), read_fasta()
        '''
        file = self.path(self.library_of(stem).backbone)
        if not file:
            return ''
        if file not in self._backbones:
            self._backbones[file] = read_fasta(file)
        return self._backbones[file]

    def path(self, value: str) -> str:
        '''
        path(): resolve a configured path against the configuration file's own directory

        Parameters:
        value (str, required): a path from the configuration file
        '''
        if not value:
            return ''
        return value if os.path.isabs(value) else os.path.normpath(os.path.join(self.base, value))

    def out(self, suffix: str) -> str:
        '''
        out(): output file path for one of this run's products

        Parameters:
        suffix (str, required): the part after the prefix, e.g. '_master.csv'
        '''
        return os.path.join(self.path(self.out_dir), f'{self.prefix}{suffix}')

    def pool_key(self, pool: str) -> tuple:
        '''
        pool_key(): sort key for a pool name, numbers read in order

        Parameters:
        pool (str, required): pool name, e.g. 'e3-12'
        '''
        nums = [int(n) for n in re.findall(r'\d+', pool)]
        return (tuple(nums), pool)

    def design_name(self, raw: str) -> str:
        '''
        design_name(): the design name an oligo sheet ID maps to

        Parameters:
        raw (str, required): the value of the sheet's id column

        Dependencies: Library.design_name()
        '''
        return self.libs[-1].design_name(raw)


def load_config(file: str | Path) -> Config:
    '''
    load_config(): read a run configuration from .json

    Parameters:
    file (str | Path, required): configuration .json file path
    '''
    file = Path(file)
    raw = json.loads(file.read_text())
    # a key starting with _ is a comment, so a configuration can document itself
    raw = {k: v for k, v in raw.items() if not k.startswith('_')}
    raw['rescue_cfg'] = raw.pop('rescue', raw.get('rescue_cfg', {})) or {}
    # a configuration that only combines other runs has no sequencing of its
    # own, so it declares no cassette: each run it names brings its own
    spec = raw.pop('cassette', {}) or {}
    cassette = Cassette() if (raw.get('combine') and not spec) else _cassette(spec)
    cfg = Config(cassette=cassette, base=str(file.parent.resolve()), **raw)
    # build every library now, so a bad one is a load error rather than a
    # surprise part-way through a stage
    cfg.libs
    return cfg


# Internal helpers
# the planner writes a design as a number, optionally with its library's letter
# in front and the colony behind: 384, e459, n199, e705c1
_MIX_TOKEN = re.compile(r'^(?P<lib>[A-Za-z]*?)(?P<n>\d+)(?P<colony>[Cc]\d+)?$')


def _sheet_libraries(cfg: Config) -> tuple[dict, str, dict]:
    '''
    _sheet_libraries(): how to read a design name out of a planner cell

    Which letter means which library, and how a number becomes a reference
    name, is the question staging already answers, so the answer is taken from
    the same `stage` block rather than configured twice.  A run with no such
    block has one library and one name format, which is how a plate sheet of
    bare numbers has always been read.

    Returns (name format by library letter, the letter a bare number means,
    aliases by design key).

    Parameters:
    cfg (Config, required): run configuration
    '''
    st = cfg.stage or {}
    fmt = (cfg.designs or {}).get('name_format', '{n}')
    libs = {str(k).strip(): (v or {}).get('name_format', fmt)
            for k, v in (st.get('libraries') or {}).items()}
    default = str(st.get('default_library', '')).strip()
    libs.setdefault(default, fmt)
    aliases = {str(k).strip(): str(v).strip() for k, v in (st.get('aliases') or {}).items()}
    return libs, default, aliases


def _design_of(token: str, libs: dict, default_lib: str, aliases: dict) -> str:
    '''
    _design_of(): the design one planner cell names, or '' where it names none

    Parameters:
    token (str, required): one cell, or one entry of a mix list, e.g. 'e705c1'
    libs (dict, required): name format by library letter
    default_lib (str, required): the letter a bare number means
    aliases (dict, required): design key -> the reference name it really is
    '''
    token = str(token).strip()
    m = _MIX_TOKEN.match(token)
    if not m:
        return ''
    lib = m.group('lib') or default_lib
    if lib not in libs:
        return ''
    key = f'{lib}{m.group("n")}'
    return aliases.get(key, aliases.get(token, libs[lib].format(n=m.group('n'))))


def _write(rows: list[dict], file: str, cols: list[str] | None = None) -> pd.DataFrame:
    '''
    _write(): write rows to .csv and hand them back as a DataFrame

    Parameters:
    rows (list[dict], required): the rows
    file (str, required): output .csv file path
    cols (list[str], optional): column order (Default: None -> the first row's keys)
    '''
    pt = check_outpath(file=file)
    if pt is None:
        raise ValueError(f'Invalid output file path: {file}')
    cols = cols or (list(rows[0].keys()) if rows else [])
    with open(pt, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
    print(f'wrote {pt}')
    return pd.DataFrame(rows, columns=cols)


def _rows(file: str | Path) -> list[dict]:
    '''
    _rows(): read a .csv written by an earlier stage

    Parameters:
    file (str | Path, required): .csv file path
    '''
    with open(file, newline='') as f:
        return list(csv.DictReader(f))


def _runs(results_dir: str):
    '''
    _runs(): (pool, run directory) for every SAVEMONEY run under a results directory

    Parameters:
    results_dir (str, required): directory holding the per-pool output folders
    '''
    logs = sorted(glob.glob(os.path.join(results_dir, '*', '*', '*.log')))
    for log_path in logs:
        run_dir = os.path.dirname(log_path)
        yield os.path.basename(os.path.dirname(run_dir)), run_dir, log_path


def _consensuses(run_dir: str, vectors: set):
    '''
    _consensuses(): (design, consensus path) for every designed reference of one run

    Parameters:
    run_dir (str, required): one SAVEMONEY run directory
    vectors (set, required): reference stems that are not designed plasmids
    '''
    for cons in sorted(glob.glob(os.path.join(run_dir, '*.consensus_with_prior.fastq'))):
        stem = os.path.basename(cons).split('.fasta.')[0]
        if stem in vectors:
            continue
        yield stem, cons


def _compare(ref: str, con: str, insert_len: int, anchor: int = 30,
             accept_extra_5g: bool = False) -> dict:
    '''
    _compare(): locate the insert in a consensus and diff it against the reference

    The reference is built as insert + backbone, so the insert occupies
    ref[:insert_len] and is flanked by backbone[-anchor:] upstream (circularly)
    and backbone[:anchor] downstream.  Anchoring on those two windows survives
    rotation and indels; if either anchor is missing the consensus is reported
    as unanchored.

    Parameters:
    ref (str, required): reference sequence (insert + backbone)
    con (str, required): consensus sequence
    insert_len (int, required): designed insert length
    anchor (int, optional): anchor length (Default: 30)
    accept_extra_5g (bool, optional): call an insert that is the design with one
        extra G at its 5' end 'extra_5g' rather than a mismatch (Default: False)
    '''
    out = {'orientation': '', 'observed_insert': '', 'insert_match': '',
           'insert_diffs': '', 'plasmid_len_delta': '', 'plasmid_mismatches': ''}
    if not con:
        return out

    expected = ref[:insert_len]
    up = ref[-anchor:]
    down = ref[insert_len:insert_len + anchor]

    for orient, seq in (('+', con), ('-', revcom(con))):
        doubled = seq + seq
        i = doubled.find(up)
        if i < 0:
            continue
        j = doubled.find(down, i + anchor)
        if j < 0:
            continue
        observed = doubled[i + anchor:j]
        out['orientation'] = orient
        out['observed_insert'] = observed
        extra_g = (accept_extra_5g and observed[:1] == 'G'
                   and observed[1:] == expected)
        out['insert_match'] = ('yes' if observed == expected
                               else 'extra_5g' if extra_g else 'no')
        if observed == expected:
            out['insert_diffs'] = 0
        elif extra_g:
            out['insert_diffs'] = "extra 5' G"
        elif len(observed) == len(expected):
            out['insert_diffs'] = sum(a != b for a, b in zip(observed, expected))
        else:
            out['insert_diffs'] = f'indel({len(observed) - len(expected):+d})'
        out['plasmid_len_delta'] = len(seq) - len(ref)
        if len(seq) == len(ref):
            # the insert begins immediately after the upstream anchor, and the
            # reference itself begins at the insert, so that index is the shared frame
            start = i + anchor
            rot = doubled[start:start + len(ref)]
            out['plasmid_mismatches'] = sum(a != b for a, b in zip(rot, ref))
        return out

    out['orientation'] = 'unanchored'
    out['plasmid_len_delta'] = len(con) - len(ref)
    return out


def _verdict(assigned: int, classified: int, not_assigned: int, insert_match: str,
             min_reads: int, good_reads: int, amb_frac: float) -> str:
    '''
    _verdict(): one call per plasmid, worst problem first

    Parameters:
    assigned (int, required): reads assigned to this reference
    classified (int, required): reads classified in this pool
    not_assigned (int, required): classified reads that went to no single reference
    insert_match (str, required): 'yes', 'extra_5g', 'no', 'unanchored', or ''
        for no consensus
    min_reads (int, required): below this a plasmid fails
    good_reads (int, required): below this a plasmid is flagged LOW_READS
    amb_frac (float, required): not_assigned/classified above this flags AMBIGUOUS
    '''
    if assigned == 0:
        # savemoney still writes a consensus record for a reference nothing was
        # assigned to; the sequence line is just empty.  That is a plasmid that
        # is absent from the pool, not a consensus that failed to build.
        return 'FAIL_NO_READS'
    if insert_match == '':
        return 'NO_CONSENSUS'
    if insert_match == 'unanchored':
        return 'CHECK_MANUALLY'
    if assigned < min_reads:
        return 'FAIL_LOW_READS'
    if insert_match == 'no':
        return 'FAIL_WRONG_INSERT'
    flags = []
    if insert_match == 'extra_5g':
        flags.append('EXTRA_5G')
    if classified and not_assigned / classified > amb_frac:
        flags.append('AMBIGUOUS')
    if assigned < good_reads:
        flags.append('LOW_READS')
    return 'PASS' + ('(' + ','.join(flags) + ')' if flags else '')


# Pipeline stages
def qc(cfg: Config) -> tuple[pd.DataFrame, pd.DataFrame]:
    '''
    qc(): per-plasmid read counts, insert comparison, verdict

    Walks the SAVEMONEY output tree, parses each run's .log assignment summary
    for read counts, compares each consensus to its designed reference and
    calls whether the plasmid was successfully generated.

    Parameters:
    cfg (Config, required): run configuration

    Dependencies: parse_log(), read_fasta(), read_consensus(), _compare(), _verdict()
    '''
    th = cfg.thresholds
    results_dir, fasta_dir = cfg.path(cfg.results_dir), cfg.path(cfg.fasta_dir)

    rows, group_rows = [], []
    for group, run_dir, log_path in _runs(results_dir):
        totals, per_ref = parse_log(log_path)
        total = totals.get('total', 0)
        garbage = totals.get('garbage', 0)
        group_rows.append({
            'group_name': group,
            'total_reads': total,
            'classified': totals.get('classified', 0),
            'assigned': totals.get('assigned', 0),
            'garbage': garbage,
            'garbage_frac': round(garbage / total, 3) if total else '',
            'n_refs': len(per_ref),
        })

        for ref_name, counts in per_ref.items():
            stem = ref_name[:-6] if ref_name.endswith('.fasta') else ref_name
            ref_path = os.path.join(fasta_dir, f'{stem}.fasta')
            con_path = os.path.join(run_dir, f'{ref_name}.consensus_with_prior.fastq')

            ref = read_fasta(ref_path) if os.path.exists(ref_path) else ''
            # None = no consensus record at all; '' = a record SAVEMONEY wrote
            # with an empty sequence line, i.e. a plasmid absent from the pool
            con = None
            if os.path.exists(con_path):
                lines = open(con_path).read().split('\n')
                con = lines[1].strip().upper() if len(lines) >= 4 else None

            is_vector = stem in cfg.vectors
            # the insert ends where this reference's own backbone begins, which
            # is not the same place for two libraries built on different ones
            lib = cfg.library_of(stem)
            backbone_len = len(cfg.backbone_seq(stem))
            insert_len = (len(ref) - backbone_len) if (backbone_len and ref and not is_vector) else 0

            cmp = (_compare(ref, con, insert_len, lib.cassette.anchor,
                            cfg.accept_extra_5g)
                   if (ref and insert_len > 0)
                   else {'orientation': '', 'observed_insert': '', 'insert_match': '',
                         'insert_diffs': '',
                         'plasmid_len_delta': ('' if con is None else len(con) - len(ref)),
                         'plasmid_mismatches': ''})

            assigned = counts.get('assigned', 0)
            classified = counts.get('classified', 0)
            not_assigned = counts.get('not_assigned', 0)

            if is_vector:
                call = 'VECTOR_PRESENT' if assigned >= th['min_reads'] else 'VECTOR_ABSENT'
            elif con is None:
                call = 'NO_CONSENSUS'
            else:
                im = 'unanchored' if cmp['orientation'] == 'unanchored' else cmp['insert_match']
                call = _verdict(assigned, classified, not_assigned, im,
                                th['min_reads'], th['good_reads'], th['amb_frac'])

            rows.append({
                'group_name': group, 'reference': stem, 'is_vector': is_vector,
                'classified': classified, 'assigned': assigned, 'not_assigned': not_assigned,
                'ambiguous_frac': round(not_assigned / classified, 3) if classified else '',
                'ref_len': len(ref), 'consensus_len': (len(con) if con else ''),
                'expected_insert': ref[:insert_len] if insert_len else '',
                'observed_insert': cmp['observed_insert'],
                'insert_match': cmp['insert_match'], 'insert_diffs': cmp['insert_diffs'],
                'plasmid_len_delta': cmp['plasmid_len_delta'],
                'plasmid_mismatches': cmp['plasmid_mismatches'],
                'verdict': call,
            })

    if not rows:
        raise FileNotFoundError(f'No SAVEMONEY .log files under {results_dir}/*/*/ '
                                '- is results_dir right?')

    df = _write(rows, cfg.out('_qc.csv'))
    df_group = _write(group_rows, cfg.out('_qc_by_group.csv'))

    plasmids = [r for r in rows if not r['is_vector']]
    tally = Counter(r['verdict'] for r in plasmids)
    print(f'{len(plasmids)} plasmids across {len(group_rows)} groups')
    for k in sorted(tally, key=lambda k: (-tally[k], k)):
        print(f'  {tally[k]:4d}  {k}')
    return df, df_group


def cassette_qc(cfg: Config) -> pd.DataFrame:
    '''
    cassette_qc(): the cassette scored element by element against background

    Each element and window is compared against a background error rate
    measured from control windows of the same width elsewhere in the same
    consensus, located by anchor rather than by coordinate so a junction indel
    is not charged to the background.  Nanopore consensus is not error-free
    anywhere, so 'clean' means 'no worse than this plasmid's own backbone'
    rather than 'zero differences'.

    Parameters:
    cfg (Config, required): run configuration

    Dependencies: read_fasta(), read_consensus(), frame(), cut(), edit_distance()
    '''
    fasta_dir = cfg.path(cfg.fasta_dir)
    default = cfg.cassette
    first_var = default.variables[0].name if default.variables else default.elements[0].name
    out = []

    for group, run_dir, _ in _runs(cfg.path(cfg.results_dir)):
        for stem, cons in _consensuses(run_dir, cfg.vectors):
            fa = os.path.join(fasta_dir, stem + '.fasta')
            if not os.path.exists(fa):
                continue
            cas = cfg.library_of(stem).cassette
            control = cas.windows[-1]
            fv = cas.variables[0].name if cas.variables else cas.elements[0].name
            bb = cfg.backbone_seq(stem)
            ref = read_fasta(fa)
            ilen = len(ref) - len(bb)
            if ilen <= 0:
                continue
            sp = cas.spans(ref[:ilen])
            seq, qual = read_consensus(cons)
            row = {'group_name': group, 'reference': stem, 'insert_len': ilen,
                   f'{fv}_len': (sp[fv][1] - sp[fv][0]) if sp else -1,
                   'consensus_len': len(seq)}
            if not seq:
                row['status'] = 'no_consensus'
                out.append(row)
                continue
            if sp is None:
                missing = next(e.name for e in cas.elements if e.kind == 'constant')
                row['status'] = f'no_{missing}_in_design'
                out.append(row)
                continue
            con = frame(ref, seq, anchor=cas.anchor)[0]
            if not con:
                row['status'] = 'unanchored'
                out.append(row)
                continue

            total, ctotal = len(ref), len(con)
            for region in cas.regions:
                lo, hi = sp[region.name]
                want = cut(ref, lo, hi, total)
                got = cut(con, lo, hi, ctotal)
                row[f'{region.name}_len'] = len(want)
                row[f'{region.name}_errors'] = edit_distance(want, got)
            for e in cas.critical:
                row[f'{e.name}_exact'] = 'yes' if row[f'{e.name}_errors'] == 0 else 'no'

            # Background from control windows in the backbone, located by anchor.
            w = row[f'{control.name}_len']
            ctrl = []
            span = total - w - ilen - control.pad
            if span > 0:
                for k in range(cas.n_control):
                    off = control.pad + ilen + int(k * span / cas.n_control)
                    if off + w > total:
                        break
                    anchor = ref[off:off + cas.control_anchor]
                    pos = con.find(anchor)
                    if pos < 0 or pos + w > ctotal:
                        continue
                    ctrl.append(edit_distance(ref[off:off + w], con[pos:pos + w]))
            row['control_windows'] = len(ctrl)
            row['control_median_errors'] = statistics.median(ctrl) if ctrl else ''
            row['control_max_errors'] = max(ctrl) if ctrl else ''
            rate = (statistics.mean(ctrl) / w) if ctrl else None
            row['background_per_kb'] = round(1000 * rate, 2) if rate is not None else ''

            above = []
            for region in cas.regions:
                n, L = row[f'{region.name}_errors'], row[f'{region.name}_len']
                exp = rate * L if rate is not None else 0
                row[f'{region.name}_expected'] = round(exp, 2) if rate is not None else ''
                hot = n > exp
                row[f'{region.name}_above_background'] = ('yes' if hot else 'no') if ctrl else ''
                if hot:
                    above.append(region.name)

            row['junction_verdict'] = cas.verdict(above, len(ctrl))
            row['status'] = 'scored'
            out.append(row)

    # every library's regions, so a second library's columns are written rather
    # than quietly dropped by the writer
    critical = [e for lib in cfg.libs for e in lib.cassette.critical]
    cols = ['group_name', 'reference', 'status', 'junction_verdict', 'insert_len',
            f'{first_var}_len', 'consensus_len'] + [f'{e.name}_exact' for e in critical]
    for region in [r for lib in cfg.libs for r in lib.cassette.regions]:
        cols += [f'{region.name}_len', f'{region.name}_errors', f'{region.name}_expected',
                 f'{region.name}_above_background']
    cols += ['control_windows', 'control_median_errors', 'control_max_errors',
             'background_per_kb']
    cols = list(dict.fromkeys(cols))
    df = _write(out, cfg.out('_cassette_qc.csv'), cols)

    scored = [r for r in out if r.get('status') == 'scored']
    print(f'{len(out)} plasmids, {len(scored)} scored')
    print('  status          :', dict(Counter(r.get('status') for r in out)))
    for e in {e.name: e for e in critical}.values():
        print(f'  {e.name} exact    :', dict(Counter(r.get(f'{e.name}_exact') for r in scored)))
    print('  cassette verdict:', dict(Counter(r.get('junction_verdict') for r in scored)))
    bgs = [r['background_per_kb'] for r in scored if r.get('background_per_kb') != '']
    if bgs:
        print(f'  background      : median {statistics.median(bgs):.2f}/kb, max {max(bgs):.2f}/kb')
    return df


def _call(qs: list, errors: int, agree: str, want_len: int,
          delta: int, th: dict) -> str:
    '''
    _call(): is this difference real, consensus smoothing, or not yet decidable

    Parameters:
    qs (list, required): consensus phred over the element window
    errors (int, required): differences counted in that element
    agree (str, required): 'yes', 'no', or '' when the without-prior consensus
                           could not be located and so says nothing either way
    want_len (int, required): length of the expected element
    delta (int, required): consensus length minus reference length
    th (dict, required): thresholds
    '''
    strong = qs and min(qs) >= th['artifact_strong_phred']
    weak = qs and min(qs) >= th['artifact_weak_phred']
    if strong and want_len and errors > th['artifact_strong_errors']:
        call = 'real'
    elif weak and agree == 'yes':
        call = 'real'
    elif weak or agree == 'yes':
        call = 'uncertain'
    else:
        call = 'likely_artifact'
    # a big length change that nothing corroborates is Sanger's to settle
    if call == 'real' and agree != 'yes' and abs(delta) >= th['artifact_large_indel']:
        call = 'uncertain'
    return call


def _artifact_target(cas: Cassette, want: str):
    '''
    _artifact_target(): the element an artifact check examines in one cassette

    The configured element is the run's, and a second library need not have an
    element of that name; where it does not, its own last critical element is
    the one that carries the edit.

    Parameters:
    cas (Cassette, required): the cassette to look in
    want (str, required): the configured element name, or '' for none
    '''
    if want:
        try:
            return cas.by_name(want)
        except KeyError:
            pass
    return cas.critical[-1]


def artifacts(cfg: Config) -> pd.DataFrame:
    '''
    artifacts(): is a flagged difference real, or consensus smoothing

    Two independent tests per flagged clone:
      1. consensus phred over the element window - a real difference is called
         confidently, an artifact usually is not
      2. agreement between SAVEMONEY's with_prior and without_prior consensus -
         the prior pulls a noisy consensus toward the reference, so a
         difference that survives both is not the prior's doing

    A difference that is high-quality AND present in both consensuses is real.

    One exception overrides the pair of them.  A consensus short or long by tens
    of bases is more often the assembler collapsing a region than a real indel:
    an oligo synthesis error is a base or three, not fifty.  Phred says nothing
    useful there, because the bases either side of a collapse are called just as
    confidently as any other.  So a length difference of at least
    `artifact_large_indel` that the without-prior consensus does not corroborate
    is `uncertain` however clean the quality looks, which sends the clone to
    Sanger rather than to the bin.  MUZ380 round 1 called eMUZ380_4 real on 284
    reads and an indel of -55; re-sequencing the same DNA found a perfect
    insert.
    The element examined is the last critical element of the cassette, the one
    that carries the edit.

    Parameters:
    cfg (Config, required): run configuration

    Dependencies: cassette_qc() output, read_fasta(), read_consensus(), frame()
    '''
    th = cfg.thresholds
    fasta_dir = cfg.path(cfg.fasta_dir)
    want = cfg.report.get('artifact_element') or ''
    jr = {(r['group_name'], r['reference']): r for r in _rows(cfg.out('_cassette_qc.csv'))}
    out = []

    for group, run_dir, _ in _runs(cfg.path(cfg.results_dir)):
        for stem, cons in _consensuses(run_dir, cfg.vectors):
            j = jr.get((group, stem))
            if not j or j['status'] != 'scored' or j['junction_verdict'] == 'clean':
                continue
            fa = os.path.join(fasta_dir, stem + '.fasta')
            if not os.path.exists(fa):
                continue
            cas = cfg.library_of(stem).cassette
            target = _artifact_target(cas, want)
            bb = cfg.backbone_seq(stem)
            ref = read_fasta(fa)
            ilen = len(ref) - len(bb)
            sp = cas.spans(ref[:ilen])
            if sp is None:
                continue
            wp, wq = read_consensus(cons)
            np_ = read_consensus(cons.replace('with_prior', 'without_prior'))[0]
            fwp, fq = frame(ref, wp, wq, anchor=cas.anchor)
            fnp = frame(ref, np_, '1' * len(np_), anchor=cas.anchor)[0] if np_ else ''
            if not fwp:
                continue
            e0, e1 = sp[target.name]
            want, got, gotq = ref[e0:e1], fwp[e0:e1], fq[e0:e1]
            qs = [ord(c) - 33 for c in gotq] if gotq else []

            # Locate the window in the no-prior consensus by anchor, shortening
            # the anchor until it matches -- that consensus is noisier, and a
            # 25-mer that happens to span an error would otherwise report
            # 'could not tell' as if it were evidence against the difference.
            agree = ''
            if fnp:
                for alen in (25, 20, 15, 12):
                    anc = ref[max(0, e0 - alen):e0]
                    pos = fnp.find(anc)
                    if pos >= 0:
                        seen = fnp[pos + len(anc):pos + len(anc) + len(want)]
                        agree = 'yes' if seen == got else 'no'
                        break

            errors = int(j[f'{target.name}_errors'])
            delta = len(wp) - len(ref)
            row = {'group_name': group, 'reference': stem,
                   'junction_verdict': j['junction_verdict']}
            for e in cas.critical:
                row[f'{e.name}_errors'] = j[f'{e.name}_errors']
            row.update({
                f'{target.name}_len': len(want),
                f'{target.name}_min_phred': min(qs) if qs else '',
                f'{target.name}_mean_phred': round(sum(qs) / len(qs), 1) if qs else '',
                'no_prior_agrees': agree,
                'plasmid_len_delta': delta,
                f'expected_{target.name}': want, f'observed_{target.name}': got,
                # A handful of differences at high phred could still be the
                # consensus smoothing over a noisy column; dozens of them cannot.
                'call': _call(qs, errors, agree, len(want), delta, th),
            })
            out.append(row)

    cols = ['group_name', 'reference', 'junction_verdict']
    cols += [f'{e.name}_errors' for lib in cfg.libs for e in lib.cassette.critical]
    targets = [_artifact_target(lib.cassette, want) for lib in cfg.libs]
    cols += [f'{t.name}_{s}' for t in targets for s in ('len', 'min_phred', 'mean_phred')]
    cols += ['no_prior_agrees', 'plasmid_len_delta']
    cols += [f'{p}_{t.name}' for t in targets for p in ('expected', 'observed')]
    cols += ['call']
    df = _write(out, cfg.out('_artifact.csv'), list(dict.fromkeys(cols)))
    print(f'{len(out)} flagged clones assessed')
    print('  call:', dict(Counter(r['call'] for r in out)))
    return df


def empty_backbone(cfg: Config) -> pd.DataFrame:
    '''
    empty_backbone(): consensuses that are backbone with no insert

    Self-ligation of the cut vector gives a plasmid that is the backbone and
    nothing else.  SAVEMONEY still assigns reads from it to whichever reference
    it matches best - every reference in a pool shares that backbone - so it
    surfaces as a consensus that will not anchor, roughly one insert shorter
    than expected.  Matching the consensus straight against the backbone
    separates that from a genuinely failed consensus.

    Parameters:
    cfg (Config, required): run configuration

    Dependencies: read_fasta(), read_consensus(), _match_rate()
    '''
    fasta_dir = cfg.path(cfg.fasta_dir)
    rows = []
    for group, run_dir, _ in _runs(cfg.path(cfg.results_dir)):
        for stem, cons in _consensuses(run_dir, cfg.vectors):
            fa = os.path.join(fasta_dir, stem + '.fasta')
            if not os.path.exists(fa):
                continue
            bb = cfg.backbone_seq(stem)
            ref = read_fasta(fa)
            seq = read_consensus(cons)[0]
            if not seq:
                continue
            ilen = len(ref) - len(bb)
            delta = len(seq) - len(ref)
            # Only worth testing when the consensus is short by about an insert.
            # The tolerance can never reach half an insert, or the window would
            # span zero and a full-length plasmid would answer to it: a 21 nt
            # spacer is inside a flat +/-60 bp of its own backbone, and the
            # identity test cannot separate them either, since 21 bases in 8.8 kb
            # leave a correct plasmid 99.8% identical to the bare backbone.
            tol = min(60, ilen // 2)
            if not (-(ilen + tol) <= delta <= -(ilen - tol)):
                continue
            rate = _match_rate(bb, seq)
            cut_off = cfg.thresholds['backbone_identity']
            rows.append({'group_name': group, 'reference': stem,
                         'consensus_len': len(seq), 'ref_len': len(ref),
                         'insert_len': ilen, 'len_delta': delta,
                         'backbone_identity': round(rate, 5) if rate else '',
                         'empty_backbone': 'yes' if (rate and rate >= cut_off) else 'no'})
    cols = ['group_name', 'reference', 'consensus_len', 'ref_len', 'insert_len',
            'len_delta', 'backbone_identity', 'empty_backbone']
    df = _write(rows, cfg.out('_empty.csv'), cols)
    yes = [r for r in rows if r['empty_backbone'] == 'yes']
    print(f'{len(rows)} candidates tested, {len(yes)} are empty backbone')
    for r in yes:
        print(f"  {r['group_name']:8s} {r['reference']:16s} con={r['consensus_len']} "
              f"delta={r['len_delta']:+5d} identity={r['backbone_identity']}")
    return df


def _match_rate(ref: str, seq: str) -> float | None:
    '''
    _match_rate(): best identity of seq against a circular ref, or None

    Seeds on several 40-mers so one error-rich window cannot hide a true match.

    Parameters:
    ref (str, required): circular reference, e.g. the bare backbone
    seq (str, required): consensus sequence
    '''
    best = None
    d = ref + ref
    for orient in (seq, revcom(seq)):
        for frac in (0.0, 0.2, 0.4, 0.6):
            off = int(len(orient) * frac)
            k = orient[off:off + 40]
            if len(k) < 40:
                continue
            i = d.find(k)
            if i < 0:
                continue
            start = (i - off) % len(ref)
            rot = d[start:start + len(orient)]
            if len(rot) < len(orient):
                continue
            mm = sum(a != b for a, b in zip(rot, orient))
            r = 1 - mm / len(orient)
            if best is None or r > best:
                best = r
    return best


def _reads(path: str):
    '''
    _reads(): the sequence line of every record in a .fastq or .fastq.gz

    Parameters:
    path (str, required): .fastq or .fastq.gz file path
    '''
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rt') as f:
        for i, line in enumerate(f):
            if i % 4 == 1:
                yield line.strip().upper()


def _pool_fastq(cfg: Config, pool: str) -> str:
    '''
    _pool_fastq(): the raw reads of one pool, wherever the run put them

    Parameters:
    cfg (Config, required): run configuration
    pool (str, required): pool name
    '''
    results_dir, fastq_dir = cfg.path(cfg.results_dir), cfg.path(cfg.fastq_dir)
    for cand in (os.path.join(results_dir, pool, f'{pool}.fastq'),
                 os.path.join(results_dir, pool, f'{pool}.fastq.gz'),
                 os.path.join(fastq_dir, f'{pool}.fastq') if fastq_dir else '',
                 os.path.join(fastq_dir, f'{pool}.fastq.gz') if fastq_dir else '',
                 os.path.join(results_dir, 'fastq', f'{pool}.fastq'),
                 os.path.join(results_dir, 'fastq', f'{pool}.fastq.gz')):
        if cand and os.path.exists(cand):
            return cand
    return ''


def designs(cfg: Config) -> dict[str, dict]:
    '''
    designs(): design -> insert, edit and element sequences, from the oligo sheets

    One sheet per library, each read with that library's own cassette, so a
    design's elements are the ones it was actually built from.  A library that
    names no sheet of its own contributes nothing here rather than being read
    off another library's.

    Parameters:
    cfg (Config, required): run configuration

    Dependencies: Cassette.spans(), Library.design_name()
    '''
    out, seen = {}, set()
    for lib in cfg.libs:
        d = lib.designs
        sheet = cfg.path(d.get('sheet', ''))
        if not sheet:
            if lib.name:
                continue
            raise ValueError('designs.sheet is required: '
                             'the oligo sheet the library was ordered from')
        # two libraries can share a sheet and read different names off it, but
        # reading the same sheet the same way twice is just work
        if (sheet, d.get('id_regex', ''), d.get('name_format', '')) in seen:
            continue
        seen.add((sheet, d.get('id_regex', ''), d.get('name_format', '')))
        id_col = d.get('id_col', 'ID')
        insert_col = d.get('insert_col', 'Insert')
        edit_col = d.get('edit_col', '')
        with open(sheet, encoding='utf-8-sig', newline='') as f:
            for r in csv.DictReader(f):
                name = lib.design_name(r[id_col])
                if not name:
                    continue
                insert = r[insert_col].strip().upper()
                spans = lib.cassette.spans(insert)
                out[name] = {
                    'oligo_id': r[id_col], 'insert': insert,
                    'edit': r.get(edit_col, '') if edit_col else '',
                    'elements': ({k: insert[max(v[0], 0):v[1]] for k, v in spans.items()}
                                 if spans else {}),
                }
    return out


def _two_nearest(obs: str, pool: dict) -> tuple:
    '''
    _two_nearest(): the closest member of a library, and how far the next one sits

    The runner-up is what says whether an identification is unambiguous.  An
    exact hit with the next member 30 bases away names one design and only
    that design; an exact hit with another member one base behind it names a
    neighbourhood, and the well has to be read as such.

    Parameters:
    obs (str, required): the observed insert
    pool (dict, required): {insert sequence: design name} for one library

    Returns: (nearest name, its distance or None, runner-up distance or None)

    Dependencies: edit_distance()
    '''
    best, bd, second = '', None, None
    for seq, name in pool.items():
        # edit distance is at least the length difference, so anything further
        # apart in length than the runner-up can beat neither place
        bound = second if second is not None else bd
        if bound is not None and abs(len(seq) - len(obs)) > bound:
            continue
        d = edit_distance(obs, seq)
        if bd is None or d < bd:
            best, bd, second = name, d, bd
        elif second is None or d < second:
            second = d
    return best, bd, second


def hold_confidence(reads: int, margin: int | None, th: dict, margin_cut: int = 2) -> str:
    '''
    hold_confidence(): how firmly a swapped well's new identity is established

    A swap is only ever called on an exact match, so this does not grade how
    close the match is - it is exact - but the evidence behind it: how deep
    the well was read, and whether any other member of the library sits close
    enough that the consensus could as easily be that one.

    Parameters:
    reads (int, required): reads assigned to this reference
    margin (int|None, required): distance to the next-nearest member, None
        when the library holds no other member to compete
    th (dict, required): the run's thresholds
    margin_cut (int, optional): differences the runner-up must keep for the
        identification to count as unambiguous (Default: 2)

    Returns: 'high', 'medium' or 'low'
    '''
    if reads < th.get('min_reads', 10):
        return 'low'
    clear = margin is None or margin >= margin_cut
    if reads >= th.get('good_reads', 100) and clear:
        return 'high'
    return 'medium'


def identify(cfg: Config) -> pd.DataFrame:
    '''
    identify(): name the design a wrong insert actually holds

    Every consensus that does not match its own design is matched against the
    whole library it belongs to, never across libraries - an ngRNA spacer is
    compared with the other ngRNA spacers, not with epegRNA inserts, which are
    a different length and could only ever match by accident.

    An exact hit on another member is a swap: the well holds a real plasmid,
    just not the one it is labelled with.  Everything else is reported with the
    distance to its own design alongside the distance to the nearest other
    member, because a consensus one base off its own design is a synthesis
    error, not a swap, however close some other member happens to sit.

    A well no colony was ever picked into cannot be a swap, whatever its
    consensus says: there is nothing in it to be mislabelled, and reads under
    its reference came from its pool-mates.  Those are reported too, because an
    exact hit on a pool-mate is the signature of that bleed-through, but they
    are never named as holding anything.

    Parameters:
    cfg (Config, required): run configuration

    Dependencies: designs(), _two_nearest(), hold_confidence()
    '''
    lib = designs(cfg)
    if not lib:
        raise ValueError('identify needs designs.sheet: the library to match against')

    nopick = set()
    npk = cfg.path(cfg.plate.get('not_picked', ''))
    if npk and os.path.exists(npk):
        nopick = {r['design'] for r in _rows(npk)}

    # one pool of candidates per library, so a match can only come from the
    # library the well belongs to
    members = defaultdict(dict)
    for name, m in lib.items():
        members[cfg.library_of(name).name][m['insert']] = \
            members[cfg.library_of(name).name].get(m['insert'], name)

    rows = []
    for r in _rows(cfg.out('_qc.csv')):
        obs = (r.get('observed_insert') or '').strip().upper()
        exp = (r.get('expected_insert') or '').strip().upper()
        if r.get('is_vector') == 'True' or not obs or obs == exp:
            continue
        if r.get('insert_match') == 'extra_5g':
            continue
        stem = r['reference']
        pool = members.get(cfg.library_of(stem).name, {})
        own = edit_distance(obs, exp) if exp else ''
        hit, dist, margin = _two_nearest(obs, pool)
        own_n = int(own) if own != '' else None
        if stem in nopick:
            # no colony went into this well, so nothing here is mislabelled
            kind = ('pool-mate read into an empty well' if dist == 0 and hit != stem
                    else 'well never picked')
        elif not hit:
            kind = 'no library to match against'
        elif dist == 0 and hit != stem:
            kind = 'swap'
        elif own_n is not None and (dist is None or own_n <= dist):
            kind = 'own design, with errors'
        else:
            kind = 'nearer another member'
        a = _number(stem)
        b = _number(hit)
        rows.append({
            'group_name': r['group_name'], 'reference': stem,
            'verdict': r.get('verdict', ''), 'assigned': r.get('assigned', ''),
            'kind': kind, 'holds': hit if kind == 'swap' else '',
            'holds_confidence': hold_confidence(int(r.get('assigned') or 0), margin,
                                                cfg.thresholds) if kind == 'swap' else '',
            'runner_up': '' if margin is None else margin,
            'nearest': hit, 'nearest_dist': '' if dist is None else dist,
            'own_dist': own, 'offset': (b - a) if (a is not None and b is not None) else '',
            'observed_len': len(obs), 'expected_len': len(exp),
            'observed_insert': obs,
        })

    cols = ['group_name', 'reference', 'kind', 'holds', 'holds_confidence', 'runner_up',
            'nearest', 'nearest_dist', 'own_dist', 'offset', 'verdict', 'assigned',
            'observed_len', 'expected_len', 'observed_insert']
    df = _write(rows, cfg.out('_identity.csv'), cols)
    tally = Counter(r['kind'] for r in rows)
    print(f'{len(rows)} wells whose insert differs from its design')
    for k in sorted(tally, key=lambda k: (-tally[k], k)):
        print(f'  {tally[k]:4d}  {k}')
    swaps = [r for r in rows if r['kind'] == 'swap']
    if swaps:
        off = Counter(r['offset'] for r in swaps)
        print('  swap offsets:', dict(sorted(off.items(), key=lambda kv: -kv[1])))
    return df


def _number(design: str) -> int | None:
    '''_number(): the design number, or None when the name carries none'''
    m = re.search(r'(\d+)$', design or '')
    return int(m.group(1)) if m else None


def _pool_refs(cfg: Config) -> dict[str, list[str]]:
    '''
    _pool_refs(): which designs belong in which pool

    Read from the SAVEMONEY samples sheet when one is configured, otherwise
    from the references each run was actually given.

    Parameters:
    cfg (Config, required): run configuration
    '''
    out = defaultdict(list)
    samples = cfg.path(cfg.rescue_cfg.get('samples', ''))
    if samples and os.path.exists(samples):
        with open(samples, newline='') as f:
            for r in csv.DictReader(f):
                stem = os.path.basename(r['ref_fname']).replace('.fasta', '')
                if stem not in cfg.vectors:
                    out[r['group_name'].strip()].append(stem)
        return dict(out)
    for group, run_dir, log_path in _runs(cfg.path(cfg.results_dir)):
        for ref_name in parse_log(log_path)[1]:
            stem = ref_name[:-6] if ref_name.endswith('.fasta') else ref_name
            if stem not in cfg.vectors:
                out[group].append(stem)
    return dict(out)


def rescue(cfg: Config) -> pd.DataFrame:
    '''
    rescue(): every design found in every pool's raw reads

    SAVEMONEY can only report on references it was given, so a plasmid sitting
    in the wrong well is invisible to it twice over: absent from the pool it
    was expected in, and unnamed in the pool it actually landed in.  This
    searches the raw reads directly.

    Which element identifies a design is library-specific.  Where a constant
    element sits beside the identifying one, reads are anchored on the constant
    sequence and read off the bases next to it, which is one pass over the
    reads rather than one per design; where there is no such anchor, each
    design's own probe is searched directly.

    Parameters:
    cfg (Config, required): run configuration

    Dependencies: designs(), _pool_refs(), _pool_fastq(), _reads()
    '''
    cas, rc, th = cfg.cassette, cfg.rescue_cfg, cfg.thresholds
    K = int(rc.get('k', th['rescue_k']))
    probe_name = rc.get('probe') or cas.critical[-1].name
    side = rc.get('side', 'after')
    anchor_name = rc.get('anchor', _default_anchor(cas, probe_name, side))
    anchor_len = int(rc.get('anchor_len', 25))

    lib = designs(cfg)
    pool_refs = _pool_refs(cfg)
    used = sorted({x for v in pool_refs.values() for x in v})

    # One probe per used design, taken from the identifying element.  Keep only
    # probes unique across the whole used set, so a hit names exactly one design.
    counts, cand = Counter(), {}
    for n in used:
        seq = lib.get(n, {}).get('elements', {}).get(probe_name, '')
        if not seq:
            continue
        probe = seq[:K] if side == 'after' else seq[-K:]
        cand[n] = probe
        counts[probe] += 1
    probes = {probe: n for n, probe in cand.items() if counts[probe] == 1}
    ambiguous = [n for n, probe in cand.items() if counts[probe] > 1]
    print(f'{len(used)} designs in play; {len(probes)} with a unique {K}-mer probe, '
          f'{len(ambiguous)} ambiguous')

    anchor_seq = ''
    if anchor_name:
        el = cas.by_name(anchor_name)
        if el.kind != 'constant':
            raise ValueError(f"rescue anchor '{anchor_name}' must be a constant element")
        anchor_seq = el.seq[-anchor_len:] if side == 'after' else el.seq[:anchor_len]

    rows = []
    for pool in sorted(pool_refs, key=cfg.pool_key):
        fq = _pool_fastq(cfg, pool)
        if not fq:
            print(f'  {pool}: no reads found')
            continue
        hits, n_reads = Counter(), 0
        if anchor_seq:
            # Searching every read for every probe is O(designs x reads) and far
            # too slow.  The anchor is constant, so instead locate it once per
            # read and look up the K bases beside it, which name the design.
            anchors = ((anchor_seq, False), (revcom(anchor_seq), True))
            for seq in _reads(fq):
                n_reads += 1
                seen = set()
                for anc, rc_strand in anchors:
                    start = 0
                    while True:
                        i = seq.find(anc, start)
                        if i < 0:
                            break
                        start = i + 1
                        if (side == 'after') != rc_strand:
                            probe = seq[i + len(anc):i + len(anc) + K]
                        else:
                            # on this strand the probe lies on the other side of
                            # the anchor, reverse-complemented
                            if i < K:
                                continue
                            probe = seq[i - K:i]
                        if rc_strand:
                            probe = revcom(probe)
                        name = probes.get(probe)
                        if name:
                            seen.add(name)
                for name in seen:
                    hits[name] += 1
        else:
            rc_probes = {revcom(probe): n for probe, n in probes.items()}
            for seq in _reads(fq):
                n_reads += 1
                seen = {n for probe, n in probes.items() if probe in seq}
                seen |= {n for probe, n in rc_probes.items() if probe in seq}
                for name in seen:
                    hits[name] += 1

        expected = set(pool_refs[pool])
        for name, c in hits.items():
            rows.append({'group_name': pool, 'design': name,
                         'reads_with_probe': c, 'pool_reads': n_reads,
                         'expected_here': name in expected,
                         'home_pool': next((g for g, v in pool_refs.items() if name in v), '')})
        # only a design with a probe of its own can be looked for, so say how
        # many those are: a pool whose designs share an identifying element is
        # thinly covered, not empty
        found = set(hits)
        askable = expected & set(probes.values())
        print(f'  {pool}: {n_reads} reads | expected {len(expected)}, '
              f'{len(askable)} with a probe | found {len(found & askable)}, '
              f'{len(found - expected)} foreign')

    return _write(rows, cfg.out('_rescue.csv'),
                  ['group_name', 'design', 'reads_with_probe', 'pool_reads',
                   'expected_here', 'home_pool'])


def _default_anchor(cas: Cassette, probe_name: str, side: str) -> str:
    '''
    _default_anchor(): the constant element next to the identifying one, if there is one

    Parameters:
    cas (Cassette, required): the element layout
    probe_name (str, required): the identifying element's name
    side (str, required): 'after' to anchor 5' of the probe, 'before' to anchor 3' of it
    '''
    names = [e.name for e in cas.elements]
    if probe_name not in names:
        return ''
    i = names.index(probe_name)
    j = i - 1 if side == 'after' else i + 1
    if 0 <= j < len(cas.elements) and cas.elements[j].kind == 'constant':
        return cas.elements[j].name
    return ''


def platemap(cfg: Config) -> tuple[dict, dict]:
    '''
    platemap(): well <-> design, parsed from the plate sheet

    Parsing the sheet rather than computing a position from the design number
    keeps a transposed column or a well picked twice intact, which is exactly
    what a plate map is for.

    A cell is read the way the planner writes one, so a plate that carries two
    libraries maps as readily as a plate of bare numbers; a cell that names no
    design is skipped, which is what the columns of working notes beside the
    grid amount to.

    Returns (well_of, grid) where well_of maps a design to every (plate, row,
    col) it occupies and grid maps (plate, row, col) to its design.

    Parameters:
    cfg (Config, required): run configuration

    Dependencies: _sheet_libraries(), _design_of()
    '''
    pl = cfg.plate
    rows_label = pl.get('rows', 'ABCDEFGH')
    n_cols = int(pl.get('n_cols', 12))
    block = re.compile(pl.get('block_regex', r'96-well\s+(\d+)'))
    libs, default_lib, aliases = _sheet_libraries(cfg)

    well_of, grid, plate = {}, {}, None
    with open(cfg.path(pl['sheet'])) as f:
        for raw in f:
            cells = [c.strip() for c in raw.replace('\r', '').rstrip('\n').split(',')]
            if not cells or not cells[0]:
                continue
            m = block.match(cells[0])
            if m:
                plate = int(m.group(1))
                continue
            if plate and cells[0] in rows_label:
                row = cells[0]
                for j, v in enumerate(cells[1:n_cols + 1], start=1):
                    d = _design_of(v, libs, default_lib, aliases)
                    if not d:
                        continue
                    grid[(plate, row, j)] = d
                    # a design picked twice keeps every well it occupies
                    well_of.setdefault(d, []).append((plate, row, j))
    return well_of, grid


def pool_lookup(cfg: Config) -> dict:
    '''
    pool_lookup(): design -> pool, read from a nanopore sheet

    A first round pools one plate row per sample, so the pool follows from the
    well and `plate.pool_format` is enough.  A re-pick round gathers wells from
    anywhere on the plates into a few pools, and then only the sheet knows
    which pool a design went into.  Configure `plate.pools` with that sheet to
    use it; without it this returns {} and pool_of() falls back to the format.

    Parameters:
    cfg (Config, required): run configuration

    Dependencies: _sheet_libraries(), _design_of()
    '''
    pl = cfg.plate.get('pools')
    if not pl:
        return {}
    pool_col = pl.get('pool_col', 'nanopore_name')
    mix_col = pl.get('mix_col', 'plasmid_mix')
    libs, default_lib, aliases = _sheet_libraries(cfg)
    out = {}
    with open(cfg.path(pl['sheet']), encoding='utf-8-sig', newline='') as f:
        for r in csv.DictReader(f):
            pool = r[pool_col].strip()
            for token in str(r[mix_col]).strip().strip('[]').split(','):
                name = _design_of(token, libs, default_lib, aliases)
                if name:
                    out[name] = pool
    return out


def pool_of(cfg: Config, plate: int, row: str, design: str = '',
            lookup: dict | None = None) -> str:
    '''
    pool_of(): the pool a well was sequenced in

    Parameters:
    cfg (Config, required): run configuration
    plate (int, required): plate number
    row (str, required): plate row letter
    design (str, optional): design in the well; only a sheet lookup uses it
    lookup (dict, optional): design -> pool from pool_lookup(), built once by
                             the caller rather than per well (Default: None)

    Dependencies: pool_lookup()
    '''
    if lookup is None:
        lookup = pool_lookup(cfg)
    if design and design in lookup:
        return lookup[design]
    rows_label = cfg.plate.get('rows', 'ABCDEFGH')
    fmt = cfg.plate.get('pool_format', '{plate}-{row_index}')
    return fmt.format(plate=plate, row=row, row_index=rows_label.index(row) + 1)


def master(cfg: Config) -> pd.DataFrame:
    '''
    master(): one row per well, every analysis joined onto the plate map

    Parameters:
    cfg (Config, required): run configuration

    Dependencies: qc(), cassette_qc(), artifacts(), platemap(), designs()
    '''
    cas = cfg.cassette
    target = cas.by_name(cfg.report.get('artifact_element') or cas.critical[-1].name)
    q = {(r['group_name'], r['reference']): r for r in _rows(cfg.out('_qc.csv'))}
    j = {(r['group_name'], r['reference']): r for r in _rows(cfg.out('_cassette_qc.csv'))}
    a = {(r['group_name'], r['reference']): r for r in _rows(cfg.out('_artifact.csv'))}
    # identify() is optional: without it a wrong insert is simply unnamed
    idn = ({(r['group_name'], r['reference']): r for r in _rows(cfg.out('_identity.csv'))}
           if os.path.exists(cfg.out('_identity.csv')) else {})
    _, grid = platemap(cfg)
    lib = designs(cfg)
    # a re-pick round sequences a handful of wells from across the plates, so
    # its master is those wells, not every well on the plate map
    lookup = pool_lookup(cfg)

    # wells where no colony was picked (red on the transformation plate).  These
    # are not clone failures, and keeping them apart is the only way the pass
    # rate means anything.
    nopick = set()
    npk = cfg.path(cfg.plate.get('not_picked', ''))
    if npk and os.path.exists(npk):
        nopick = {r['design'] for r in _rows(npk)}

    out = []
    for (plate, row, col), design in sorted(grid.items()):
        if lookup and design not in lookup:
            continue
        pool = pool_of(cfg, plate, row, design, lookup)
        qr, jr, ar = q.get((pool, design), {}), j.get((pool, design), {}), a.get((pool, design), {})
        m = lib.get(design, {})
        rec = {
            'plate': plate, 'well': f'{row}{col}', 'row': row, 'col': col, 'pool': pool,
            'design': design, 'picked': 'no' if design in nopick else 'yes',
            'oligo_id': m.get('oligo_id', ''), 'edit': m.get('edit', ''),
            'verdict': qr.get('verdict', 'NOT_IN_RUN'),
            'assigned': qr.get('assigned', ''), 'classified': qr.get('classified', ''),
            'ambiguous_frac': qr.get('ambiguous_frac', ''),
            'insert_match': qr.get('insert_match', ''), 'insert_diffs': qr.get('insert_diffs', ''),
            'consensus_len': qr.get('consensus_len', ''), 'ref_len': qr.get('ref_len', ''),
            'junction_status': jr.get('status', ''),
            'junction_verdict': jr.get('junction_verdict', ''),
            'holds': idn.get((pool, design), {}).get('holds', ''),
            'holds_offset': idn.get((pool, design), {}).get('offset', ''),
            'holds_confidence': idn.get((pool, design), {}).get('holds_confidence', ''),
            'nearest_design': idn.get((pool, design), {}).get('nearest', ''),
            'nearest_dist': idn.get((pool, design), {}).get('nearest_dist', ''),
        }
        for e in cas.elements:
            rec[f'{e.name}_errors'] = jr.get(f'{e.name}_errors', '')
            if e.critical:
                rec[f'{e.name}_exact'] = jr.get(f'{e.name}_exact', '')
        for w in cas.windows:
            if w.pad:
                rec[f'{w.name}_errors'] = jr.get(f'{w.name}_errors', '')
        rec.update({
            'background_per_kb': jr.get('background_per_kb', ''),
            'artifact_call': ar.get('call', ''),
            f'{target.name}_min_phred': ar.get(f'{target.name}_min_phred', ''),
            'no_prior_agrees': ar.get('no_prior_agrees', ''),
            'expected_insert': qr.get('expected_insert', ''),
            'observed_insert': qr.get('observed_insert', ''),
        })
        out.append(rec)

    df = _write(out, cfg.out('_master.csv'))
    print(f'{len(out)} wells' + (f' of {len(grid)} on the plate map' if lookup else ''))
    picked = [r for r in out if r['picked'] == 'yes']
    print(f"{len(out) - len(picked)} wells never picked; "
          f"{sum(r['verdict'].startswith('PASS') for r in picked)}/{len(picked)} picked wells pass")
    return df


def worklist(cfg: Config) -> pd.DataFrame:
    '''
    worklist(): one disposition per well, decided worst problem first

      pick-again   no colony was ever picked into the well, so there is nothing
                   to have failed
      re-pick      nothing usable in the well - no reads, wrong plasmid, empty
                   backbone, or a confirmed error in a functional element
      sanger       a call the sequencing cannot settle on its own - too few
                   reads, an unanchored consensus, or a difference that could
                   still be consensus noise
      confirmed    every critical element exact, cassette at background

    The split matters because re-picking is a day of bench work per plate and
    Sanger is a handful of reactions; sending an uncertain call to the wrong
    queue either wastes the day or ships a plasmid with the wrong sequence.

    Parameters:
    cfg (Config, required): run configuration

    Dependencies: master(), empty_backbone(), rescue()
    '''
    cas, th = cfg.cassette, cfg.thresholds
    rows = _rows(cfg.out('_master.csv'))
    empty = {(r['group_name'], r['reference']) for r in _rows(cfg.out('_empty.csv'))
             if r['empty_backbone'] == 'yes'}
    foreign = defaultdict(list)
    rescue_csv = cfg.out('_rescue.csv')
    if os.path.exists(rescue_csv):
        for r in _rows(rescue_csv):
            # one read is index hopping; a real occupant leaves many
            if r['expected_here'] == 'False' and int(r['reads_with_probe']) >= th['foreign_min_reads']:
                foreign[r['group_name']].append(
                    (r['design'], int(r['reads_with_probe']), r['home_pool']))

    element_errors = set(cas.element_verdicts)
    window_errors = {f'{w.verdict}_error' for w in cas.windows}
    keep = ['plate', 'well', 'pool', 'design', 'oligo_id', 'edit', 'verdict',
            'junction_verdict', 'assigned'] + [f'{e.name}_errors' for e in cas.critical] + \
           ['artifact_call']

    out_rows = []
    for r in rows:
        key = (r['pool'], r['design'])
        v, jv, ac = r['verdict'], r['junction_verdict'], r['artifact_call']
        action, issue = 'confirmed', ''

        if r.get('picked') == 'no':
            # never inoculated: whatever reads this reference drew came from
            # elsewhere in the pool, so none of the QC below is about this well
            action, issue = 'pick-again', 'never picked (red colony)'
            if int(r['assigned'] or 0) >= 20:
                issue += f"; its reference still drew {r['assigned']} reads from the pool"
        elif key in empty:
            action, issue = 're-pick', 'empty backbone (vector self-ligation)'
        elif v == 'FAIL_NO_READS':
            action, issue = 're-pick', 'no reads: nothing detectable in the pool'
        elif v == 'FAIL_WRONG_INSERT' and r.get('holds'):
            # the well holds a real plasmid of a different design.  Sending the
            # bench back to that colony risks picking the same wrong one again,
            # so relabel it and pick this design somewhere else.
            action = 're-pick'
            issue = (f'holds {r["holds"]}'
                     + (f' ({r["holds_offset"]} from this design)'
                        if r.get('holds_offset') not in (None, '') else '')
                     + ' - keep and relabel the well; pick this design elsewhere')
        elif v == 'FAIL_WRONG_INSERT':
            if ac == 'real':
                el = cas.label_of(jv)
                action, issue = 're-pick', (f'error in {el} (confirmed)' if el
                                            else 'wrong insert (confirmed)')
            elif ac == 'likely_artifact':
                action, issue = 'sanger', 'insert differs, but looks like consensus noise'
            else:
                action, issue = 'sanger', 'wrong insert (uncertain)'
        elif r['insert_match'] == 'extra_5g':
            # the cassette still scores this as a spacer difference, correctly -
            # it is one.  It is just one we accept, so say so and move on.
            action, issue = 'confirmed', "spacer carries an extra 5' G (accepted)"
        elif v == 'CHECK_MANUALLY':
            action, issue = 'sanger', 'consensus would not anchor'
        elif v == 'FAIL_LOW_READS':
            if r['insert_match'] == 'yes':
                action, issue = 'sanger', 'too few reads to call'
            elif ac == 'real':
                # name the element: "wrong sequence" and "too few reads" send the
                # bench to different places, and this is the former
                el = cas.label_of(jv) or 'the cassette'
                action, issue = 're-pick', f'error in {el} (confirmed, on few reads)'
            else:
                action, issue = 'sanger', 'too few reads and insert differs'
        elif jv in element_errors:
            el = cas.label_of(jv)
            if ac == 'real':
                action, issue = 're-pick', f'error in {el} (confirmed)'
            elif ac == 'likely_artifact':
                action, issue = 'confirmed', f'{el} differs, but looks like consensus noise'
            else:
                action, issue = 'sanger', f'error in {el} (uncertain)'
        elif jv in window_errors:
            action, issue = 'sanger', 'error outside the cassette'

        occ = foreign.get(r['pool'], [])
        note = ''
        if action == 're-pick' and occ:
            note = 'pool also contains ' + ', '.join(f'{d} ({n} reads, home {h})'
                                                     for d, n, h in occ)
        out_rows.append({**{k: r.get(k, '') for k in keep},
                         'action': action, 'issue': issue, 'note': note})

    df = _write(out_rows, cfg.out('_worklist.csv'))
    tally = Counter(r['action'] for r in out_rows)
    npk = [r for r in out_rows if r['action'] == 'pick-again']
    done = [r for r in out_rows if r['action'] != 'pick-again']
    print(f'{len(out_rows)} wells')
    if done:
        print(f"{len(npk)} never picked; of the {len(done)} picked wells, "
              f"{sum(r['action'] == 'confirmed' for r in done)} confirmed "
              f"({100 * sum(r['action'] == 'confirmed' for r in done) / len(done):.0f}%)")
    for k in ('confirmed', 'sanger', 're-pick', 'pick-again'):
        print(f'  {tally.get(k, 0):4d}  {k}')
    return df


# One status vocabulary, shared by the figures and every HTML page so the two
# can never drift.  Ordered worst-known-last, which is the order a legend
# reads in.
# Every outcome a well can land in: its key, its colour, the short label a
# legend shows, and the rule that puts a well there.  The rule is written out
# because a colour on a plate map is a claim about a plasmid, and a reader has
# to be able to check what the claim rests on.  {min_reads}, {good_reads},
# {amb}, {identity} and {indel} are filled from the run's own thresholds, so a
# run that moves a cut-off says so rather than quoting the default back.
STATUS = [
    ('PASS', '#2b7a4b', 'sequence confirmed',
     'At least {good_reads} reads assigned to this reference; the consensus '
     'insert matches the designed insert base for base over its whole length, '
     'anchored on {anchor} bp of backbone either side; every cassette element '
     'scores clean; and no more than {amb} of the pool&rsquo;s classified reads '
     'went to no single reference.'),
    ("PASS(+5'G)", '#5ba45f', "confirmed, spacer carries an extra 5' G",
     'Everything <i>sequence confirmed</i> requires, except that the spacer is '
     'the designed one with a single extra G in front and nothing else changed. '
     'Accepted only when the run sets <code>accept_extra_5g</code>: U6 and 7SK '
     'both prefer a G at +1, and the extra base sits outside the protospacer '
     'match. Any other difference still fails.'),
    ('PASS(flagged)', '#8bc34a', 'confirmed on few or ambiguous reads',
     'The insert matches base for base and the cassette is clean, but the '
     'evidence is thinner: between {min_reads} and {good_reads} reads, or more '
     'than {amb} of the pool&rsquo;s classified reads went to no single '
     'reference. The sequence is right; how firmly it is established is not.'),
    ('EDIT_ERROR', '#f2a900', 'error inside the cassette',
     'Enough reads, and the consensus anchors on the designed insert, but an '
     'element inside the cassette differs from its design &mdash; the edit '
     'itself, a scaffold, a linker. The plasmid exists and is wrong in a '
     'known place, which the panel names.'),
    ('SWAPPED', '#7b2d8e', 'holds a different design, identified',
     'The insert is not this design&rsquo;s, and it is an exact match &mdash; '
     'zero differences &mdash; to a different member of the same library. The '
     'DNA is good and only the label is wrong, so the well is worth keeping '
     'and relabelling. Matching is never done across libraries.'),
    ('WRONG_INSERT', '#c1403d', 'wrong insert, not identified',
     'At least {min_reads} reads and a consensus that anchors, but the insert '
     'is neither this design&rsquo;s nor an exact match to any other member of '
     'the library. Something is in the well; nothing here says what.'),
    ('EMPTY_BACKBONE', '#6b4ea3', 'vector self-ligation',
     'The consensus is shorter than the reference by about one insert &mdash; '
     'within the lesser of 60 bp or half an insert &mdash; and is at least '
     '{identity} identical to the bare backbone. The vector closed on itself '
     'and carries no insert at all.'),
    ('CHECK_MANUALLY', '#5b6bbf', 'consensus would not anchor',
     'A consensus was built but could not be anchored to both ends of the '
     'designed insert, and it is not bare backbone either: a rearrangement, a '
     'chimera, or reads that do not agree with one another. No automatic call '
     'is possible. Any verdict this table does not recognise lands here too, '
     'rather than being counted as a pass.'),
    ('LOW_READS', '#8d9db6', 'too few reads to call',
     'Fewer than {min_reads} reads assigned, but more than none. A consensus '
     'from that few nanopore reads is not trustworthy in either direction, so '
     'the well is left uncalled rather than called wrong.'),
    ('NO_READS', '#d9d9d9', 'nothing detectable in the pool',
     'Not one read in the pool was assigned to this reference. Either the '
     'plasmid was absent from the mix, or it is present and no read could be '
     'told apart from its pool-mates.'),
    ('NOT_PICKED', '#ffffff', 'no colony picked',
     'The planner recorded no colony for this well &mdash; for the epegRNA '
     'Golden Gate, typically a red colony, which is parental vector. Nothing '
     'was inoculated, so any reads showing under this reference came from its '
     'pool-mates, and such a well is never called a swap.'),
]
CMAP = {k: c for k, c, _, _ in STATUS}
SLABEL = {k: l for k, _, l, _ in STATUS}
SRULE = {k: r for k, _, _, r in STATUS}
PALETTE = [(k, c) for k, c, _, _ in STATUS]

# How sure the call is, independent of what the call says: the tick in the
# corner of a well, three dots down to one.  Read counts alone, except that a
# difference the artifact check could not settle drops a grade.
CONFIDENCE = [
    ('high', 'corroborated, deep enough to call',
     'At least {good_reads} reads, and no difference the artifact check left '
     'unsettled. Drawn as three dots.'),
    ('medium', 'callable, but thin',
     'Between {min_reads} and {good_reads} reads; or at least {good_reads} '
     'reads with one difference the artifact check could not settle. Drawn as '
     'two dots.'),
    ('low', 'below the calling floor, or unresolved',
     'Fewer than {min_reads} reads; or fewer than {good_reads} reads with a '
     'difference the artifact check could not settle. Drawn as one dot.'),
]
CLABEL = {k: l for k, l, _ in CONFIDENCE}
CRULE = {k: r for k, _, r in CONFIDENCE}

# How firmly a swapped well's new identity is established.  A swap is only
# ever called on an exact match, so this grades the evidence for that match,
# not how close it is: how deep the well is, and how far the runner-up sits.
HOLD_CONFIDENCE = [
    ('high', 'deep, and nothing else comes close',
     'At least {good_reads} reads, and the next-nearest member of the library '
     'is at least {margin} differences away, so only one design fits.'),
    ('medium', 'an exact match, on thinner evidence',
     'An exact match, but on between {min_reads} and {good_reads} reads, or '
     'with the runner-up closer than {margin} differences.'),
    ('low', 'an exact match, but barely read',
     'Fewer than {min_reads} reads. The match is exact, but there is too '
     'little depth behind it to rest a relabelling on.'),
]
HLABEL = {k: l for k, l, _ in HOLD_CONFIDENCE}
HRULE = {k: r for k, _, r in HOLD_CONFIDENCE}


def definitions(th: dict, anchor: int = 30, margin: int = 2) -> dict:
    '''
    definitions(): the status and confidence rules, filled from a run's thresholds

    A colour on a plate map is a claim about a plasmid.  These are the rules
    behind each colour, written with the run's own cut-offs in them, so a run
    that moves a threshold publishes what it actually used.

    Parameters:
    th (dict, required): the run's thresholds
    anchor (int, optional): backbone bases the insert is framed on (Default: 30)
    margin (int, optional): differences the runner-up must keep for a swap
        identification to count as unambiguous (Default: 2)

    Returns: {'status': [(key, colour, label, rule)],
              'confidence': [(grade, label, rule)],
              'hold': [(grade, label, rule)]}
    '''
    sub = {'min_reads': th.get('min_reads', 10), 'good_reads': th.get('good_reads', 100),
           'amb': f"{th.get('amb_frac', 0.3):.0%}",
           'identity': f"{th.get('backbone_identity', 0.99):.1%}",
           'indel': th.get('artifact_large_indel', 20), 'anchor': anchor, 'margin': margin}
    return {
        'status': [(k, c, lab, r.format(**sub)) for k, c, lab, r in STATUS],
        'confidence': [(g, lab, r.format(**sub)) for g, lab, r in CONFIDENCE],
        'hold': [(g, lab, r.format(**sub)) for g, lab, r in HOLD_CONFIDENCE],
    }


def definitions_html(th: dict, seen: set | None = None, anchor: int = 30) -> str:
    '''
    definitions_html(): the rules behind the colours, as a section for a page

    Every page that colours a well carries this, so the reader never has to
    take a colour on trust or go to the source to find out what it means.

    Parameters:
    th (dict, required): the run's thresholds
    seen (set, optional): statuses the page actually draws; None shows all
    anchor (int, optional): backbone bases the insert is framed on (Default: 30)

    Dependencies: definitions()
    '''
    d = definitions(th, anchor=anchor)
    rows = ''
    for key, colour, label, rule in d['status']:
        if seen is not None and key not in seen:
            continue
        edge = ';box-shadow:inset 0 0 0 1px #d6d1c9' if key == 'NOT_PICKED' else ''
        rows += (f'<tr><td class="defk"><i style="background:{colour}{edge}"></i>'
                 f'<code>{_html.escape(key)}</code><br>'
                 f'<span class="muted">{label}</span></td><td>{rule}</td></tr>')
    conf = ''.join(
        f'<tr><td class="defk"><span class="dots d-{g}"></span> <b>{g}</b><br>'
        f'<span class="muted">{lab}</span></td><td>{rule}</td></tr>'
        for g, lab, rule in d['confidence'])
    hold = ''.join(
        f'<tr><td class="defk"><span class="dots d-{g}"></span> <b>{g}</b><br>'
        f'<span class="muted">{lab}</span></td><td>{rule}</td></tr>'
        for g, lab, rule in d['hold'])
    return (
        '<h2>How to read a well</h2>'
        '<p>Every well carries two things: a <b>colour</b>, which is what the '
        'sequencing concluded, and a <b>tick</b> in the bottom-right corner, which '
        'is how much evidence stands behind that conclusion. They are independent '
        '&mdash; a well can be confidently wrong, or correct on thin evidence.</p>'
        '<details open><summary>What each colour means</summary>'
        f'<table class="defs"><tbody>{rows}</tbody></table></details>'
        '<details><summary>What the tick means &mdash; '
        '<span class="dots d-high"></span> three dots down to '
        '<span class="dots d-low"></span> one</summary>'
        '<p class="muted">Depth of reads, and whether the artifact check could '
        'settle every difference it found. This grades the evidence, never the '
        'outcome: the tick on a failed well says how sure the failure is.</p>'
        f'<table class="defs"><tbody>{conf}</tbody></table></details>'
        '<details><summary>What the tick on a swapped well means</summary>'
        '<p class="muted">A well that holds a different design carries a second '
        'grade, for the identification itself. A swap is only ever called on an '
        '<i>exact</i> match, so this is not how close the match is &mdash; it is '
        'how much depth sits behind it, and whether any other member of the '
        'library is close enough to be the same consensus.</p>'
        f'<table class="defs"><tbody>{hold}</tbody></table></details>')


def css_status() -> str:
    '''css_status(): the status palette as CSS rules, generated from STATUS'''
    out = []
    for key, colour, _, _ in STATUS:
        cls = _cls(key)
        dark = key in ('NO_READS', 'NOT_PICKED', 'LOW_READS')
        out.append(f'td.s-{cls}{{background:{colour}}}'
                   + ('' if dark else
                      f' td.s-{cls} .n,td.s-{cls} .c'
                      '{color:rgba(255,255,255,.9)}'))
    out.append('td.s-not_picked{box-shadow:inset 0 0 0 1px #d6d1c9}'
               'td.s-not_picked .n,td.s-not_picked .c{color:#b3ada3}')
    return '\n'.join(out)


def _cls(key: str) -> str:
    '''_cls(): a status key as a CSS class suffix'''
    return re.sub(r"[^a-z0-9]+", '_', key.lower()).strip('_')


def well_label(cfg: Config, design: str) -> str:
    '''
    well_label(): how a well is labelled on a plate map

    The number alone, as the planner writes it, except on a run holding more
    than one library: there the number alone collides, since each library
    numbers its designs from one, so the library's letter goes in front and the
    label reads the way the planner writes a mixed plate - n199, e384.

    Parameters:
    cfg (Config, required): run configuration
    design (str, required): design name, e.g. 'nMUZ380_199'
    '''
    number = design.split('_')[-1]
    return f'{design[0]}{number}' if len(cfg.libs) > 1 else number


def bucket(row: dict, cas: Cassette, empty: set) -> str:
    '''
    bucket(): collapse the detailed verdicts into the outcomes shown on a plate map

    Parameters:
    row (dict, required): one master row
    cas (Cassette, required): the element layout
    empty (set, required): (pool, design) pairs called empty backbone
    '''
    if row.get('picked') == 'no':
        return 'NOT_PICKED'
    v, jv = row['verdict'], row['junction_verdict']
    if v == 'FAIL_NO_READS':
        return 'NO_READS'
    if v == 'CHECK_MANUALLY':
        return 'EMPTY_BACKBONE' if (row['pool'], row['design']) in empty else 'CHECK_MANUALLY'
    if v == 'FAIL_WRONG_INSERT':
        # naming the design a well actually holds is a different finding from
        # "this is not what it should be", and sends the bench somewhere else
        return 'SWAPPED' if row.get('holds') else 'WRONG_INSERT'
    if v == 'FAIL_LOW_READS':
        return 'LOW_READS'
    if row.get('insert_match') == 'extra_5g':
        return "PASS(+5'G)"
    if jv in cas.element_verdicts:
        return 'EDIT_ERROR'
    if not v.startswith('PASS'):
        # a verdict no branch above claims is not a pass.  Falling through to
        # one would count a plasmid we do not have as one we do, which is the
        # one error this whole table exists to prevent.
        return 'CHECK_MANUALLY'
    if v != 'PASS':
        return 'PASS(flagged)'
    return 'PASS'


def confidence(row: dict, th: dict) -> str:
    '''
    confidence(): how sure the call is, independent of what the call says

    Parameters:
    row (dict, required): one master row
    th (dict, required): thresholds
    '''
    n = int(row.get('assigned') or 0)
    if n < th['min_reads']:
        return 'low'
    if row.get('artifact_call') == 'uncertain':
        return 'low' if n < th['good_reads'] else 'medium'
    if n < th['good_reads']:
        return 'medium'
    return 'high'


def plots(cfg: Config) -> None:
    '''
    plots(): plate map, by-pool and cassette figures, written as png + pdf + svg

    Parameters:
    cfg (Config, required): run configuration

    Dependencies: master(), empty_backbone(), bucket(), edms.gen.plot.save_fig()
    '''
    cas = cfg.cassette
    rows = _rows(cfg.out('_master.csv'))
    empty = {(r['group_name'], r['reference']) for r in _rows(cfg.out('_empty.csv'))
             if r['empty_backbone'] == 'yes'}
    for r in rows:
        r['bucket'] = bucket(r, cas, empty)

    # a sparse round would otherwise draw a plate as tall and wide as the wells
    # that happen to be in it, so prefer the plate's own shape
    rows_label = cfg.plate.get('rows') or ''.join(sorted({r['row'] for r in rows}))
    n_cols = int(cfg.plate.get('n_cols') or max(int(r['col']) for r in rows))
    plates = sorted({int(r['plate']) for r in rows})
    ncol = 2 if len(plates) > 1 else 1
    nrow = (len(plates) + ncol - 1) // ncol

    # Figure 1: one map per plate
    fig, axes = plt.subplots(nrow, ncol, figsize=(7.5 * ncol, 4.25 * nrow), squeeze=False)
    for ax in axes.flat:
        ax.set_visible(False)
    for k, plate in enumerate(plates):
        ax = axes[k // ncol][k % ncol]
        ax.set_visible(True)
        sub = {(r['row'], int(r['col'])): r for r in rows if int(r['plate']) == plate}
        pools = sorted({r['pool'] for r in rows if int(r['plate']) == plate}, key=cfg.pool_key)
        for (rw, c), r in sub.items():
            y = rows_label.index(rw)
            ax.add_patch(plt.Rectangle((c - 0.45, y - 0.45), .9, .9,
                                       facecolor=CMAP[r['bucket']],
                                       edgecolor='#bbb' if r['bucket'] == 'NOT_PICKED' else 'white',
                                       linewidth=1.2))
            if r['bucket'] != 'PASS':
                ax.text(c, y, well_label(cfg, r['design']), ha='center', va='center',
                        fontsize=5.5, weight='bold',
                        color='#999' if r['bucket'] == 'NOT_PICKED' else 'white')
        ax.set_xlim(.4, n_cols + .6)
        ax.set_ylim(len(rows_label) - .4, -.6)
        ax.set_xticks(range(1, n_cols + 1))
        ax.set_yticks(range(len(rows_label)))
        ax.set_yticklabels(list(rows_label))
        ax.set_title(f'Plate {plate}   ({pools[0]} … {pools[-1]})', fontsize=11, weight='bold')
        ax.set_aspect('equal')
        ax.tick_params(length=0)
        for s in ax.spines.values():
            s.set_visible(False)
    handles = [mpatches.Patch(facecolor=c, edgecolor='#bbb' if c == '#ffffff' else c,
                              label=f'{n}  ({sum(1 for r in rows if r["bucket"] == n)})')
               for n, c in PALETTE if any(r['bucket'] == n for r in rows)]
    fig.legend(handles=handles, loc='lower center', ncol=len(handles), frameon=False,
               fontsize=9, bbox_to_anchor=(.5, -.02))
    fig.suptitle(f'{cfg.name} — nanopore QC by well', fontsize=13, weight='bold')
    fig.tight_layout(rect=[0, .03, 1, .97])
    p.save_fig(file=cfg.out('_platemap.all'), fig=fig, dpi=200, transparent=False)
    plt.close(fig)

    # Figure 2: outcome by pool
    pools = sorted({r['pool'] for r in rows}, key=cfg.pool_key)
    names = [n for n, _ in PALETTE]
    counts = {n: [sum(1 for r in rows if r['pool'] == g and r['bucket'] == n) for g in pools]
              for n in names}
    per_pool = max(sum(counts[n][i] for n in names) for i in range(len(pools)))
    fig, ax = plt.subplots(figsize=(max(7, .44 * len(pools)), 4.5))
    bottom = [0] * len(pools)
    for n in names:
        if not any(counts[n]):
            continue
        ax.bar(pools, counts[n], bottom=bottom, color=CMAP[n], label=n, width=.78)
        bottom = [b + c for b, c in zip(bottom, counts[n])]
    ax.set_ylabel('plasmids')
    ax.set_ylim(0, per_pool + .5)
    ax.set_title('Outcome by pool (one plate row per pool)', fontsize=12, weight='bold')
    ax.legend(ncol=4, fontsize=8, frameon=False)
    plt.setp(ax.get_xticklabels(), rotation=90, fontsize=8)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    p.save_fig(file=cfg.out('_by_pool.all'), fig=fig, dpi=200, transparent=False)
    plt.close(fig)

    # Figure 3: where the errors fall in the cassette
    scored = [r for r in rows if r['junction_status'] == 'scored' and r.get('picked') != 'no']
    fig, ax = plt.subplots(figsize=(max(5, 2.5 * len(cas.elements)), 4.2))
    labels, clean, dirty = [], [], []
    for e in cas.elements:
        vals = [int(r[f'{e.name}_errors']) for r in scored if r.get(f'{e.name}_errors', '') != '']
        labels.append(e.label)
        clean.append(sum(1 for v in vals if v == 0))
        dirty.append(sum(1 for v in vals if v > 0))
    ax.bar(labels, clean, color='#2b7a4b', label='exact match', width=.6)
    ax.bar(labels, dirty, bottom=clean, color='#e2571e', label='differs', width=.6)
    for i, (c, d) in enumerate(zip(clean, dirty)):
        ax.text(i, c + d + 3, f'{d}', ha='center', fontsize=10, weight='bold', color='#e2571e')
    ax.set_ylabel(f'plasmids (n={len(scored)} scored)')
    ax.set_title('Which part of the cassette carries the error', fontsize=12, weight='bold')
    ax.legend(frameon=False, fontsize=9)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    p.save_fig(file=cfg.out('_cassette.all'), fig=fig, dpi=200, transparent=False)
    plt.close(fig)


# Report
CSS = '''
*{box-sizing:border-box}
body{font:15px/1.65 -apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;margin:0;
 padding:38px 44px 80px;color:#1b1b1b;background:#fbfaf8;max-width:1260px}
h1{font-size:27px;margin:0 0 4px}
h2{font-size:20px;margin:44px 0 10px;border-bottom:2px solid #e6e2db;padding-bottom:6px}
h3{font-size:15px;margin:22px 0 8px;color:#333}
.sub{color:#666;margin:0 0 24px}
.cards{display:flex;gap:13px;flex-wrap:wrap;margin:18px 0}
.card{background:#fff;border:1px solid #e6e2db;border-radius:8px;padding:13px 17px;min-width:132px}
.card .v{font-size:25px;font-weight:650;line-height:1.1}
.card .k{font-size:12px;color:#666;margin-top:3px}
table{border-collapse:collapse;font-size:13px;background:#fff}
th,td{border:1px solid #e6e2db;padding:5px 9px;text-align:left;vertical-align:top}
th{background:#f3f0ec;font-weight:600}
tr.weak td{background:#fdf0ee;font-weight:600}
table.plate{margin:6px 0 18px;font-size:11px}
table.plate th{background:#f3f0ec;text-align:center;min-width:17px;padding:3px}
table.plate td{width:46px;height:30px;text-align:center;padding:0;cursor:pointer;
 position:relative}
table.plate td:hover,table.plate td:focus{outline:3px solid #111;outline-offset:-3px}
table.plate td.sel{outline:3px solid #111;outline-offset:-3px}
table.plate td .n{font-size:10px;color:rgba(0,0,0,.6);font-weight:600;pointer-events:none}
/*STATUS*/
td.empty{background:#f7f5f2;cursor:default}
/* how sure the call is, read as a tick in the corner: three dots is
   corroborated and deep, one dot is below the calling floor. */
table.plate td .c{position:absolute;right:2px;bottom:0;line-height:1;font-size:9px;
 letter-spacing:-1.5px;font-weight:700;opacity:.75;pointer-events:none;color:rgba(0,0,0,.55)}
.legend i.c1,.legend i.c2,.legend i.c3{background:none;width:auto;height:auto;
 font-weight:700;letter-spacing:-1.5px;color:#555;margin-right:6px}
.legend i.c3::before{content:'•••'}
.legend i.c2::before{content:'••'}
.legend i.c1::before{content:'•'}
.dots{font-weight:700;letter-spacing:-1.5px;color:#555}
table.defs{width:100%;margin:8px 0 4px;font-size:12.5px}
table.defs td{vertical-align:top;padding:7px 10px}
table.defs td.defk{width:210px;white-space:nowrap}
table.defs td.defk i{display:inline-block;width:13px;height:13px;border-radius:3px;
 margin-right:7px;vertical-align:-2px}
table.defs code{font-size:12px}
details{margin:10px 0}
summary{cursor:pointer;font-weight:600;font-size:13.5px;padding:3px 0}
.dots.d-high::before{content:'•••'}
.dots.d-medium::before{content:'••'}
.dots.d-low::before{content:'•'}
.legend{display:flex;gap:15px;flex-wrap:wrap;margin:10px 0 18px;font-size:12.5px;align-items:center}
.legend i{display:inline-block;width:14px;height:14px;border-radius:3px;margin-right:6px;vertical-align:-2px}
.wrap{display:flex;gap:28px;align-items:flex-start;flex-wrap:wrap}
.plates{display:flex;flex-wrap:wrap;gap:30px;flex:1 1 600px}
.panel{flex:0 0 380px;position:sticky;top:18px;background:#fff;border:1px solid #e6e2db;
 border-radius:9px;padding:17px 19px;font-size:13px;min-height:220px}
.panel h4{margin:0 0 3px;font-size:16px}
.panel .well{color:#666;font-size:12.5px;margin-bottom:11px}
.panel dl{display:grid;grid-template-columns:auto 1fr;gap:3px 11px;margin:0 0 11px}
.panel dt{color:#777;font-size:12px} .panel dd{margin:0;font-size:12.5px}
.seq{font:12px/1.5 ui-monospace,SFMono-Regular,Menlo,monospace;word-break:break-all;
 background:#f7f5f2;padding:5px 7px;border-radius:4px;margin:2px 0 8px}
.seq b{color:#c1403d;background:#fde8e6;font-weight:700}
.badseq{color:#c1403d}
.muted{color:#999}
.tiers{width:100%;font-size:12px;margin:4px 0 10px}
.tiers td,.tiers th{padding:3px 6px}
.hot{background:#fde8e6;color:#c1403d;font-weight:700}
.jv-crit{color:#c1403d;font-weight:650}
.jv-other{color:#b5651d;font-weight:650}
.note{background:#fff;border-left:4px solid #7b2d8e;padding:12px 18px;margin:16px 0;border-radius:0 6px 6px 0}
.note.good{border-left-color:#2a7f62} .note.warn{border-left-color:#c1403d}
code{background:#f0ece6;padding:1px 5px;border-radius:3px;font-size:12.5px}
ol.proto{padding-left:22px} ol.proto>li{margin:9px 0}
.proto .sub2{color:#666;font-size:13px}
a{color:#2a5db0}
figure{margin:18px 0}
figure img{max-width:100%;border:1px solid #e6e2db;border-radius:6px;background:#fff}
footer{margin-top:46px;color:#888;font-size:12px;border-top:1px solid #e6e2db;padding-top:14px}
/* the read evidence behind a call: SAVEMONEY draws one alignment map per
   reference per pool, every position coloured match / mismatch / indel /
   not covered.  The panel shows it scaled to fit, which is enough to see
   coverage gaps; clicking opens it at full size, where bases are legible. */
.maps{margin-top:11px;border-top:1px solid #efebe5;padding-top:10px}
.maps>b{font-size:12px;color:#777;font-weight:600}
a.map{display:block;margin-top:7px;border:1px solid #e6e2db;border-radius:6px;
 overflow:hidden;background:#fff;text-decoration:none;color:inherit;cursor:zoom-in}
a.map:hover{border-color:#2a5db0}
a.map img{display:block;width:100%;max-height:250px;object-fit:contain;
 object-position:center top;background:#fff}
a.map span{display:block;padding:4px 8px;font-size:11px;color:#666;
 border-top:1px solid #f0ece6;background:#fcfbf9}
.maps .none{font-size:12px;color:#999;margin-top:5px}
#lb{position:fixed;inset:0;background:rgba(22,20,18,.94);z-index:99;display:none;
 overflow:auto;padding:46px 12px 24px}
#lb.on{display:block}
#lb img{display:block;margin:0 auto;background:#fff;max-width:none;border-radius:3px}
#lb .bar{position:fixed;top:0;left:0;right:0;height:38px;background:#16140f;
 color:#f2efe9;display:flex;align-items:center;gap:15px;padding:0 15px;font-size:13px}
#lb .bar a{color:#9ec1ff}
#lb .bar .sp{flex:1}
#lb .bar button{font:inherit;font-size:12px;background:#35312b;color:#f2efe9;border:0;
 border-radius:5px;padding:4px 11px;cursor:pointer}
@media print{.panel{position:static}#lb{display:none!important}}
'''

# the alignment-map viewer, shared by the per-run report and the combined
# pages so a map opens the same way wherever it is clicked.  Declared with
# `function` so both panels can call it whatever order the parts land in.
MAPJS = '''
function mapsHtml(d){
  const ms = d.maps || [];
  if(!ms.length) return '<div class="maps"><b>alignment map</b>'+
    '<div class="none">no map found on disk for this well</div></div>';
  return '<div class="maps"><b>alignment map'+(ms.length>1?'s':'')+'</b>' + ms.map(m =>
    '<a class="map" href="'+m.src+'" data-lab="'+esc(m.lab)+'" data-name="'+esc(d.design)+'">'+
    '<img loading="lazy" src="'+m.src+'" alt="alignment map for '+esc(d.design)+'">'+
    '<span>'+esc(m.lab)+'</span></a>').join('') + '</div>';
}
(function(){
  const lb = document.createElement('div');
  lb.id = 'lb';
  lb.innerHTML = '<div class="bar"><b id="lb-t"></b><span id="lb-s"></span>'+
    '<span class="sp"></span><a id="lb-a" href="#" target="_blank">open the file &rarr;</a>'+
    '<button type="button" id="lb-x">close (Esc)</button></div><img id="lb-i" alt="">';
  document.body.appendChild(lb);
  const img = lb.querySelector('#lb-i');
  function close(){ lb.classList.remove('on'); img.removeAttribute('src'); }
  lb.querySelector('#lb-x').addEventListener('click', close);
  lb.addEventListener('click', e => { if(e.target === lb || e.target === img) close(); });
  document.addEventListener('keydown', e => { if(e.key === 'Escape') close(); });
  document.addEventListener('click', e => {
    const a = e.target.closest('a.map');
    if(!a) return;
    e.preventDefault();
    lb.querySelector('#lb-t').textContent = a.dataset.name || '';
    lb.querySelector('#lb-s').textContent = a.dataset.lab || '';
    lb.querySelector('#lb-a').href = a.getAttribute('href');
    img.src = a.getAttribute('href');
    lb.classList.add('on');
    lb.scrollTop = 0;
  });
})();
'''

JS = '''
const D = DATA;
const EL = document.getElementById('panel');
function esc(s){return (s||'').replace(/[&<>]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;'}[c]));}
function show(k){
  const d = D[k]; if(!d) return;
  document.querySelectorAll('td.sel').forEach(t=>t.classList.remove('sel'));
  document.querySelectorAll('td[data-k="'+k+'"]').forEach(t=>t.classList.add('sel'));
  let t = '';
  if(d.elems.length){
    t = '<table class="tiers"><tr><th>element</th><th>bp</th><th>errors</th><th>expected</th></tr>' +
      d.elems.map(x=>'<tr class="'+(x.hot==='yes'?'hot':'')+'"><td>'+x.lab+'</td><td>'+x.len+
      '</td><td>'+x.err+'</td><td>'+x.exp+'</td></tr>').join('') + '</table>';
  }
  let extra = '';
  if(d.artifact) extra += '<dt>is it real?</dt><dd>'+esc(d.artifact)+
     (d.minq?' (min Q'+esc(d.minq)+')':'')+'</dd>';
  if(d.picked==='no') extra += '<dt>well</dt><dd><b>never inoculated</b> &mdash; no colony was '+
    'picked, so any reads under this reference came from elsewhere in the pool.</dd>';
  if(d.empty==='yes') extra += '<dt>backbone</dt><dd><b>self-ligated, no insert</b></dd>';
  if(d.holds) extra += '<dt>actually holds</dt><dd><b>'+esc(d.holds)+'</b>'+
    (d.holds_offset?' ('+esc(d.holds_offset)+' from this design)':'')+
    ' &mdash; an exact match to another member of the library, so the plasmid is '+
    'good, only mislabelled.'+
    (d.hconf?'<br><span class="dots d-'+esc(d.hconf)+'"></span> <b>'+esc(d.hconf)+
      '</b> confidence in that identification &mdash; '+esc(d.hlabel):'')+'</dd>';
  else if(d.nearest_design) extra += '<dt>nearest member</dt><dd>'+esc(d.nearest_design)+
    ' at '+esc(d.nearest_dist)+' differences &mdash; too far to call it that design.</dd>';
  if(d.insert_match==='extra_5g') extra += "<dt>spacer</dt><dd>carries one extra 5' G, "+
    'which is accepted here: U6 and 7SK both prefer a G there and the extra base sits '+
    'outside the protospacer match.</dd>';
  if(d.note) extra += '<dt>pool note</dt><dd>'+esc(d.note)+'</dd>';
  EL.innerHTML =
    '<h4>'+esc(d.design)+'</h4>'+
    '<div class="well">plate '+d.plate+' well <b>'+d.well+'</b> &middot; pool '+esc(d.pool)+'</div>'+
    '<dl>'+
      '<dt>oligo</dt><dd>'+esc(d.oligo)+'</dd>'+
      '<dt>edit</dt><dd>'+esc(d.edit)+'</dd>'+
      '<dt>status</dt><dd><b>'+esc(d.status)+'</b> &mdash; '+esc(d.slabel)+'</dd>'+
      '<dt>confidence</dt><dd><span class="dots d-'+esc(d.conf)+'"></span> '+
        esc(d.conf)+' &mdash; '+esc(d.clabel)+'</dd>'+
      '<dt>verdict</dt><dd>'+esc(d.verdict)+'</dd>'+
      '<dt>cassette</dt><dd>'+esc(d.jverdict||'not scored')+'</dd>'+
      '<dt>action</dt><dd><b>'+esc(d.action)+'</b>'+(d.issue?' &mdash; '+esc(d.issue):'')+'</dd>'+
      '<dt>reads</dt><dd>'+esc(d.assigned)+' assigned of '+esc(d.classified)+' classified</dd>'+
      '<dt>in raw reads</dt><dd>'+(d.probe==='yes'?'found':'<span class="badseq">not found</span>')+'</dd>'+
      '<dt>background</dt><dd>'+(d.bg!==''?esc(d.bg)+' errors/kb':'&mdash;')+'</dd>'+
      extra +
    '</dl>'+
    t +
    (d.exp_insert?'<div><b>designed insert</b><div class="seq">'+esc(d.exp_insert)+'</div></div>':'')+
    (d.obs_html?'<div><b>observed insert</b><div class="seq">'+d.obs_html+'</div></div>':'')+
    mapsHtml(d);
}
document.addEventListener('click',e=>{const td=e.target.closest('td[data-k]'); if(td) show(td.dataset.k);});
document.addEventListener('keydown',e=>{
  if(e.key!=='Enter'&&e.key!==' ')return;
  const td=document.activeElement.closest?document.activeElement.closest('td[data-k]'):null;
  if(td){e.preventDefault();show(td.dataset.k);}
});
show(Object.keys(D)[0]);
'''

def _diffmark(exp: str, obs: str) -> str:
    '''
    _diffmark(): the observed insert with every difference from the design in bold

    Parameters:
    exp (str, required): designed insert
    obs (str, required): observed insert
    '''
    if not obs:
        return '<span class="muted">no consensus</span>'
    if len(exp) != len(obs):
        return f'<span class="badseq">{_html.escape(obs)}</span>'
    return ''.join(f'<b>{c}</b>' if c != e else c for c, e in zip(obs, exp))


def _fill(text: str, stats: dict, used: set | None = None) -> str:
    '''
    _fill(): substitute {name} tokens in a narrative block, leaving CSS braces alone

    Parameters:
    text (str, required): the block's html
    stats (dict, required): the numbers and generated tables a block may quote
    used (set, optional): collects the tokens this block consumed, so the page
                          does not also emit a table the narrative already placed
    '''
    def sub(m):
        key = m.group(1)
        if key not in stats:
            return m.group(0)
        if used is not None:
            used.add(key)
        return str(stats[key])
    return re.sub(r'\{(\w+)\}', sub, text)


def report(cfg: Config) -> str:
    '''
    report(): one self-contained HTML page - clickable plate maps, a detail
    panel per well, the generated tables and the bench lists

    The page skeleton, the plate maps, the per-well data and every table are
    generated from the run.  Whatever narrative the library needs comes from
    the configuration's report.blocks, each placed at a named slot, so the page
    can carry this run's story without the story being written into the code.

    Parameters:
    cfg (Config, required): run configuration

    Dependencies: master(), worklist(), plots(), cassette_qc(), empty_backbone(), rescue()
    '''
    cas, rep, th = cfg.cassette, cfg.report, cfg.thresholds
    rows_label = cfg.plate.get('rows', 'ABCDEFGH')
    master_rows = _rows(cfg.out('_master.csv'))
    work = {(r['plate'], r['well']): r for r in _rows(cfg.out('_worklist.csv'))}
    bygrp = {r['group_name']: r for r in _rows(cfg.out('_qc_by_group.csv'))}
    junc = {(r['group_name'], r['reference']): r for r in _rows(cfg.out('_cassette_qc.csv'))}
    empty = {(r['group_name'], r['reference']): r for r in _rows(cfg.out('_empty.csv'))}
    rescue_csv = cfg.out('_rescue.csv')
    rescue_rows = _rows(rescue_csv) if os.path.exists(rescue_csv) else []

    pools = sorted(bygrp, key=cfg.pool_key)
    foreign = [r for r in rescue_rows if r['expected_here'] == 'False'
               and int(r['reads_with_probe']) >= th['foreign_min_reads']]
    probe_found = defaultdict(set)
    for r in rescue_rows:
        probe_found[r['group_name']].add(r['design'])
    target = cas.by_name(rep.get('artifact_element') or cas.critical[-1].name)

    # alignment maps are linked where the run left them rather than copied, so
    # the page stays one file and shows the map the run actually produced
    here = os.path.dirname(os.path.abspath(cfg.out('_report.html')))

    # one entry per well for the detail panel
    detail, status, conf, grid = {}, {}, {}, defaultdict(dict)
    empty_keys = {k for k, v in empty.items() if v.get('empty_backbone') == 'yes'}
    for r in master_rows:
        plate, well, design, pool = r['plate'], r['well'], r['design'], r['pool']
        key = f'{plate}:{well}'
        w = work[(plate, well)]
        act = w['action']
        status[key] = bucket(r, cas, empty_keys)
        conf[key] = confidence(r, th)
        grid[int(plate)][(r['row'], int(r['col']))] = key

        j = junc.get((pool, design), {})
        amap = gif_path(cfg, pool, design)
        elems = []
        if j.get('status') == 'scored':
            for region in cas.regions:
                elems.append({'lab': region.label, 'len': j[f'{region.name}_len'],
                              'err': j[f'{region.name}_errors'],
                              'exp': j[f'{region.name}_expected'],
                              'hot': j[f'{region.name}_above_background']})
        detail[key] = {
            'design': design, 'pool': pool, 'plate': plate, 'well': well,
            'oligo': r['oligo_id'], 'edit': r['edit'],
            'verdict': r['verdict'], 'jverdict': r['junction_verdict'],
            'status': status[key], 'slabel': SLABEL[status[key]],
            'conf': conf[key], 'clabel': CLABEL[conf[key]],
            'holds': r.get('holds', ''), 'holds_offset': r.get('holds_offset', ''),
            'hconf': r.get('holds_confidence', ''),
            'hlabel': HLABEL.get(r.get('holds_confidence', ''), ''),
            'nearest_design': r.get('nearest_design', ''),
            'nearest_dist': r.get('nearest_dist', ''),
            'insert_match': r.get('insert_match', ''),
            'action': act, 'issue': w['issue'], 'note': w['note'],
            'classified': r['classified'], 'assigned': r['assigned'],
            'amb': r['ambiguous_frac'], 'bg': r['background_per_kb'],
            'artifact': r['artifact_call'], 'minq': r.get(f'{target.name}_min_phred', ''),
            'noprior': r['no_prior_agrees'],
            'probe': 'yes' if design in probe_found.get(pool, set()) else 'no',
            'picked': r['picked'],
            'empty': empty.get((pool, design), {}).get('empty_backbone', ''),
            'exp_insert': r['expected_insert'],
            'obs_html': _diffmark(r['expected_insert'], r['observed_insert']),
            'elems': elems,
            'maps': _maps_for([{'path': amap, 'run': cfg.name, 'pool': pool,
                                'reads': r['assigned'], 'status': status[key]}]
                              if amap else [], here),
        }

    n_cols = max(int(r['col']) for r in master_rows)
    plates = sorted({int(r['plate']) for r in master_rows})

    def plate_html(plate):
        out = ['<table class="plate"><tr><th></th>' +
               ''.join(f'<th>{c}</th>' for c in range(1, n_cols + 1)) + '</tr>']
        for row in rows_label:
            tds = [f'<th>{row}</th>']
            for c in range(1, n_cols + 1):
                key = grid[plate].get((row, c))
                if not key:
                    tds.append('<td class="empty"></td>')
                    continue
                dots = {'high': '&bull;&bull;&bull;', 'medium': '&bull;&bull;',
                        'low': '&bull;'}[conf[key]]
                tds.append(f'<td class="s-{_cls(status[key])}" data-k="{key}" '
                           f'tabindex="0" title="{status[key]} / {conf[key]} confidence">'
                           f'<span class="n">{well_label(cfg, detail[key]["design"])}</span>'
                           f'<span class="c">{dots}</span></td>')
            out.append('<tr>' + ''.join(tds) + '</tr>')
        return '\n'.join(out) + '</table>'

    # summary numbers
    acts = Counter(r['action'] for r in work.values())
    nopick_ref = {(r['pool'], r['design']) for r in master_rows if r['picked'] == 'no'}
    NP = sum(1 for r in work.values() if r['action'] == 'pick-again')
    TOTAL = len(master_rows)
    PK = TOTAL - NP
    scored = [r for k, r in junc.items() if r['status'] == 'scored' and k not in nopick_ref]
    exact = {e.name: sum(1 for r in scored if r[f'{e.name}_exact'] == 'yes') for e in cas.critical}
    flank = cas.windows[-1]
    flank_ok = sum(1 for r in scored if r[f'{flank.name}_errors'] == '0')
    bgv = sorted(float(r['background_per_kb']) for r in scored if r['background_per_kb'] != '')

    stats = {'name': cfg.name, 'total': TOTAL, 'picked': PK, 'notpicked': NP,
             'confirmed': acts['confirmed'], 'sanger': acts['sanger'],
             'repick': acts['re-pick'], 'scored': len(scored), 'plates': len(plates),
             'pools': len(pools), 'designs': len({r['design'] for r in master_rows}),
             'flank_exact': flank_ok,
             'confirmed_pct': f'{100 * acts["confirmed"] / PK:.0f}' if PK else '0',
             'background_median': f'{statistics.median(bgv):.2f}' if bgv else '',
             'background_max': f'{max(bgv):.2f}' if bgv else '',
             'empty': sum(1 for r in empty.values() if r['empty_backbone'] == 'yes'),
             'foreign': len(foreign), 'vector': ', '.join(cfg.vector), 'prefix': cfg.prefix}
    for name, n in exact.items():
        stats[f'{name}_exact'] = n

    # generated tables
    def crit_cols():
        return ''.join(f'<th>{_html.escape(e.label)}</th>' for e in cas.elements)

    t_cassette = ('<table><tr><th>pool</th><th>design</th>' + crit_cols() +
                  f'<th>{_html.escape(flank.label)}</th><th>background /kb</th>'
                  '<th>verdict</th></tr>' +
                  ''.join('<tr><td>{}</td><td>{}</td>{}<td>{}</td><td>{}</td>'
                          '<td class="{}">{}</td></tr>'.format(
                              r['group_name'], r['reference'],
                              ''.join(f'<td>{r[f"{e.name}_errors"]}</td>' for e in cas.elements),
                              r[f'{flank.name}_errors'], r['background_per_kb'],
                              'jv-crit' if any(e.name in r['junction_verdict']
                                               for e in cas.critical) else 'jv-other',
                              r['junction_verdict'])
                          for r in sorted(scored, key=lambda r: (r['junction_verdict'] == 'clean',
                                                                 cfg.pool_key(r['group_name'])))
                          if r['junction_verdict'] != 'clean') + '</table>')

    weak = set(rep.get('weak_pools', []))
    prows = ''
    for g in pools:
        b = bygrp[g]
        cells = [k for k in detail if detail[k]['pool'] == g]
        good = sum(1 for k in cells if status[k].startswith('PASS'))
        held = sum(1 for k in cells if status[k] != 'NOT_PICKED')
        wk = ' class="weak"' if g in weak else ''
        prows += (f'<tr{wk}><td>{g}</td>'
                  f'<td>{b["total_reads"]}</td><td>{b["classified"]}</td>'
                  f'<td>{b["assigned"]}</td>'
                  f'<td>{float(b["garbage_frac"]) * 100:.1f}%</td><td>{good}/{held}</td></tr>')
    t_pools = ('<table><tr><th>pool</th><th>reads</th><th>classified</th><th>assigned</th>'
               f'<th>garbage</th><th>confirmed</th></tr>{prows}</table>')

    t_foreign = ('<table><tr><th>pool</th><th>design found</th><th>reads</th>'
                 '<th>home pool</th></tr>' +
                 ''.join(f'<tr><td>{r["group_name"]}</td><td>{r["design"]}</td>'
                         f'<td>{r["reads_with_probe"]}</td><td>{r["home_pool"]}</td></tr>'
                         for r in sorted(foreign, key=lambda r: -int(r['reads_with_probe']))) +
                 '</table>') if foreign else ''

    t_empty = ('<table><tr><th>pool</th><th>labelled as</th><th>consensus bp</th>'
               '<th>vs reference</th><th>identity to backbone</th></tr>' +
               ''.join(f'<tr><td>{r["group_name"]}</td><td>{r["reference"]}</td>'
                       f'<td>{r["consensus_len"]}</td><td>{r["len_delta"]}</td>'
                       f'<td>{float(r["backbone_identity"]) * 100:.2f}%</td></tr>'
                       for r in empty.values() if r['empty_backbone'] == 'yes') +
               '</table>') if stats['empty'] else ''

    def bench_table(action):
        body = ''.join(f'<tr><td>{r["plate"]}</td><td><b>{r["well"]}</b></td>'
                       f'<td>{r["design"]}</td><td>{_html.escape(r["edit"])}</td>'
                       f'<td>{_html.escape(r["issue"])}</td></tr>'
                       for r in sorted(work.values(), key=lambda r: (int(r['plate']), r['well']))
                       if r['action'] == action)
        return ('<table><tr><th>plate</th><th>well</th><th>design</th><th>edit</th>'
                f'<th>why</th></tr>{body}</table>') if body else ''

    t_sanger, t_repick = bench_table('sanger'), bench_table('re-pick')

    np_rows = sorted((work[(r['plate'], r['well'])] for r in master_rows if r['picked'] == 'no'),
                     key=lambda r: (int(r['plate']), int(r['well'][1:]), r['well'][0]))
    t_notpicked = ('<table><tr><th>plate</th><th>well</th><th>design</th><th>pool</th>'
                   '<th>reads drawn</th><th>verdict</th></tr>' +
                   ''.join(f'<tr><td>{r["plate"]}</td><td><b>{r["well"]}</b></td>'
                           f'<td>{r["design"]}</td><td>{r["pool"]}</td>'
                           f'<td>{r["assigned"] or 0}</td><td>{r["verdict"]}</td></tr>'
                           for r in np_rows) + '</table>') if np_rows else ''

    # pass rate by plate half, which is where a positional problem shows up
    half, mid = {}, (n_cols + 1) // 2
    for plate in plates:
        for lo, hi in ((1, mid), (mid + 1, n_cols)):
            cells = [k for k in detail if int(detail[k]['plate']) == plate
                     and lo <= int(detail[k]['well'][1:]) <= hi]
            held = [k for k in cells if status[k] != 'NOT_PICKED']
            half[(plate, lo)] = (sum(1 for k in held if status[k].startswith('PASS')),
                                 len(held),
                                 len(cells) - len(held))

    def hcell(plate, lo):
        ok, n, up = half[(plate, lo)]
        if not n:
            return '<td class="muted">none picked</td>'
        extra = f' <span class="muted">+{up} never picked</span>' if up else ''
        return f'<td>{ok}/{n} ({100 * ok / n:.0f}%){extra}</td>'

    t_halves = ('<table><tr><th></th>'
                f'<th>columns 1&ndash;{mid}</th><th>columns {mid + 1}&ndash;{n_cols}</th></tr>' +
                ''.join(f'<tr><td>plate {plate}</td>{hcell(plate, 1)}{hcell(plate, mid + 1)}</tr>'
                        for plate in plates) + '</table>')

    tables = {'table_cassette': t_cassette, 'table_pools': t_pools, 'table_foreign': t_foreign,
              'table_empty': t_empty, 'table_sanger': t_sanger, 'table_repick': t_repick,
              'table_notpicked': t_notpicked, 'table_halves': t_halves}
    stats.update(tables)

    blocks, used = defaultdict(list), set()
    for b in rep.get('blocks', []):
        html_ = _fill(b.get('html', ''), stats, used)
        title = b.get('title', '')
        if b.get('note'):
            cls = f' {b["note"]}' if b['note'] is not True and b['note'] != '' else ''
            piece = f'<div class="note{cls}">{html_}</div>'
        else:
            tag = b.get('tag', 'h3')
            piece = (f'<{tag}>{title}</{tag}>' if title else '') + html_
        blocks[b.get('slot', 'end')].append(piece)

    def slot(name):
        return '\n'.join(blocks.get(name, []))

    cards = [(acts['confirmed'], 'confirmed', '#2a7f62'), (acts['sanger'], 'need Sanger', '#e3b23c'),
             (acts['re-pick'], 're-pick', '#c1403d'), (NP, 'never picked', '#8a8378')]
    cards += [(f'{n}/{len(scored)}', f'{cas.by_name(k).label} exact', '')
              for k, n in exact.items()]
    if bgv:
        cards.append((f'{statistics.median(bgv):.2f}', 'median background err/kb', ''))
    cards_html = '<div class="cards">' + ''.join(
        f'<div class="card"><div class="v"{f" style=color:{c}" if c else ""}>{v}</div>'
        f'<div class="k">{_html.escape(str(k))}</div></div>' for v, k, c in cards) + '</div>'

    # only the statuses this run actually produced, so the key stays short
    seen = set(status.values())
    edge = ';box-shadow:inset 0 0 0 1px #d6d1c9'
    legend = ('<div class="legend">' + ''.join(
        f'<span><i style="background:{c}'
        f'{edge if k == "NOT_PICKED" else ""}"></i>{lab}</span>'
        for k, c, lab, _ in STATUS if k in seen) +
        '<span class="muted">click any well for its detail</span></div>'
        '<div class="legend"><span class="muted">confidence:</span>' + ''.join(
        f'<span><i class="c{3 - i}"></i>{c} &mdash; {lab}</span>'
        for i, (c, lab, _) in enumerate(CONFIDENCE)) + '</div>')

    plates_html = ''.join(
        f'<div><h3>Plate {plate} &nbsp;<span class="muted">'
        f'{sorted({r["pool"] for r in master_rows if int(r["plate"]) == plate}, key=cfg.pool_key)[0]}'
        ' &hellip; '
        f'{sorted({r["pool"] for r in master_rows if int(r["plate"]) == plate}, key=cfg.pool_key)[-1]}'
        f'</span></h3>{plate_html(plate)}</div>' for plate in plates)

    proto = rep.get('protocol', [])
    proto_html = ('<h2>What to do at the bench</h2><ol class="proto">' +
                  ''.join(f'<li>{_fill(step, stats, used)}</li>' for step in proto) +
                  '</ol>') if proto else ''

    files = [(f'{cfg.prefix}_master.csv', 'one row per well, every analysis joined'),
             (f'{cfg.prefix}_worklist.csv', 'one disposition per well'),
             (f'{cfg.prefix}_qc.csv', 'per-plasmid read counts, insert comparison, verdict'),
             (f'{cfg.prefix}_cassette_qc.csv', 'the cassette scored element by element'),
             (f'{cfg.prefix}_artifact.csv', 'is each flagged difference real or consensus noise'),
             (f'{cfg.prefix}_empty.csv', 'consensuses matched against the bare backbone'),
             (f'{cfg.prefix}_rescue.csv', "every design found in every pool's raw reads"),
             (f'{cfg.prefix}_qc_by_group.csv', 'per-pool read totals')]
    files_html = ('<h2>Files</h2><table><tr><th>file</th><th>what it holds</th></tr>' +
                  ''.join(f'<tr><td><code>{f}</code></td><td>{d}</td></tr>' for f, d in files) +
                  '</table>')

    title = _fill(rep.get('title', f'{cfg.name} plasmid QC'), stats, used)
    subtitle = _fill(rep.get('subtitle', ''), stats, used)
    footer = _fill(rep.get('footer', ''), stats, used)

    page = (
        '<!DOCTYPE html>\n<meta charset="utf-8">\n'
        f'<title>{_html.escape(title)}</title>\n'
        f'<style>{CSS.replace("/*STATUS*/", css_status())}</style>\n'
        f'<h1>{title}</h1>\n'
        + (f'<p class="sub">{subtitle}</p>\n' if subtitle else '')
        + cards_html + slot('summary')
        + '<h2>What the plates look like</h2>' + legend
        + f'<div class="wrap"><div class="plates">{plates_html}</div>'
        + '<div class="panel" id="panel"></div></div>'
        + definitions_html(th, seen, cas.anchor)
        + '<h2>Reading the cassette element by element</h2>' + slot('cassette')
        + f'<figure><img src="{cfg.prefix}_cassette.png" alt="errors by cassette element"></figure>'
        + ('<h3>Every clone whose cassette is not clean</h3>' + t_cassette
           if 'table_cassette' not in used else '')
        + '<h2>Where the losses are</h2>'
        + f'<figure><img src="{cfg.prefix}_platemap.png" alt="plate maps"></figure>'
        + f'<figure><img src="{cfg.prefix}_by_pool.png" alt="outcome by pool"></figure>'
        + ('<h3>Pass rate by plate half</h3>' + t_halves if 'table_halves' not in used else '')
        + slot('losses')
        + ('<h3>Pools</h3>' + t_pools if 'table_pools' not in used else '')
        + slot('findings')
        # a table the narrative already placed is not emitted twice
        + (f'<h3>Self-ligated vector &mdash; {stats["empty"]} wells</h3>{t_empty}'
           if t_empty and 'table_empty' not in used else '')
        + (f'<h3>Designs found outside their own pool</h3>{t_foreign}'
           if t_foreign and 'table_foreign' not in used else '')
        + proto_html
        + (f'<h3>Sanger queue &mdash; {acts["sanger"]} reactions</h3>{t_sanger}'
           if t_sanger and 'table_sanger' not in used else '')
        + (f'<h3>Re-pick list &mdash; {acts["re-pick"]} wells</h3>{t_repick}'
           if t_repick and 'table_repick' not in used else '')
        + (f'<h3>Never picked &mdash; {NP} wells</h3>{t_notpicked}'
           if t_notpicked and 'table_notpicked' not in used else '')
        + slot('end') + files_html
        + (f'<footer>{footer}</footer>' if footer else '')
        + f'\n<script>const DATA = {json.dumps(detail)};{MAPJS}{JS}</script>\n'
    )

    out = cfg.out('_report.html')
    pt = check_outpath(file=out)
    Path(pt).write_text(page)
    print(f'wrote {pt} ({os.path.getsize(pt) / 1024:.0f} KB), {len(detail)} wells')
    return pt


def _run_cfg(run: dict, base: str) -> Config:
    '''
    _run_cfg(): load one run named by a combine block

    Parameters:
    run (dict, required): one entry of the combine block: config, label
    base (str, required): directory the combining configuration sits in
    '''
    path = run['config'] if os.path.isabs(run['config']) else os.path.join(base, run['config'])
    return load_config(path)


def _attempts(run: dict, base: str) -> list:
    '''
    _attempts(): one record per well of one run, ready to compare across runs

    A run with a plate map is read from its master table, which already carries
    the plate, the well and whatever identify() named.  A run without one - a
    pool of cherry-picked wells, say - is read from its QC table instead and
    simply has no well to name; it can still confirm a design.

    Parameters:
    run (dict, required): one entry of the combine block: config, label
    base (str, required): directory the combining configuration sits in

    Dependencies: load_config(), bucket(), confidence()
    '''
    sub = _run_cfg(run, base)
    label = run.get('label') or sub.name
    empty = set()
    if os.path.exists(sub.out('_empty.csv')):
        empty = {(r['group_name'], r['reference']) for r in _rows(sub.out('_empty.csv'))
                 if r['empty_backbone'] == 'yes'}

    if os.path.exists(sub.out('_master.csv')):
        rows = _rows(sub.out('_master.csv'))
    else:
        rows = _qc_as_wells(sub)

    out = []
    for r in rows:
        cas = sub.library_of(r['design']).cassette
        out.append({**r, 'run': label, 'status': bucket(r, cas, empty),
                    'confidence': confidence(r, sub.thresholds),
                    'reads': int(r.get('assigned') or 0),
                    'gif': gif_path(sub, r.get('pool', ''), r['design'])})
    return out


def gif_path(cfg: Config, pool: str, design: str) -> str:
    '''
    gif_path(): where this run keeps the alignment map for one reference

    SAVEMONEY draws one map per reference per pool - the whole plasmid in
    rows, every position coloured match, mismatch, indel or not covered.  It
    is the read evidence behind the call, so the pages link to it.

    The path is returned only when the file is actually there: a run whose
    results have been moved, or a reference the pool never carried, has no
    map, and a link to one that is missing would claim evidence that cannot
    be looked at.

    Parameters:
    cfg (Config, required): the run's own configuration
    pool (str, required): the pool the reference was sequenced in
    design (str, required): the reference name

    Returns: absolute path, or '' when there is no map to show
    '''
    if not cfg.gif or not pool or not design:
        return ''
    path = cfg.path(cfg.gif.format(pool=pool, design=design))
    return path if os.path.exists(path) else ''


def _qc_as_wells(sub: Config) -> list:
    '''
    _qc_as_wells(): a run with no plate map, shaped like one that has one

    Parameters:
    sub (Config, required): the run's own configuration
    '''
    def side(suffix):
        return {(r['group_name'], r['reference']): r for r in _rows(sub.out(suffix))} \
            if os.path.exists(sub.out(suffix)) else {}

    junc, idn = side('_cassette_qc.csv'), side('_identity.csv')
    rows = []
    for r in _rows(sub.out('_qc.csv')):
        if r.get('is_vector') == 'True':
            continue
        k = (r['group_name'], r['reference'])
        rows.append({**r, 'design': r['reference'], 'pool': r['group_name'],
                     'plate': '', 'well': '', 'picked': 'yes', 'oligo_id': '', 'edit': '',
                     'junction_verdict': junc.get(k, {}).get('junction_verdict', ''),
                     'junction_status': junc.get(k, {}).get('status', ''),
                     'holds': idn.get(k, {}).get('holds', ''),
                     'holds_offset': idn.get(k, {}).get('offset', ''),
                     'holds_confidence': idn.get(k, {}).get('holds_confidence', '')})
    return rows


def _ids_by_design(run: dict, base: str) -> dict:
    '''
    _ids_by_design(): every oligo id that maps onto each design name

    Inserts are deduplicated before they are ordered, so one design can serve
    several rows of the oligo sheet.  The transfer list names them all, because
    one well of plasmid closes more than one line of the order.

    Parameters:
    run (dict, required): one entry of the combine block
    base (str, required): directory the combining configuration sits in
    '''
    sub = _run_cfg(run, base)
    out = defaultdict(list)
    for lib in sub.libs:
        sheet = sub.path(lib.designs.get('sheet', ''))
        if not sheet or not os.path.exists(sheet):
            continue
        idc = lib.designs.get('id_col', 'ID')
        with open(sheet, encoding='utf-8-sig', newline='') as f:
            for r in csv.DictReader(f):
                name = lib.design_name(r.get(idc, ''))
                if name and r[idc] not in out[name]:
                    out[name].append(r[idc])
    return out


def combine(cfg: Config) -> pd.DataFrame:
    '''
    combine(): one answer per design, across every run of a project

    A library is rarely finished in one sequencing run.  Each run scores the
    wells it saw, and a design can fail in one and pass in the next, so the
    question the bench actually asks - do we have this plasmid, and where is it -
    is only answerable across runs.

    Every well of every run named in the `combine` block is collapsed to one
    record per design: the best attempt wins, a confirmed well ahead of any
    failure and, among equals, the deepest.  Confirmed designs are then laid
    out into fresh 96-well plates in ascending design number, column-major, and
    written as a transfer list the bench can pipette from.

    The page uses the same status vocabulary as every per-run report, so a
    colour means the same thing wherever it is read.

    Parameters:
    cfg (Config, required): a configuration whose `combine` block names the runs

    Dependencies: _attempts(), _ids_by_design(), bucket(), css_status()
    '''
    spec = cfg.combine or {}
    if not spec.get('runs'):
        raise ValueError('combine needs a combine.runs list: the runs to pull together')

    labels = spec.get('libraries') or {}

    def lib_of(design):
        for label, rx in labels.items():
            if re.search(rx, design):
                return label
        return cfg.library_of(design).name or cfg.name

    attempts, ids = [], defaultdict(list)
    for run in spec['runs']:
        attempts += _attempts(run, cfg.base)
        for design, got in _ids_by_design(run, cfg.base).items():
            for i in got:
                if i not in ids[design]:
                    ids[design].append(i)

    by = defaultdict(list)
    for a in attempts:
        by[a['design']].append(a)
    # the question is which of the designed plasmids exist, so the denominator
    # is the oligo sheet, not the runs: a design that was never staged at all is
    # as missing as one whose well failed, and has to be visible as such
    for design in ids:
        by.setdefault(design, [])
    # a plate sheet can carry a slot past the end of the library - a number
    # written into a spare well.  With no oligo behind it and no read under it,
    # it is a gap in the plate, not a plasmid anyone is waiting for
    phantom = [d for d, got in by.items()
               if d not in ids and not any(a['reads'] for a in got)]
    for d in phantom:
        del by[d]
    if phantom:
        print(f'{len(phantom)} plate slot(s) with no oligo and no reads left out: '
              + ', '.join(sorted(phantom)[:6]) + ('...' if len(phantom) > 6 else ''))

    rank = {k: i for i, (k, _, _, _) in enumerate(STATUS)}

    def best_first(a):
        # a confirmed well beats any failure however deep, and among equals the
        # deepest well wins: that is the one whose consensus is most trustworthy
        return (not a['status'].startswith('PASS'), rank[a['status']], -a['reads'])

    rows = []
    for design, got in by.items():
        got.sort(key=best_first)
        b = got[0] if got else {'status': 'NOT_PICKED', 'confidence': 'low',
                                'run': '', 'reads': 0, 'verdict': 'NEVER_SEQUENCED'}
        picked = [a for a in got if a.get('picked') != 'no']
        rows.append({
            'library': lib_of(design), 'design': design, 'number': _number(design) or 0,
            'status': b['status'], 'confidence': b['confidence'],
            'edit': b.get('edit', ''), 'oligo': b.get('oligo_id', ''),
            'ids': '; '.join(ids.get(design, [])),
            'attempts': len(picked), 'runs': '; '.join(dict.fromkeys(a['run'] for a in got)),
            'run': b['run'], 'source_plate': b.get('plate', ''), 'source_well': b.get('well', ''),
            'nanopore_mix': b.get('pool', ''), 'reads': b['reads'],
            'verdict': b.get('verdict', ''), 'junction': b.get('junction_verdict', ''),
            'holds': b.get('holds', ''), 'holds_offset': b.get('holds_offset', ''),
            'holds_confidence': _agreed_hold(got, b), 'holds_runs': len(
                {a['run'] for a in got if a.get('holds') and a['holds'] == b.get('holds')}),
            'insert_match': b.get('insert_match', ''),
            'designed_insert': b.get('expected_insert', ''),
            'observed_insert': b.get('observed_insert', ''),
            # every attempt's alignment map, best first, so a design tried in
            # more than one run can be read run against run rather than only
            # through whichever well happened to win
            '_maps': [{'path': a['gif'], 'run': a['run'], 'pool': a.get('pool', ''),
                       'reads': a['reads'], 'status': a['status']}
                      for a in got if a.get('gif')],
        })
    rows.sort(key=lambda r: (r['library'], r['number']))

    cols = ['library', 'design', 'number', 'status', 'confidence', 'edit', 'oligo', 'ids',
            'attempts', 'runs', 'run', 'source_plate', 'source_well', 'nanopore_mix',
            'reads', 'verdict', 'junction', 'holds', 'holds_offset', 'holds_confidence',
            'holds_runs', 'insert_match',
            'designed_insert', 'observed_insert']
    df = _write(rows, cfg.out('_by_design.csv'), cols)

    for label in dict.fromkeys(r['library'] for r in rows):
        mine = [r for r in rows if r['library'] == label]
        ok = sum(1 for r in mine if r['status'].startswith('PASS'))
        print(f'{label}: {ok}/{len(mine)} confirmed')
    withmap = sum(1 for r in rows if r['_maps'])
    print(f'alignment maps found for {withmap}/{len(rows)} designs '
          f'({sum(len(r["_maps"]) for r in rows)} in all)')
    # two pages: the plates to build, and the library as it stands
    _combine_page(cfg, rows, 'generated')
    _combine_page(cfg, rows, 'attempted')
    return df


COMBINE_JS = '''
const D = DATA;
function esc(s){return (s||'').replace(/[&<>]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;'}[c]));}
function show(k){
  const d = D[k]; if(!d) return;
  const td = document.querySelector('td[data-k="'+k+'"]');
  document.querySelectorAll('td.sel').forEach(t=>t.classList.remove('sel'));
  document.querySelectorAll('td[data-k="'+k+'"]').forEach(t=>t.classList.add('sel'));
  const el = td ? td.closest('.wrap').querySelector('.panel') : null;
  if(!el) return;
  let extra = '';
  if(d.holds) extra += '<dt>actually holds</dt><dd><b>'+esc(d.holds)+'</b>'+
    (d.holds_offset?' ('+esc(d.holds_offset)+' from this design)':'')+' &mdash; an exact '+
    'match to another member of this library, so the plasmid is good, only mislabelled.'+
    (d.hconf?'<br><span class="dots d-'+esc(d.hconf)+'"></span> <b>'+esc(d.hconf)+
      '</b> confidence in that identification &mdash; '+esc(d.hlabel)+
      (d.hruns>1?', and '+d.hruns+' separate runs named the same design':''):'')+'</dd>';
  if(d.insert_match==='extra_5g') extra += "<dt>spacer</dt><dd>carries one extra 5' G, "+
    'accepted here: U6 and 7SK both prefer a G there and the base sits outside the '+
    'protospacer match.</dd>';
  if(d.attempts>1) extra += '<dt>attempts</dt><dd>'+d.attempts+' wells picked, across '+
    esc(d.runs)+'</dd>';
  el.innerHTML =
    '<h4>'+esc(d.design)+'</h4>'+
    '<div class="well">'+PLATE_WORD+' '+d.np+' well <b>'+d.nw+'</b></div>'+
    '<dl>'+
      '<dt>status</dt><dd><b>'+esc(d.status)+'</b> &mdash; '+esc(d.slabel)+'</dd>'+
      '<dt>confidence</dt><dd><span class="dots d-'+esc(d.conf)+'"></span> '+
        esc(d.conf)+' &mdash; '+esc(d.clabel)+'</dd>'+
      '<dt>edit</dt><dd>'+esc(d.edit)+'</dd>'+
      '<dt>serves</dt><dd>'+esc(d.ids||d.oligo)+'</dd>'+
      '<dt>'+(d.status.indexOf('PASS')===0?'take from':'well tried')+'</dt>'+
      '<dd>'+(d.sp?'plate '+esc(d.sp)+' well <b>'+esc(d.sw)+'</b>':'&mdash;')+
        ' <span class="muted">('+esc(d.run)+', mix '+esc(d.mix)+')</span></dd>'+
      '<dt>reads</dt><dd>'+d.reads+'</dd>'+
      '<dt>cassette</dt><dd>'+esc(d.junction||'not scored')+'</dd>'+
      extra +
    '</dl>'+
    (d.obs?'<div><b>observed insert</b><div class="seq">'+d.obs+'</div></div>':'')+
    mapsHtml(d);
}
document.addEventListener('click',e=>{const td=e.target.closest('td[data-k]'); if(td) show(td.dataset.k);});
document.addEventListener('keydown',e=>{
  if(e.key!=='Enter'&&e.key!==' ')return;
  const td=document.activeElement.closest?document.activeElement.closest('td[data-k]'):null;
  if(td){e.preventDefault();show(td.dataset.k);}
});
document.querySelectorAll('button.tsv').forEach(b=>b.addEventListener('click',()=>{
  const t = document.getElementById(b.dataset.for);
  const text = [...t.querySelectorAll('tr')].map(r =>
    [...r.children].map(c=>c.innerText.replace(/\\t/g,' ')).join('\\t')).join('\\n');
  navigator.clipboard.writeText(text).then(()=>{
    const was = b.textContent; b.textContent = 'copied'; setTimeout(()=>b.textContent=was, 1200);
  });
}));
document.querySelectorAll('table.sortable th').forEach((th,i)=>{
  th.style.cursor='pointer';
  th.addEventListener('click',()=>{
    const tb=th.closest('table').tBodies[0];
    const asc=!(th.dataset.asc==='1'); th.dataset.asc=asc?'1':'0';
    const rows=[...tb.rows].sort((a,b)=>{
      const x=a.cells[i].innerText, y=b.cells[i].innerText;
      const nx=parseFloat(x), ny=parseFloat(y);
      const c=(!isNaN(nx)&&!isNaN(ny))?nx-ny:x.localeCompare(y);
      return asc?c:-c;
    });
    rows.forEach(r=>tb.appendChild(r));
  });
});
'''


def _agreed_hold(got: list, best: dict) -> str:
    """
    _agreed_hold(): a swap's grade, lifted when separate runs agree on it

    Two runs that independently read the same well and name the same design
    are better evidence than either alone: a basecall error deep enough to
    invent an exact match would have to happen twice, the same way.  That is
    worth more than read depth, so it lifts the grade one step - never past
    the grades the vocabulary defines, and never for a well only read once.

    Parameters:
    got (list, required): every attempt at this design
    best (dict, required): the attempt the page reports

    Returns: 'high', 'medium', 'low', or '' when nothing is held
    """
    grade = best.get('holds_confidence', '')
    holds = best.get('holds', '')
    if not grade or not holds:
        return ''
    agree = {a['run'] for a in got if a.get('holds') == holds}
    if len(agree) < 2:
        return grade
    order = [g for g, _, _ in HOLD_CONFIDENCE]       # high, medium, low
    return order[max(0, order.index(grade) - 1)]


def _maps_for(maps: list, here: str) -> list:
    '''
    _maps_for(): alignment maps as the page can reach them, best attempt first

    Parameters:
    maps (list, required): records as combine() collected them, best first
    here (str, required): directory the page is written into

    Returns: list of {src, lab}, src relative to the page
    '''
    out = []
    for m in maps:
        lab = f'{m["run"]} \u00b7 mix {m["pool"]} \u00b7 {m["reads"]} reads \u00b7 {m["status"]}'
        out.append({'src': _rel_url(m['path'], here), 'lab': lab})
    return out


def _rel_url(path: str, here: str) -> str:
    '''
    _rel_url(): a file path as a link from a page sitting in `here`

    Parameters:
    path (str, required): absolute path to the file
    here (str, required): directory the page is written into
    '''
    if not path:
        return ''
    try:
        rel = os.path.relpath(path, here)
    except ValueError:                      # different drive on Windows
        rel = path
    return _urlquote(rel.replace(os.sep, '/'))


def _urlquote(rel: str) -> str:
    '''
    _urlquote(): escape a relative path for an href, leaving the slashes alone

    Run directories carry characters a browser reads as syntax - MUZ380 keeps
    one under `epegRNAs_&_ngRNAs`, and a bare `&` inside an HTML attribute
    starts an entity - so the path has to be quoted, not pasted.

    Parameters:
    rel (str, required): a relative path, already using forward slashes
    '''
    return quote(rel, safe='/')


def _new_plates(designs: list, rows_label: str, n_cols: int) -> list:
    '''
    _new_plates(): lay confirmed designs out into fresh plates, column-major

    Ascending design number down each column, so the new plate reads in the
    same order as the oligo sheet with the gaps closed up.

    Parameters:
    designs (list, required): design records, already in the order to lay out
    rows_label (str, required): row letters, e.g. 'ABCDEFGH'
    n_cols (int, required): columns per plate
    '''
    per = len(rows_label) * n_cols
    out = []
    for i, d in enumerate(designs):
        plate, slot = divmod(i, per)
        col, row = divmod(slot, len(rows_label))
        out.append({**d, 'np': plate + 1, 'nw': f'{rows_label[row]}{col + 1}',
                    'nrow': rows_label[row], 'ncol': col + 1})
    return out


def _combine_page(cfg: Config, rows: list, which: str = 'generated') -> str:
    '''
    _combine_page(): the cross-run page - plate maps, a list, exceptions

    Two shapes, because two different questions are asked of this data.

    'generated' lays out only the designs that are confirmed, in ascending
    number with the gaps closed up, and is a plan for the bench: these plates
    are the ones to build, and the transfer list says which well to pipette
    each one from.

    'attempted' lays out every design in the library, gaps included, so a
    well's position is its design number and the map reads as the library
    itself: what is here, what failed and what was never picked, in place.

    Parameters:
    cfg (Config, required): the combining configuration
    rows (list, required): one record per design, as combine() built them
    which (str, optional): 'generated' or 'attempted' (Default: 'generated')

    Dependencies: _new_plates(), css_status()
    '''
    full = which == 'attempted'
    spec = cfg.combine or {}
    rep = cfg.report or {}
    rows_label = spec.get('rows', 'ABCDEFGH')
    n_cols = int(spec.get('n_cols', 12))
    libs = list(dict.fromkeys(r['library'] for r in rows))

    # the maps sit where each run left them, so the page links across to them
    # rather than copying 90-odd MB of image next to itself.  That keeps the
    # page one file, and keeps it honest: it shows the map the run produced.
    here = os.path.dirname(os.path.abspath(
        cfg.out('_attempted.html' if full else '_generated.html')))

    laid, data = {}, {}
    for lib in libs:
        ok = [r for r in rows if r['library'] == lib
              and (full or r['status'].startswith('PASS'))]
        laid[lib] = _new_plates(sorted(ok, key=lambda r: r['number']), rows_label, n_cols)
        for r in laid[lib]:
            key = f'{lib}:{r["np"]}:{r["nw"]}'
            r['_k'] = key
            data[key] = {
                'design': r['design'], 'np': r['np'], 'nw': r['nw'],
                'status': r['status'], 'slabel': SLABEL[r['status']],
                'conf': r['confidence'], 'clabel': CLABEL[r['confidence']],
                'edit': r['edit'], 'ids': r['ids'], 'oligo': r['oligo'],
                'sp': r['source_plate'], 'sw': r['source_well'], 'run': r['run'],
                'mix': r['nanopore_mix'], 'reads': r['reads'], 'junction': r['junction'],
                'holds': r['holds'], 'holds_offset': r['holds_offset'],
                'hconf': r['holds_confidence'],
                'hlabel': HLABEL.get(r['holds_confidence'], ''),
                'hruns': r['holds_runs'],
                'insert_match': r['insert_match'],
                'attempts': r['attempts'], 'runs': r['runs'],
                'obs': _diffmark(r['designed_insert'], r['observed_insert']),
                'maps': _maps_for(r['_maps'], here),
            }

    dots = {'high': '&bull;&bull;&bull;', 'medium': '&bull;&bull;', 'low': '&bull;'}

    def plate_html(lib, plate):
        cells = {(r['nrow'], r['ncol']): r for r in laid[lib] if r['np'] == plate}
        out = ['<table class="plate"><tr><th></th>' +
               ''.join(f'<th>{c}</th>' for c in range(1, n_cols + 1)) + '</tr>']
        for row in rows_label:
            tds = [f'<th>{row}</th>']
            for c in range(1, n_cols + 1):
                r = cells.get((row, c))
                if not r:
                    tds.append('<td class="empty"></td>')
                    continue
                tds.append(f'<td class="s-{_cls(r["status"])}" data-k="{r["_k"]}" '
                           f'tabindex="0" title="{r["design"]} &mdash; {r["status"]}">'
                           f'<span class="n">{r["number"]}</span>'
                           f'<span class="c">{dots[r["confidence"]]}</span></td>')
            out.append('<tr>' + ''.join(tds) + '</tr>')
        return '\n'.join(out) + '</table>'

    TCOLS = ([('np', 'plate'), ('nw', 'well'), ('design', 'design'),
              ('status', 'status'), ('confidence', 'confidence'), ('edit', 'edit'),
              ('attempts', 'wells picked'), ('reads', 'best reads'),
              ('holds', 'actually holds'), ('runs', 'runs tried')]
             if full else
             [('np', 'new plate'), ('nw', 'new well'), ('design', 'design'),
              ('edit', 'edit'), ('ids', 'IDs it serves'), ('reads', 'reads'),
              ('junction', 'junction'), ('source_plate', 'from plate'),
              ('source_well', 'from well'), ('nanopore_mix', 'nanopore mix'),
              ('run', 'run')])

    def transfer_html(lib):
        tid = f'tsv-{_cls(lib)}'
        head = ''.join(f'<th>{h}</th>' for _, h in TCOLS) \
            + ('' if full else '<th>ng/&micro;L</th>')
        body = ''
        for r in laid[lib]:
            cells = ''.join(f'<td>{_html.escape(str(r[k]))}</td>' for k, _ in TCOLS)
            cls = '' if r['status'].startswith('PASS') else ' class="weak"'
            body += (f'<tr{cls if full else ""}>' + cells
                     + ('' if full else '<td></td>') + '</tr>')
        title = 'Every design' if full else 'Transfer list'
        return (f'<h3>{title} <button class="tsv" data-for="{tid}">Copy TSV</button></h3>'
                f'<table class="sortable" id="{tid}"><thead><tr>{head}</tr></thead>'
                f'<tbody>{body}</tbody></table>')

    seen = {r['status'] for lib in libs for r in laid[lib]}
    edge = ';box-shadow:inset 0 0 0 1px #d6d1c9'
    legend = ('<div class="legend">' + ''.join(
        f'<span><i style="background:{c}{edge if k == "NOT_PICKED" else ""}"></i>{lab}</span>'
        for k, c, lab, _ in STATUS if k in seen) +
        '<span class="muted">click any well for its detail</span></div>'
        '<div class="legend"><span class="muted">confidence:</span>' + ''.join(
        f'<span><i class="c{3 - i}"></i>{c} &mdash; {lab}</span>'
        for i, (c, lab, _) in enumerate(CONFIDENCE)) + '</div>')

    cards = []
    for lib in libs:
        mine = [r for r in rows if r['library'] == lib]
        ok = sum(1 for r in mine if r['status'].startswith('PASS'))
        cards.append((f'{ok} / {len(mine)}', f'{lib} confirmed', ''))
    total = sum(1 for r in rows if r['status'].startswith('PASS'))
    cards.append((str(total), 'confirmed in all', ''))
    cards.append((' + '.join(str(max((r['np'] for r in laid[lib]), default=0))
                             for lib in libs),
                  'plates in this layout' if full else 'new 96-well plates', ''))
    swaps = [r for r in rows if r['holds']]
    cards.append((str(len(swaps)), 'wells holding another design', '#7b2d8e' if swaps else ''))
    cards_html = '<div class="cards">' + ''.join(
        f'<div class="card"><div class="v"{f" style=color:{c}" if c else ""}>{v}</div>'
        f'<div class="k">{_html.escape(str(k))}</div></div>' for v, k, c in cards) + '</div>'

    secs = ''
    for lib in libs:
        mine = [r for r in rows if r['library'] == lib]
        ok = len(laid[lib])
        nplate = max((r['np'] for r in laid[lib]), default=0)
        plates = ''.join(
            f'<div><h4>{_html.escape(lib)} plate {pl} '
            f'<span class="muted">({sum(1 for r in laid[lib] if r["np"] == pl)} wells)'
            f'</span></h4>{plate_html(lib, pl)}</div>' for pl in range(1, nplate + 1))
        blurb = (f'all {len(mine)} designs over {nplate} '
                 f'{"plate" if nplate == 1 else "plates"}, in design-number order, '
                 f'so a well&rsquo;s position is its number &mdash; '
                 f'{sum(1 for r in mine if r["status"].startswith("PASS"))} confirmed.'
                 if full else
                 f'{ok} of {len(mine)} confirmed, into {nplate} new 96-well '
                 f'{"plate" if nplate == 1 else "plates"}.')
        secs += (f'<h2>{_html.escape(lib)}</h2><p>{blurb}</p>'
                 f'<div class="wrap"><div class="plates">{plates}</div>'
                 f'<div class="panel" id="panel-{_cls(lib)}">'
                 '<h4>Click a well</h4><div class="well">Its detail shows here.</div></div></div>'
                 + transfer_html(lib))

    if swaps:
        secs += ('<h2>Wells holding a different library member</h2>'
                 '<p>The plasmid in each of these wells is a real member of its own library, '
                 'just not the one the well is labelled with. Nothing is wrong with the DNA, '
                 'so a well here is worth keeping - and where the design it actually holds was '
                 'never picked anywhere else, this well is the only copy of it.</p>'
                 '<table class="sortable"><thead><tr><th>labelled</th><th>actually holds</th>'
                 '<th>how sure</th><th>runs agreeing</th>'
                 '<th>offset</th><th>reads</th><th>run</th><th>from plate</th><th>from well</th>'
                 '<th>is the design it holds confirmed elsewhere?</th></tr></thead><tbody>' +
                 ''.join(
                     '<tr>' + ''.join(f'<td>{_html.escape(str(v))}</td>' for v in (
                         r['design'], r['holds'], r['holds_confidence'], r['holds_runs'],
                         r['holds_offset'], r['reads'], r['run'],
                         r['source_plate'], r['source_well'],
                         'yes' if any(x['design'] == r['holds']
                                      and x['status'].startswith('PASS') for x in rows)
                         else 'NO - this well is the only copy')) + '</tr>'
                     for r in sorted(swaps, key=lambda r: -r['reads'])) +
                 '</tbody></table>')

    gaps = [] if full else [r for r in rows if not r['status'].startswith('PASS')]
    if gaps:
        secs += (f'<h2>Not yet confirmed ({len(gaps)})</h2>'
                 '<table class="sortable"><thead><tr><th>design</th><th>library</th>'
                 '<th>status</th><th>confidence</th><th>attempts</th><th>best reads</th>'
                 '<th>runs tried</th><th>nearest match</th></tr></thead><tbody>' +
                 ''.join('<tr>' + ''.join(f'<td>{_html.escape(str(v))}</td>' for v in (
                     r['design'], r['library'], SLABEL[r['status']], r['confidence'],
                     r['attempts'], r['reads'], r['runs'], r['holds'] or '')) + '</tr>'
                     for r in sorted(gaps, key=lambda r: (r['library'], r['number']))) +
                 '</tbody></table>')

    if full:
        title = (rep.get('attempted_title')
                 or f'{cfg.name} &mdash; every design attempted')
        intro = rep.get('attempted_intro') or (
            'Every design in the library, laid out in number order with the gaps left '
            'in place, so a well&rsquo;s position is its design number and the map reads '
            'as the library itself. Colour is what the best attempt at that design came '
            'to; the tick is how sure that call is. The companion page shows only the '
            'confirmed plasmids, with the gaps closed up, as plates to build.')
    else:
        title = rep.get('title') or f'{cfg.name} &mdash; plasmids generated'
        intro = rep.get('intro') or (
            'Every nanopore run to date, combined. A design counts as confirmed when at '
            'least one well passed read depth, matched its designed insert, and scored a '
            'clean cassette &mdash; the same rule each run&rsquo;s own worklist uses. '
            'Where a design passed more than once the deepest passing well is shown. New '
            'plates are filled column-major in ascending design number, so the layout matches the oligo '
            'sheet with the gaps closed up; the ng/&micro;L column is left blank for '
            'NanoDrop. The companion page lays out every design attempted, gaps included.')

    page = ('<!DOCTYPE html>\n<meta charset="utf-8">\n'
            f'<title>{_html.escape(re.sub("&[a-z]+;", "-", title))}</title>\n'
            f'<style>{CSS.replace("/*STATUS*/", css_status())}\n'
            '.cards{display:flex;gap:18px;flex-wrap:wrap;margin:18px 0}\n'
            '.card{background:#fff;border:1px solid #e6e2db;border-radius:9px;'
            'padding:13px 17px;min-width:120px}\n'
            '.card .v{font-size:23px;font-weight:650}\n'
            '.card .k{color:#777;font-size:12px;margin-top:2px}\n'
            'button.tsv{font:inherit;font-size:12px;padding:3px 10px;margin-left:10px;'
            'border:1px solid #d6d1c9;border-radius:5px;background:#fff;cursor:pointer}\n'
            '</style>\n'
            f'<h1>{title}</h1>\n<p>{intro}</p>\n{cards_html}\n{legend}\n{secs}\n'
            f'{definitions_html(cfg.thresholds, seen, cfg.cassette.anchor)}\n'
            f'<footer>{_html.escape(cfg.name)} &middot; '
            f'{len(rows)} designs across {len(spec["runs"])} runs</footer>\n'
            '<script>\n'
            f'const PLATE_WORD = {json.dumps("plate" if full else "new plate")};\n'
            f'const DATA = {json.dumps(data)};\n{MAPJS}\n{COMBINE_JS}</script>\n')

    out = cfg.out('_attempted.html' if full else '_generated.html')
    check_outpath(out)
    with open(out, 'w', encoding='utf-8') as f:
        f.write(page)
    print(f'wrote {out} ({len(page) // 1024} KB), {len(rows)} designs')
    return out


def run(config: str | Path, stages: list[str] | None = None) -> None:
    '''
    run(): every stage in order, from a run configuration

    Parameters:
    config (str | Path, required): configuration .json file path
    stages (list[str], optional): only these stages (Default: None -> all of them)

    Dependencies: load_config(), qc(), cassette_qc(), artifacts(), empty_backbone(),
                  identify(), rescue(), master(), worklist(), plots(), report()
    '''
    cfg = load_config(config)
    order = [('qc', qc), ('cassette', cassette_qc), ('artifacts', artifacts),
             ('empty', empty_backbone), ('identify', identify), ('rescue', rescue),
             ('master', master), ('worklist', worklist), ('plots', plots),
             ('report', report)]
    # a configuration that names other runs has no results directory of its own,
    # so it runs combine() and nothing else; a single run has nothing to combine
    if cfg.combine:
        order = [('combine', combine)]
    for name, fn in order:
        if stages and name not in stages:
            continue
        print(f'\n=== {name} ===')
        fn(cfg)


# Staging
def _stage_libraries(cfg: Config) -> dict:
    '''
    _stage_libraries(): the plasmid source each mix prefix draws from

    A pool can hold more than one library - a plate of epegRNAs with a few
    ngRNA re-picks dropped into the wells a red colony emptied - and then the
    letter in front of a mix entry says which library the design came from.
    `stage.libraries` maps that letter to the directory its .fasta files sit in
    and the name they are written under.  With no `libraries` block there is a
    single unnamed library, which is what every single-library run has.

    Parameters:
    cfg (Config, required): run configuration, using its `stage` block

    Dependencies: Config.path()
    '''
    st = cfg.stage or {}
    fmt = cfg.designs.get('name_format', '{n}')
    libs = {}
    for key, spec in (st.get('libraries') or {}).items():
        spec = spec or {}
        libs[str(key).strip()] = {
            'plasmids': cfg.path(spec.get('plasmids', st.get('plasmids', ''))),
            'name_format': spec.get('name_format', fmt)}
    default = str(st.get('default_library', '')).strip()
    libs.setdefault(default, {'plasmids': cfg.path(st.get('plasmids', '')),
                              'name_format': fmt})
    return libs


def _mix_refs(mix: str, pool: str, libs: dict, default_lib: str, aliases: dict) -> list:
    '''
    _mix_refs(): the (reference, .fasta) pairs one row of a nanopore sheet names

    A mix entry is a design number, optionally with its library's letter in
    front and the colony it was picked from behind: `n199c2` is the second
    colony of ngRNA design 199.  Both colonies hold the same designed plasmid,
    so the suffix chooses no different reference and is dropped here - it is
    the bench's record of which tube, not a sequence.  Reading the numbers out
    with a bare digit scan instead would take `e705c1` for designs 705 and 1,
    which is why the entry is parsed whole and an entry that will not parse
    stops the staging rather than quietly contributing a wrong reference.

    Parameters:
    mix (str, required): the sheet's mix cell, e.g. "[384,392,e459,n199c2,]"
    pool (str, required): the pool the cell belongs to, for error messages
    libs (dict, required): library letter -> {plasmids, name_format}
    default_lib (str, required): the library an entry with no letter belongs to
    aliases (dict, required): entry (letter + number) -> reference name, for the
                              designs whose sheet position is not their own number
    '''
    refs = []
    fmts = {k: v['name_format'] for k, v in libs.items()}
    for token in (t.strip() for t in str(mix).strip().strip('[]').split(',')):
        if not token:
            continue
        m = _MIX_TOKEN.match(token)
        if not m:
            raise ValueError(f'{pool}: cannot read {token!r} as a design in {mix!r}. A mix '
                             'entry is a number, optionally with its library letter in front '
                             'and the colony (c1, c2) behind.')
        lib = m.group('lib') or default_lib
        if lib not in libs:
            raise ValueError(f'{pool}: {token!r} names library {lib!r}, which stage.libraries '
                             f'does not define (it has {sorted(libs)})')
        name = _design_of(token, fmts, default_lib, aliases)
        refs.append((name, os.path.join(libs[lib]['plasmids'], f'{name}.fasta')))
    return refs


def stage(cfg: Config, copy_fastq: bool = True) -> pd.DataFrame:
    '''
    stage(): build a SAVEMONEY cluster_src/ - fasta/, fastq/ and samples.csv

    This runs before sequencing, not as part of run(), and it is here rather
    than in a bench-side script because it is what decides which references a
    pool gets, and that decision is what the rest of the pipeline can only
    report on afterwards.

    Every pool gets the designs its row of the nanopore sheet names, plus each
    .fasta in stage.extra.  Those extras should be both the parental vector and
    the bare backbone.  An uncut or re-closed parental carries the stuffer and
    makes a red colony, so the bench skips it; self-ligated bare backbone makes
    a white one and gets picked, which makes it the failure that actually
    survives into the plate.  Giving it no reference of its own does not make
    it go away - its reads attach to whichever designed plasmid is nearest, and
    a well that was never inoculated can come back with hundreds of them.

    A pool that holds two libraries needs the backbone of each, and only of
    each: stage.extra_by_pool adds references to the pools whose names match a
    pattern, so a mixed plate can carry both while the single-library plates
    beside it are not given a decoy they cannot contain.

    Parameters:
    cfg (Config, required): run configuration, using its `stage` block
    copy_fastq (bool, optional): copy the per-pool reads in as well (Default: True)

    Dependencies: fnmatch, shutil, Counter, Config.path(), _stage_libraries(), _mix_refs()
    '''
    import fnmatch
    import shutil
    from collections import Counter

    st = cfg.stage
    if not st:
        raise ValueError('stage requires a `stage` block in the configuration')
    pool_col = st.get('pool_col', 'nanopore_name')
    mix_col = st.get('mix_col', 'plasmid_mix')
    libs = _stage_libraries(cfg)
    default_lib = str(st.get('default_library', '')).strip()
    aliases = {str(k).strip(): str(v).strip() for k, v in (st.get('aliases') or {}).items()}

    pools = {}
    with open(cfg.path(st['sheet']), encoding='utf-8-sig', newline='') as f:
        for r in csv.DictReader(f):
            pool = r[pool_col].strip()
            pools[pool] = _mix_refs(r[mix_col], pool, libs, default_lib, aliases)

    extras = [cfg.path(x) for x in st.get('extra', [])]
    by_pool = {k: [cfg.path(x) for x in (v or [])]
               for k, v in (st.get('extra_by_pool') or {}).items()}

    def pool_extras(pool: str) -> list:
        got = list(extras)
        for pattern, files in by_pool.items():
            if fnmatch.fnmatch(pool, pattern):
                got += [f for f in files if f not in got]
        return got

    out_dir = cfg.path(st['out'])
    fa_dir = os.path.join(out_dir, 'fasta')
    os.makedirs(fa_dir, exist_ok=True)
    prefix = str(st['prefix']).rstrip('/')

    rows, sources, missing, extra_stems = [], {}, [], []
    for pool, refs in pools.items():
        entries = list(refs)
        for x in pool_extras(pool):
            stem = os.path.basename(x)[:-len('.fasta')]
            entries.append((stem, x))
            if stem not in extra_stems:
                extra_stems.append(stem)
        seen = set()
        for ref, src in entries:
            if ref in seen:
                raise ValueError(f'{pool} names {ref} twice: a pool cannot tell two copies of '
                                 'one reference apart, so the second would never be assigned')
            seen.add(ref)
            if sources.setdefault(ref, src) != src:
                raise ValueError(f'{ref} is two different files: {sources[ref]} and {src}')
            rows.append({'group_name': pool,
                         'ref_fname': f'{prefix}/fasta/{ref}.fasta',
                         'fastq_fname': f'{prefix}/fastq/{pool}.fastq.gz'})

    for ref in sorted(sources):
        if not os.path.exists(sources[ref]):
            missing.append(ref)
            continue
        shutil.copy2(sources[ref], os.path.join(fa_dir, f'{ref}.fasta'))

    if copy_fastq and st.get('fastq'):
        fq_dir = os.path.join(out_dir, 'fastq')
        os.makedirs(fq_dir, exist_ok=True)
        for pool in pools:
            src = os.path.join(cfg.path(st['fastq']), f'{pool}.fastq.gz')
            if os.path.exists(src):
                shutil.copy2(src, os.path.join(fq_dir, f'{pool}.fastq.gz'))
            else:
                missing.append(f'{pool}.fastq.gz')

    df = _write(rows, os.path.join(out_dir, 'samples.csv'),
                ['group_name', 'ref_fname', 'fastq_fname'])
    per = sorted(set(Counter(r['group_name'] for r in rows).values()))
    print(f'{len(pools)} pools x {per} refs = {len(rows)} rows')
    print(f'{len(sources)} fastas staged to {fa_dir}')
    held = Counter(os.path.basename(x)[:-len('.fasta')]
                   for pool in pools for x in pool_extras(pool))
    for stem in extra_stems:
        where = 'every pool' if held[stem] == len(pools) else f'{held[stem]}/{len(pools)} pools'
        flag = '' if stem in cfg.vectors else '  (not in `vector`: it will be scored as a design)'
        print(f'  {where} also references {stem}{flag}')
    # one note per library: a pool that holds two libraries can self-ligate either
    for bb in dict.fromkeys(lib.backbone for lib in cfg.libs if lib.backbone):
        bb_stem = os.path.basename(cfg.path(bb))[:-len('.fasta')]
        if bb_stem not in extra_stems:
            print(f'  note: {bb_stem}, the bare backbone, is not staged. Self-ligated backbone '
                  'is the failure that survives picking, and with no reference of its own its '
                  'reads attach to the nearest designed plasmid. Add it to stage.extra and to '
                  'vector.')
    if missing:
        print(f'MISSING ({len(missing)}): ' + ', '.join(missing[:10]))
    return df
