''' 
Module: fcs.py
Author: Marc Zepeda
Created: 2026-11-09
Description: Flow Cytometry Standard (FCS) files

Usage:
[NovoCyte .ncf file retrieval]
- ncf_samples(): retrieve sample metadata from a NovoCyte .ncf file as a dataframe
- ncf_events(): retrieve one sample's event matrix from a NovoCyte .ncf file as a dataframe

[FCS file generation]
- fcs_read(): read an FCS 3.0/3.1 list-mode file into an event dataframe
- fcs_write(): write an event dataframe to an FCS 3.1 file
- ncf_to_fcs(): convert every sample holding data in a NovoCyte .ncf file to FCS 3.1 files

[Fluorescence compensation]
- spillover(): retrieve the $SPILLOVER matrix from an event dataframe as a dataframe
- compensate(): apply a $SPILLOVER compensation matrix to an event dataframe

[Flow cytometry QC]
- fcs_summary(): summarize a set of FCS files into 1 row per file
- fcs_glitch(): flag the wells of a run whose FSC/SSC trigger glitched

[Flow cytometry x NGS]
- ngs_pair(): pair the wells of a flow run with the NGS samples taken from them

[Flow cytometry gate library]
- gate_dir(): directory the gate library is kept in
- gate_path(): the file a gate of this name is kept in
- gate_list(): the gates of the library, 1 row each
- gate_add(): put a gate into the library
- gate_rm(): take a gate out of the library
- gate_default(): the gate(s) a run opens on when it names no gate file
- gate_role(): put 1 gate of the library into the pair a run opens on, or take it out
- gate_load(): read gate(s) of the library into the list the viewer applies
- library_json(): the gate library as the viewer page reads it

[Flow cytometry viewer]
- viewer(): open the gating viewer on a sample, a plate, or a whole run
- viewer_manifest(): list the FCS files of a run as 1 row per sample
- viewer_gates(): read gate file(s) into the list of gates the viewer applies
- nct_gates(): list the gates a NovoExpress .nct template draws
- nct_to_gate(): turn a NovoExpress .nct template into 1 gate the viewer opens with
- viewer_shared(): the gates of a list that are spread over a run, not a named sample's own
- viewer_assign(): pick the gate every sample of a run opens with
- viewer_html(): path to the gating viewer page bundled with edms

[Flow cytometry plots]
- offset_summary(): draw a half-offset distribution of a flow channel beside its summary statistic,
                    that statistic as a % difference from reference sample(s), and any further
                    per-sample metric measured on the same samples

Notes:
A NovoCyte .ncf file is a SQLite database. Event data lives in SampleDataData as
float32 little-endian blobs stored column-major within each chunk, with the chunks
concatenated in [Order]. FCS requires the opposite layout (row-major, event-major),
so the matrix is transposed on write.

The NovoCyte database names detectors by laser and position (BL1, YL2) whereas the
NovoExpress FCS export names them by laser letter and emission wavelength (B530,
Y615). NCF_RENAME holds the two mappings confirmed against the NovoCyte 3000RYB
Operator's Guide (Table 20); the original name is kept in $PnS.
'''
# Import packages
import array
import base64
import datetime
import glob
import http.server as server
import json
import math
import os
import re
import socketserver
import sqlite3
import sys
import threading
import urllib.parse
import webbrowser
from importlib import resources
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import nrbf
from .. import config
from ..gen import io
from ..gen import plot as p
from ..gen import tidy

# Detector renaming: BL1 -> B530 (488 nm, 530/30; FITC/GFP),
#                    YL2 -> Y615 (561 nm, 615/20; PE-Texas Red/mCherry)
NCF_RENAME = {'BL1': 'B530', 'YL2': 'Y615'}

CHANNEL_RE = re.compile(r'^([A-Za-z]+\d+)(-[AHW])?$')
FCS_DELIMS = '/|\\!#%&*+:;?@^~'
MONTHS = 'JAN FEB MAR APR MAY JUN JUL AUG SEP OCT NOV DEC'.split()

# NovoCyte .ncf file retrieval
def ncf_samples(pt: str) -> pd.DataFrame:
    ''' 
    ncf_samples(): retrieve sample metadata from a NovoCyte .ncf file as a dataframe

    Parameters:
    pt (str): path to NovoCyte .ncf file

    Dependencies: sqlite3 & pandas
    '''
    if not os.path.isfile(pt):
        raise FileNotFoundError(f'No such .ncf file: {pt}')
    con = sqlite3.connect(f'file:{pt}?mode=ro', uri=True)
    try:
        rows = con.execute('''
            SELECT d.SD_ID, c.SC_ID, c.WellID, c.SampleName, d.Events,
                   d.AcquisitionTime, d.Duration, d.Volume, d.Operator,
                   c.ParameterNames
            FROM SampleData d
            JOIN SampleConfig c ON c.SC_ID = d.SC_ID
            ORDER BY d.SD_ID
        ''').fetchall()
    finally:
        con.close()
    cols = ['SD_ID', 'SC_ID', 'WellID', 'SampleName', 'Events', 'AcquisitionTime',
            'Duration', 'Volume', 'Operator', 'ParameterNames']
    df = pd.DataFrame(rows, columns=cols)
    # Trailing tab in ParameterNames yields a phantom channel if not stripped.
    df['Parameters'] = [(p or '').strip().split('\t') for p in df['ParameterNames']]
    df['PAR'] = [len(p) for p in df['Parameters']]
    return df.drop(columns=['ParameterNames'])

def ncf_events(pt: str, sd_id: int, parameters: list=None, rename: dict | bool = True) -> pd.DataFrame:
    ''' 
    ncf_events(): retrieve one sample's event matrix from a NovoCyte .ncf file as a dataframe

    Parameters:
    pt (str): path to NovoCyte .ncf file
    sd_id (int): SD_ID of the sample to retrieve
    parameters (list, optional): channel names in file order (Default: None; read from SampleConfig)
    rename (dict | bool, optional): detector renaming map, True for NCF_RENAME, or False for none (Default: True)

    Dependencies: array, sqlite3, sys, & pandas
    '''
    mapping = NCF_RENAME if rename is True else ({} if not rename else dict(rename))
    con = sqlite3.connect(f'file:{pt}?mode=ro', uri=True)
    try:
        if parameters is None:
            row = con.execute('''SELECT c.ParameterNames FROM SampleConfig c
                                 JOIN SampleData d ON d.SC_ID = c.SC_ID
                                 WHERE d.SD_ID = ?''', (sd_id,)).fetchone()
            if row is None:
                raise ValueError(f'SD_ID {sd_id} not found in {os.path.basename(pt)}')
            parameters = (row[0] or '').strip().split('\t')
        par = len(parameters)
        if par == 0 or parameters == ['']:
            raise ValueError(f'SD_ID {sd_id}: no parameter names')

        cols = [array.array('f') for _ in range(par)]
        for (blob,) in con.execute('''SELECT Data FROM SampleDataData
                                      WHERE SD_ID = ? ORDER BY [Order]''', (sd_id,)):
            chunk = array.array('f')
            chunk.frombytes(blob)
            if sys.byteorder != 'little':
                chunk.byteswap()
            if len(chunk) % par:
                raise ValueError(f'SD_ID {sd_id}: chunk of {len(chunk)} floats is '
                                 f'not a multiple of {par} parameters')
            n = len(chunk) // par
            for i in range(par): # Column-major within each chunk
                cols[i].extend(chunk[i * n:(i + 1) * n])
    finally:
        con.close()

    names = [_rename_channel(p, mapping) for p in parameters]
    df = pd.DataFrame({name: pd.Series(col, dtype='float32') for name, col in zip(names, cols)})
    df.attrs['originals'] = {new: old for new, old in zip(names, parameters) if new != old}
    return df

def _rename_channel(name: str, mapping: dict) -> str:
    ''' 
    _rename_channel(): apply a detector renaming map to one channel name

    Parameters:
    name (str): channel name (e.g., BL1-A)
    mapping (dict): detector renaming map (e.g., NCF_RENAME)

    Dependencies: re
    '''
    match = CHANNEL_RE.match(name)
    if match and match.group(1) in mapping:
        return mapping[match.group(1)] + (match.group(2) or '')
    return name

# FCS file generation
def fcs_read(file: str, channels: list=None) -> pd.DataFrame:
    ''' 
    fcs_read(): read an FCS 3.0/3.1 list-mode file into an event dataframe

    Parameters:
    file (str): input file path (.fcs)
    channels (list, optional): channel names to keep, in the order given (Default: None; all of them)

    Dependencies: array, os, sys, numpy, & pandas

    Note: the TEXT keywords land in df.attrs['keywords'] and the $PnS detector names, where the
          file carries them, in df.attrs['originals'] as fcs_write() expects them back.
    '''
    kv, data_start, data_end = _fcs_text(file)
    with open(file, 'rb') as handle:
        if kv.get('$MODE', 'L') != 'L':
            raise ValueError(f"{os.path.basename(file)}: $MODE {kv.get('$MODE')!r} is not list mode")

        par, tot = int(kv['$PAR']), int(kv['$TOT'])
        names = [kv.get(f'$P{i}N', f'P{i}') for i in range(1, par + 1)]
        dtype = _fcs_dtype(kv, par, os.path.basename(file))

        handle.seek(data_start)
        raw = handle.read(data_end - data_start + 1)

    want = tot * par * dtype.itemsize
    if len(raw) < want:
        raise ValueError(f'{os.path.basename(file)}: DATA holds {len(raw)} bytes, '
                         f'expected {want} for {tot} events x {par} parameters')
    events = np.frombuffer(raw[:want], dtype=dtype).reshape(tot, par)

    df = pd.DataFrame(events, columns=names, copy=True)
    df.attrs['keywords'] = kv
    df.attrs['originals'] = {names[i - 1]: kv[f'$P{i}S'] for i in range(1, par + 1)
                             if kv.get(f'$P{i}S') and kv[f'$P{i}S'] != names[i - 1]}
    if channels is not None:
        missing = [c for c in channels if c not in df.columns]
        if missing:
            raise ValueError(f'{os.path.basename(file)} has no channel(s) {missing}; '
                             f'it holds {list(df.columns)}')
        attrs = df.attrs
        df = df[list(channels)]
        df.attrs = attrs
    return df

def _fcs_text(file: str) -> tuple:
    '''
    _fcs_text(): read 1 FCS file's TEXT keywords, leaving its DATA segment on disk

    Parameters:
    file (str): input file path (.fcs)

    Dependencies: os

    Note: returns (keywords, DATA start, DATA end). Offsets past 8 digits are written as 0
          in HEADER, so those come from $BEGINDATA/$ENDDATA instead.
    '''
    with open(file, 'rb') as handle:
        header = handle.read(58)
        if not header.startswith(b'FCS3'):
            raise ValueError(f'{os.path.basename(file)} is not an FCS 3.x file')
        text_start, text_end, data_start, data_end = (int(header[i:i + 8]) for i in (10, 18, 26, 34))
        handle.seek(text_start)
        text = handle.read(text_end - text_start + 1).decode('latin1')

    delim = text[0]
    fields = text[1:].split(delim)
    kv = dict(zip(fields[0::2], fields[1::2]))
    if data_start == 0:
        data_start, data_end = int(kv['$BEGINDATA']), int(kv['$ENDDATA'])
    return kv, data_start, data_end

def _fcs_dtype(kv: dict, par: int, name: str) -> np.dtype:
    ''' 
    _fcs_dtype(): resolve the numpy dtype one FCS file's DATA segment is stored in

    Parameters:
    kv (dict): the file's TEXT keywords
    par (int): # of parameters
    name (str): file name, for error messages

    Dependencies: numpy

    Note: FCS allows a different $PnB per parameter, which numpy cannot read as one matrix;
          a file that uses it is refused rather than read wrongly.
    '''
    order = '<' if kv.get('$BYTEORD', '1,2,3,4').startswith('1') else '>'
    widths = {kv.get(f'$P{i}B') for i in range(1, par + 1)}
    if len(widths) != 1:
        raise ValueError(f'{name}: mixed $PnB widths {sorted(widths)} are not supported')
    bits = widths.pop()

    datatype = kv.get('$DATATYPE', 'F').upper()
    if datatype in ('F', 'D'):
        expected = {'F': '32', 'D': '64'}[datatype]
        if bits not in (expected, None):
            raise ValueError(f'{name}: $DATATYPE {datatype} with $PnB {bits}, expected {expected}')
        return np.dtype(order + ('f4' if datatype == 'F' else 'f8'))
    if datatype == 'I':
        if bits not in ('8', '16', '32', '64'):
            raise ValueError(f'{name}: $DATATYPE I with $PnB {bits} is not a whole number of bytes')
        return np.dtype(order + 'u' + str(int(bits) // 8))
    raise ValueError(f'{name}: $DATATYPE {datatype!r} is not supported (F, D & I are)')

def fcs_write(df: pd.DataFrame, file: str, keywords: dict=None, originals: dict=None):
    ''' 
    fcs_write(): write an event dataframe to an FCS 3.1 file

    Parameters:
    df (dataframe): events (rows) by channels (columns); every column must be numeric
    file (str): output file path (.fcs)
    keywords (dict, optional): extra FCS keywords, $-prefixed for standard ones (Default: None)
    originals (dict, optional): channel name -> original detector name, stored in $PnS (Default: None)

    Dependencies: array, math, os, sys, & pandas
    '''
    names = list(df.columns)
    par, tot = len(names), len(df)
    if par == 0 or tot == 0:
        raise ValueError('refusing to write an FCS file with no events or no channels')

    # Interleave columns into the row-major order FCS requires
    data = array.array('f', bytes(4 * tot * par))
    for i, name in enumerate(names):
        data[i::par] = array.array('f', df[name].to_numpy(dtype='float32'))
    if sys.byteorder != 'little':
        data.byteswap()
    raw = data.tobytes()

    kv = {'$BYTEORD': '1,2,3,4', '$DATATYPE': 'F', '$MODE': 'L',
          '$PAR': str(par), '$TOT': str(tot)}
    originals = originals or df.attrs.get('originals', {}) or {}
    for i, name in enumerate(names, start=1):
        col_max = float(df[name].max())
        kv[f'$P{i}N'] = str(name)
        kv[f'$P{i}B'] = '32'
        kv[f'$P{i}E'] = '0,0' # float data, no log amplification
        kv[f'$P{i}R'] = str(max(1, int(math.ceil(col_max)) if math.isfinite(col_max) else 1))
        if name in originals:
            kv[f'$P{i}S'] = str(originals[name])
    for key, value in (keywords or {}).items():
        if value not in (None, ''):
            kv[str(key)] = str(value)
    kv.setdefault('$FIL', os.path.basename(file))
    for key in ('$BEGINANALYSIS', '$ENDANALYSIS', '$BEGINSTEXT', '$ENDSTEXT', '$NEXTDATA'):
        kv.setdefault(key, '0')
    kv['$BEGINDATA'] = kv['$ENDDATA'] = '0'

    # Choose a delimiter that appears in no keyword or value
    joined = ''.join(kv.keys()) + ''.join(kv.values())
    delim = next((d for d in FCS_DELIMS if d not in joined), None)
    if delim is None:
        raise ValueError('no usable TEXT delimiter: every candidate occurs in the data')

    # $BEGINDATA/$ENDDATA sit inside TEXT but describe offsets that depend on
    # TEXT's own length, so iterate until the digit counts stop changing.
    header_len = 58
    for _ in range(8):
        text = delim + delim.join(f'{k}{delim}{v}' for k, v in kv.items()) + delim
        text_start, text_end = header_len, header_len + len(text) - 1
        data_start, data_end = text_end + 1, text_end + len(raw)
        if kv['$BEGINDATA'] == str(data_start) and kv['$ENDDATA'] == str(data_end):
            break
        kv['$BEGINDATA'], kv['$ENDDATA'] = str(data_start), str(data_end)
    else:
        raise RuntimeError('FCS TEXT segment offsets failed to converge')

    def offset(n: int) -> str: # Offsets past 8 digits are reported as 0 and read from TEXT
        return str(n).rjust(8) if len(str(n)) <= 8 else '       0'

    header = ('FCS3.1' + ' ' * 4 + offset(text_start) + offset(text_end) +
              offset(data_start) + offset(data_end) + offset(0) + offset(0)).encode('ascii')
    if len(header) != header_len:
        raise RuntimeError(f'FCS header is {len(header)} bytes, expected {header_len}')

    if os.path.dirname(file):
        os.makedirs(os.path.dirname(file), exist_ok=True)
    with open(file, 'wb') as handle:
        handle.write(header)
        handle.write(text.encode('ascii', 'replace'))
        handle.write(raw)

def ncf_to_fcs(pt: str, dir: str=None, rename: dict | list | bool = True, show: bool=True) -> pd.DataFrame:
    ''' 
    ncf_to_fcs(): convert every sample holding data in a NovoCyte .ncf file to FCS 3.1 files

    Parameters:
    pt (str): path to NovoCyte .ncf file
    dir (str, optional): output directory (Default: None; an 'fcs' directory beside the .ncf)
    rename (dict | list | bool, optional): detector renaming map, list of 'OLD=NEW' strings,
                                           True for NCF_RENAME, or False for none (Default: True)
    show (bool, optional): print a line per converted sample (Default: True)

    Dependencies: os, sqlite3, pandas, ncf_samples(), ncf_events(), & fcs_write()
    '''
    if isinstance(rename, (list, tuple)): # Parse 'OLD=NEW' strings from the CLI
        parsed = {}
        for pair in rename:
            for item in str(pair).split(','):
                if not item.strip():
                    continue
                if '=' not in item:
                    raise ValueError(f'Bad rename entry {item!r}; expected OLD=NEW')
                old, new = item.split('=', 1)
                parsed[old.strip()] = new.strip()
        rename = parsed

    samples = ncf_samples(pt)
    if samples.empty:
        raise ValueError(f'No samples with acquired data in {os.path.basename(pt)}')

    con = sqlite3.connect(f'file:{pt}?mode=ro', uri=True)
    try:
        row = con.execute("SELECT FldValue FROM ENotes WHERE FldName='SW Version'").fetchone()
        sw_version = row[0] if row else None
        skipped = con.execute('''SELECT c.WellID, c.SampleName FROM SampleConfig c
                                 LEFT JOIN SampleData d ON d.SC_ID = c.SC_ID
                                 WHERE d.SD_ID IS NULL ORDER BY c.SC_ID''').fetchall()
    finally:
        con.close()
    if show and skipped:
        print(f'{len(skipped)} configured well(s) without data, skipped: ' +
              ', '.join(f'{w}/{s}' for w, s in skipped))

    source = os.path.basename(pt)
    stem = os.path.splitext(source)[0]
    dir = dir or os.path.join(os.path.dirname(os.path.abspath(pt)), 'fcs')

    files = []
    for _, sample in samples.iterrows():
        df = ncf_events(pt, int(sample['SD_ID']), parameters=sample['Parameters'], rename=rename)
        declared = int(sample['Events'] or 0)
        if declared and len(df) != declared:
            raise ValueError(f"SD_ID {sample['SD_ID']}: reassembled {len(df)} events "
                             f'but the file declares {declared}')
        date, btim = _fcs_timestamp(sample['AcquisitionTime'])
        file = os.path.join(dir, f"{_slug(stem)}_{_slug(sample['WellID'])}_{_slug(sample['SampleName'])}.fcs")
        fcs_write(df, file, keywords={
            '$CYT': 'NovoCyte', '$SRC': sample['SampleName'], '$WELLID': sample['WellID'],
            '$OP': sample['Operator'], '$VOL': sample['Volume'], '$DATE': date, '$BTIM': btim,
            'NCF_SOURCE': source, 'NCF_SD_ID': sample['SD_ID'], 'NCF_SW_VERSION': sw_version,
            'CONVERTER': 'edms.bio.fcs.ncf_to_fcs()'})
        files.append({'SD_ID': sample['SD_ID'], 'WellID': sample['WellID'],
                      'SampleName': sample['SampleName'], 'Events': len(df),
                      'PAR': df.shape[1], 'Renamed': len(df.attrs.get('originals', {})),
                      'File': file})
        if show:
            renamed = len(df.attrs.get('originals', {}))
            print(f'  wrote {os.path.basename(file)}  {len(df)} events x {df.shape[1]} params' +
                  (f'  ({renamed} channel(s) renamed)' if renamed else ''))
    if show:
        print(f'{len(files)} file(s) written to {dir}')
    return pd.DataFrame(files)

def _fcs_timestamp(timestamp) -> tuple:
    ''' 
    _fcs_timestamp(): split a NovoCyte acquisition timestamp into FCS $DATE and $BTIM

    Parameters:
    timestamp: acquisition timestamp (e.g., '2026-07-12 10:29:04')

    Dependencies: re
    '''
    if not timestamp:
        return None, None
    match = re.match(r'(\d{4})-(\d{2})-(\d{2})[ T](\d{2}:\d{2}:\d{2})', str(timestamp))
    if not match:
        return None, None
    year, month, day, time = match.groups()
    return f'{day}-{MONTHS[int(month) - 1]}-{year}', time

def _slug(text) -> str:
    ''' 
    _slug(): reduce a sample or well name to a filename-safe token

    Parameters:
    text: name to reduce (e.g., '2,H1')

    Dependencies: re
    '''
    return re.sub(r'[^A-Za-z0-9._-]+', '_', str(text or '').strip()).strip('_') or 'sample'

# Fluorescence compensation
def spillover(df: pd.DataFrame | str, keyword: str=None) -> pd.DataFrame:
    '''
    spillover(): retrieve the $SPILLOVER matrix from an event dataframe as a dataframe

    Parameters:
    df (dataframe | str): event dataframe from io.read_fcs() (or file path to a .fcs file)
    keyword (str, optional): keyword holding the matrix (Default: None; $SPILLOVER, then
                             $COMP & SPILL, which older instruments write instead)

    Dependencies: numpy, pandas, & io

    Note: FCS3.1 3.3.3 writes the matrix as n, the n detector names, then the n x n values
          row-major. Rows are the fluorochromes & columns the detectors they spill into, so
          row i column j is the fraction of fluorochrome i that detector j reads. The returned
          dataframe is indexed & named by those detectors. An identity matrix means the
          instrument wrote the keyword without compensating anything.
    '''
    # Get dataframe from file path if needed
    if type(df) == str: df = io.read_fcs(pt=df)

    meta = {key.upper(): value for key, value in df.attrs.get('fcs', {}).items()}
    keywords = [keyword] if keyword else ['$SPILLOVER', '$COMP', 'SPILL', '$SPILL']
    raw = next((meta[key.upper()] for key in keywords if meta.get(key.upper())), None)
    if raw is None:
        raise ValueError(f"No spillover matrix in the FCS keywords; looked for {', '.join(keywords)}.")

    tokens = [token.strip() for token in raw.split(',')]
    try: n = int(tokens[0])
    except (ValueError, IndexError): raise ValueError(f"Malformed spillover matrix (no leading detector count): {raw[:80]}")
    if n <= 0: raise ValueError(f"Malformed spillover matrix (detector count {n}).")
    if len(tokens) != 1 + n + n * n:
        raise ValueError(f"Malformed spillover matrix: {n} detectors needs {1+n+n*n} comma separated "
                         f"fields, got {len(tokens)}.")

    detectors = tokens[1:1+n]
    try: values = np.array([float(token) for token in tokens[1+n:]], dtype=np.float64).reshape(n, n)
    except ValueError: raise ValueError(f"Malformed spillover matrix (non numeric coefficient): {raw[:80]}")
    return pd.DataFrame(values, index=detectors, columns=detectors)

def compensate(df: pd.DataFrame | str, matrix: pd.DataFrame=None, keyword: str=None,
               file: str=None) -> pd.DataFrame:
    '''
    compensate(): apply a $SPILLOVER compensation matrix to an event dataframe

    Parameters:
    df (dataframe | str): event dataframe from io.read_fcs() (or file path to a .fcs file)
    matrix (dataframe, optional): spillover matrix indexed & named by detector
                                  (Default: None; the file's own $SPILLOVER)
    keyword (str, optional): keyword holding the matrix when matrix is None (Default: None)
    file (str, optional): output file path

    Dependencies: numpy, pandas, io, spillover()

    Note: the detectors read S x the true signal, so compensating inverts S. Only the detectors
          the matrix names are touched; every other column (FSC, SSC, Time, the -H channels a
          matrix over -A channels leaves out) passes through, as do df.attrs. Compensated
          channels hold negative values, which a log axis cannot take; see offset_summary(floor).
    '''
    # Get dataframe from file path if needed
    if type(df) == str: df = io.read_fcs(pt=df)
    else: df = df.copy()

    if matrix is None: matrix = spillover(df, keyword=keyword)
    if list(matrix.index) != list(matrix.columns):
        raise ValueError('Spillover matrix rows & columns must name the same detectors in the same order.')

    detectors = [str(detector) for detector in matrix.columns]
    missing = [detector for detector in detectors if detector not in df.columns]
    if missing:
        raise KeyError(f"Spillover names detector(s) the dataframe does not hold: {', '.join(missing)}")

    values = matrix.to_numpy(dtype=np.float64)
    if np.allclose(values, np.eye(len(detectors))):
        print('Warning: the spillover matrix is the identity; the events are unchanged.')
        if file is not None: io.save(df, file)
        return df

    try: inverse = np.linalg.inv(values)
    except np.linalg.LinAlgError:
        raise ValueError('Spillover matrix is singular & cannot be inverted.')

    attrs = dict(df.attrs)
    df[detectors] = df[detectors].to_numpy(dtype=np.float64) @ inverse
    df.attrs = attrs
    df.attrs['fcs_compensated'] = detectors

    if file is not None: io.save(df, file)
    return df

# Flow cytometry QC
# Channel statistics fcs_summary() measures, as {suffix: function over 1 channel's events}
def _chan_gmfi(v: np.ndarray) -> float:
    pos = v[v > 0]
    return float(10 ** np.log10(pos).mean()) if pos.size else np.nan

def _chan_log_sd(v: np.ndarray) -> float:
    pos = v[v > 0]
    return float(np.log10(pos).std(ddof=1)) if pos.size > 1 else np.nan

CHAN_STATS = {'gMFI': _chan_gmfi,
              'median': lambda v: float(np.median(v)) if v.size else np.nan,
              'log SD': _chan_log_sd,
              '% nonpositive': lambda v: float(100 * (v <= 0).mean()) if v.size else np.nan}

# TEXT keywords fcs_summary() lifts into columns, as {column: keyword}
SUMMARY_KEYWORDS = {'WellID': '$WELLID', 'SampleName': '$SMNO', 'Source': '$SRC',
                    'Date': '$DATE', 'BTIM': '$BTIM', 'ETIM': '$ETIM', 'Volume': '$VOL'}

def fcs_summary(files, channels: list=None, stats: list=None, keywords: dict=None,
                show: bool=True) -> pd.DataFrame:
    ''' 
    fcs_summary(): summarize a set of FCS files into 1 row per file

    Parameters:
    files (str | list): directory holding .fcs files (searched recursively), glob pattern,
                        or list of file paths
    channels (list, optional): channels to measure (Default: None; every channel but Time)
    stats (list, optional): CHAN_STATS keys to measure per channel
                            (Default: None; all of them, i.e., gMFI, median, log SD & % nonpositive)
    keywords (dict, optional): further {column: TEXT keyword} to lift into columns, added to
                               SUMMARY_KEYWORDS (Default: None)
    show (bool, optional): print a line per file read (Default: True)

    Dependencies: glob, os, numpy, pandas, & fcs_read()

    Note: an FCS file exported from a gating program holds only the events inside the gate, so
          'Events' counts the gated population rather than everything the cytometer recorded.
    '''
    if isinstance(files, str):
        paths = (sorted(glob.glob(os.path.join(files, '**', '*.fcs'), recursive=True))
                 if os.path.isdir(files) else sorted(glob.glob(files)))
    else:
        paths = list(files)
    if not paths:
        raise ValueError(f'No FCS files found in {files!r}')

    stats = list(CHAN_STATS) if stats is None else list(stats)
    unknown = [s for s in stats if s not in CHAN_STATS]
    if unknown:
        raise ValueError(f'Unknown stat(s) {unknown}; CHAN_STATS holds {list(CHAN_STATS)}')
    lift = {**SUMMARY_KEYWORDS, **(keywords or {})}

    rows = []
    for path in paths:
        df = fcs_read(path)
        kv = df.attrs['keywords']
        cols = [c for c in df.columns if c != 'Time'] if channels is None else list(channels)
        missing = [c for c in cols if c not in df.columns]
        if missing:
            raise ValueError(f'{os.path.basename(path)} has no channel(s) {missing}')

        row = {'File': path, **{col: kv.get(key) for col, key in lift.items()},
               'Events': len(df)}
        for chan in cols:
            values = df[chan].to_numpy(dtype='float64')
            for stat in stats:
                row[f'{chan} {stat}'] = CHAN_STATS[stat](values)
        rows.append(row)
        if show:
            print(f'  read {os.path.basename(path)}  {len(df)} events x {len(cols)} channel(s)')

    out = pd.DataFrame(rows)
    if show:
        print(f'{len(out)} file(s) summarized')
    return out

def fcs_glitch(df: pd.DataFrame | str, scatter: str='FSC-A median', events: str='Events',
               volume: str='Volume', group: str | list=None, mad_k: float=5,
               events_frac: float=0.5, min_events: int=10, show: bool=True) -> pd.DataFrame:
    ''' 
    fcs_glitch(): flag the wells of a run whose FSC/SSC trigger glitched

    Parameters:
    df (dataframe | str): 1 row per well (or file path), as fcs_summary() returns
    scatter (str, optional): scatter channel statistic column (Default: 'FSC-A median')
    events (str, optional): event count column (Default: 'Events')
    volume (str, optional): acquired volume column, which turns the event count into a density
                            so that a well the cytometer stopped early is not read as an emptied
                            one (Default: 'Volume', as fcs_summary() lifts it from $VOL; a table
                            without it, or whose values are unusable, falls back to raw counts)
    group (str | list, optional): column(s) whose wells are judged against each other
                                  (Default: None; the whole table is 1 group)
    mad_k (float, optional): how many robust SDs above its group's scatter a well sits before it
                             counts as inflated (Default: 5)
    events_frac (float, optional): the fraction of its group's median a well must fall under to
                                   count as emptied, measured on cells per unit volume where the
                                   volume is known & on raw counts where it is not (Default: 0.5)
    min_events (int, optional): fewest events a well needs before its scatter statistic means
                                anything; under it the well is judged pd.NA (Default: 10)
    show (bool, optional): print the flagged & unjudged wells (Default: True)

    Dependencies: numpy, pandas, & io

    Note: when the trigger glitches, every event records a huge scatter pulse, so a scatter gate
          still admits some of them while a doublet gate throws out nearly everything, and the few
          events that survive are coincidences that read about twice as bright. The two halves of
          that signature are what this flags, and it asks for both: a well of genuinely larger
          cells keeps its event count, and a well that was simply seeded thin keeps its scatter.
          A well that is empty for any other reason is therefore not flagged; check 'Events' for
          those. The thresholds are read off each group rather than set in instrument units, so
          every group needs enough good wells to speak for it.

          The emptied half is measured on cells per unit volume, not on the raw count, because a
          run the cytometer cut short records few events while losing no cells at all: it draws
          less sample, and its density is its group's. Counting such a well as emptied put it on
          the bubble gate, where a well of ordinary cells collapses to nothing. Where no volume
          is known the raw count is used, which is the older reading.

          'Verdict' reads 'glitch', 'clean', or 'too few events' for a well under min_events,
          whose scatter statistic rests on too few events to read either way. Only the first is
          a diagnosis, but neither of the other two is usable, so keep what the run can stand
          behind: df[df['Verdict'] == 'clean'].
    '''
    df = io.get(pt=df) if isinstance(df, str) else df.copy()
    for col in (scatter, events):
        if col not in df.columns:
            raise ValueError(f'No {col!r} column; the table holds {list(df.columns)}')

    keys = [group] if isinstance(group, str) else list(group or [])
    parts = ([part for _, part in df.groupby(keys, observed=True, dropna=False)] if keys
             else [df])

    vols = pd.to_numeric(df[volume], errors='coerce') if volume in df.columns else None
    if vols is not None and not (vols > 0).any():
        vols = None # a column of blanks or zeroes says nothing about how much was drawn

    df['Scatter z'] = np.nan
    df['Events ratio'] = np.nan
    df['Density ratio'] = np.nan
    for part in parts:
        logs = np.log10(part[scatter].where(part[scatter] > 0))
        centre = logs.median()
        scale = 1.4826 * (logs - centre).abs().median() # MAD, to a normal SD
        df.loc[part.index, 'Scatter z'] = (logs - centre) / scale if scale > 0 else 0.0
        median_events = part[events].median()
        df.loc[part.index, 'Events ratio'] = (part[events] / median_events
                                              if median_events > 0 else np.nan)
        if vols is not None: # cells per unit volume, which a short run keeps & a lost well does not
            density = part[events] / vols.loc[part.index].where(vols.loc[part.index] > 0)
            middle = density.median()
            df.loc[part.index, 'Density ratio'] = density / middle if middle > 0 else np.nan

    emptied = df['Density ratio'].where(df['Density ratio'].notna(), df['Events ratio'])
    glitched = (df['Scatter z'] > mad_k) & (emptied < events_frac)
    df['Verdict'] = np.where(df[events] < min_events, 'too few events',
                             np.where(glitched, 'glitch', 'clean'))

    if show:
        def name(row):
            return row.get('WellID') or row.get('SampleName') or row.get('File')
        flagged = df[df['Verdict'] == 'glitch']
        basis = 'cells per unit volume' if vols is not None else 'raw event counts'
        print(f'{len(flagged)} of {len(df)} well(s) flagged as an FSC/SSC trigger glitch '
              f'({basis})')
        for _, row in flagged.iterrows():
            share = row['Density ratio'] if pd.notna(row['Density ratio']) else row['Events ratio']
            print(f"  {name(row)}: scatter z = {row['Scatter z']:.1f}, "
                  f"{100 * share:.1f}% of its group's density")
        unjudged = df[df['Verdict'] == 'too few events']
        if len(unjudged):
            print(f'{len(unjudged)} well(s) under {min_events} events, too few to judge either way')
            for _, row in unjudged.iterrows():
                print(f"  {name(row)}: {int(row[events])} event(s)")
    return df

# Flow cytometry x NGS
def _ngs_id_of(sample: str, ngs_ids: list) -> str | None:
    '''Return the NGS ID an NGS sample name was built from, or None where none fits.'''
    hits = [id for id in ngs_ids
            if sample == id or (sample.startswith(id) and not sample[len(id)].isalnum())]
    return max(hits, key=len) if hits else None

def ngs_pair(df: pd.DataFrame | str, df_samples: pd.DataFrame | str, keys: list | str,
             df_ngs: pd.DataFrame | str=None, sample_col: str='Sample', sep: str='-',
             ngs_id_col: str='NGS ID', ngs_sample_col: str='fastq_file', cols: list | str=None,
             sheet_name: str='Samples', show: bool=True) -> pd.DataFrame:
    '''
    ngs_pair(): pair the wells of a flow run with the NGS samples taken from them

    Parameters:
    df (dataframe | str): 1 row per well (or file path), as a NovoExpress statistics export holds it
    df_samples (dataframe | str): NGS samples dataframe (or file path), as ngs.pcrs() consumes it:
                                  1 row per NGS sample, holding ngs_id_col & every keys column
    keys (list | str): df_samples column(s) that sample_col spells out, in the order it spells them
                       (i.e., ['Cell Line Abbreviation','Virus, uL','Replicate'] for 'MTP-2.5-1')
    df_ngs (dataframe | str, optional): 1 row per NGS sample (or file path), as
                                        fastq.signatures_per_sample() returns; merged on ngs_id_col
                                        (Default: None => the NGS ID alone is carried onto the well)
    sample_col (str, optional): well name column in df (Default: 'Sample')
    sep (str, optional): what separates the keys inside a well name (Default: '-')
    ngs_id_col (str, optional): NGS ID column name in df_samples (Default: 'NGS ID')
    ngs_sample_col (str, optional): sample name column in df_ngs, which holds the NGS ID followed by
                                    whatever the sequencer added (Default: 'fastq_file')
    cols (list | str, optional): further df_samples column(s) carried onto the well, i.e. 'Locus'
                                 (Default: None => ngs_id_col alone)
    sheet_name (str, optional): tab holding the NGS samples for an .xlsx df_samples (Default: 'Samples')
    show (bool, optional): print what paired & what did not (Default: True)

    Returns df with the keys parsed out of sample_col, ngs_id_col & cols from df_samples, and the
    df_ngs columns where one was given. A well with no NGS sample keeps pd.NA in all of them.

    Dependencies: pandas & io

    Note: the well name is split from the right, so only the first key may hold sep itself. A name
          that does not split into len(keys) fields, which is what a gates or control row looks
          like, pairs with nothing rather than raising.

    Note: the NGS sample name is matched to the NGS ID it starts with (the longest, where a run
          holds an ID that is the start of another), so 'MUZ383-2001_S82_L001_R1_001.fastq' reaches
          'MUZ383-2001'. Both tables must hold at most 1 row per NGS sample; 2 rows under 1 ID
          raise rather than multiplying the wells.
    '''
    df = io.get(pt=df) if isinstance(df, str) else df.copy()
    df.columns = [str(col).lstrip('﻿') for col in df.columns] # NovoExpress writes a BOM

    df_samples = io.get(pt=df_samples) if isinstance(df_samples, str) else df_samples
    if isinstance(df_samples, dict): # .xlsx holds 1 dataframe per tab
        if sheet_name not in df_samples:
            raise ValueError(f'No {sheet_name!r} tab; the file holds {list(df_samples)}')
        df_samples = df_samples[sheet_name]
    df_samples = df_samples.copy()

    keys = [keys] if isinstance(keys, str) else list(keys)
    cols = [] if cols is None else ([cols] if isinstance(cols, str) else list(cols))
    cols = [col for col in dict.fromkeys([ngs_id_col] + cols) if col not in keys]
    if sample_col not in df.columns:
        raise ValueError(f'No {sample_col!r} column; the wells hold {list(df.columns)}')
    missing = [col for col in keys + cols if col not in df_samples.columns]
    if missing:
        raise ValueError(f'No {missing} column(s); the NGS samples hold {list(df_samples.columns)}')
    shared = df_samples.duplicated(subset=keys, keep=False)
    if shared.any():
        raise ValueError(f'{int(shared.sum())} NGS sample(s) share the same {keys}, so a well '
                         f'cannot be paired with 1 of them: '
                         f'{df_samples.loc[shared, keys + [ngs_id_col]].to_dict("records")}')

    # The well name spells out the keys, so read them back out of it
    parts = df[sample_col].astype(str).str.rsplit(sep, n=len(keys) - 1, expand=True)
    for i, key in enumerate(keys):
        values = parts[i] if i in parts.columns else pd.Series(pd.NA, index=df.index)
        df[key] = (pd.to_numeric(values, errors='coerce')
                   if pd.api.types.is_numeric_dtype(df_samples[key]) else values)

    df = df.merge(df_samples[keys + cols].copy(), on=keys, how='left')

    if df_ngs is not None:
        df_ngs = io.get(pt=df_ngs) if isinstance(df_ngs, str) else df_ngs.copy()
        if ngs_sample_col not in df_ngs.columns:
            raise ValueError(f'No {ngs_sample_col!r} column; the NGS samples hold {list(df_ngs.columns)}')
        ngs_ids = [str(id) for id in df_samples[ngs_id_col].dropna().unique()]
        df_ngs[ngs_id_col] = [_ngs_id_of(str(sample), ngs_ids) for sample in df_ngs[ngs_sample_col]]
        stray = df_ngs[df_ngs[ngs_id_col].isna()][ngs_sample_col].tolist()
        df_ngs = df_ngs.dropna(subset=[ngs_id_col])
        shared = df_ngs.duplicated(subset=[ngs_id_col], keep=False)
        if shared.any():
            raise ValueError(f'{int(shared.sum())} row(s) of df_ngs share an {ngs_id_col}, so a '
                             f'well cannot be paired with 1 of them: '
                             f'{sorted(set(df_ngs.loc[shared, ngs_id_col]))}')
        df = df.merge(df_ngs, on=ngs_id_col, how='left')
        if show and stray:
            print(f'{len(stray)} NGS sample(s) match no {ngs_id_col} & are left out: {stray}')

    if show:
        paired = df[ngs_id_col].notna()
        print(f'{int(paired.sum())} of {len(df)} well(s) paired with an NGS sample')
        lonely = df.loc[~paired, sample_col].tolist()
        if lonely:
            print(f'{len(lonely)} well(s) with no NGS sample: {lonely}')
        unused = sorted(set(df_samples[ngs_id_col].dropna().astype(str))
                        - set(df.loc[paired, ngs_id_col].astype(str)))
        if unused:
            print(f'{len(unused)} NGS sample(s) with no well: {unused}')
    return df

# Flow cytometry viewer
# How a list of gates is spread over the samples of a run
GATE_MAPPINGS = ('normal_bubble', 'per_specimen', 'per_sample')

# How a NovoExpress plot axis is scaled, by NovoCyte.ExpClass.Transform
NCT_TRANSFORMS = {1: 'linear', 2: 'log', 3: 'logicle'}

# Which of the viewer's 2 readout thresholds a .nct marker feeds, by what the marker is named
NCT_MARKERS = {'b530': ('EGFP', 'GFP', 'FITC', 'AF488', 'Alexa Fluor 488'),
               'y615': ('mCherry', 'RFP', 'DsRed', 'PE-Texas Red', 'PE')}

def nct_gates(file: str, show: bool=True) -> pd.DataFrame:
    '''
    nct_gates(): list the gates a NovoExpress .nct template draws

    Parameters:
    file (str): input file path (.nct)
    show (bool, optional): print 1 line per gate (Default: True)

    Dependencies: os, pandas, & nrbf

    Note: 1 row per gate, in the order the template holds them, with the plot it is drawn on:
          Name & Label as NovoExpress shows them ('APC- (Singlet)' drawn on plot 'P3'), Parent
          the population it cuts, X & Y the channels of its plot as NovoExpress names them
          (BL1-A, RL1-H), Dye the stain each of those carries, Scale their transforms, and
          Points the polygon's vertices in channel units (a marker gets Range instead).
    '''
    stream = nrbf.read(file)
    objs = stream.objects
    dyes = {}
    for obj in objs.values():
        if isinstance(obj, dict) and obj.get('__class__') == 'NovoCyte.ExpClass.FLChannel':
            cid = nrbf.resolve(obj['members']['_id'], objs, depth=3)
            dye = nrbf.resolve(obj['members']['_dye'], objs)
            if dye and isinstance(cid, dict):
                dyes.setdefault(cid.get('value__'), dye)

    rows = []
    for oid, obj in objs.items():
        if not (isinstance(obj, dict) and obj.get('__class__') == 'NovoCyte.ExpClass.Gate'):
            continue
        gate = obj['members']
        draw_ref = gate.get('_drawObject')
        if not (isinstance(draw_ref, dict) and '__ref__' in draw_ref):
            continue                                        # the root 'All' population draws nothing
        draw = objs[draw_ref['__ref__']]
        shape = draw['__class__'].rsplit('.', 1)[-1]
        members = draw['members']
        plot = objs[members['DrawObject+_plot']['__ref__']]['members']
        parent = plot.get('_gate')
        x, y = (_nct_axis(objs, plot[side], dyes) for side in ('_axisX', '_axisY'))
        row = {'Name': nrbf.resolve(gate['_name'], objs),
               'Label': nrbf.resolve(members['DrawObject+name'], objs), 'Shape': shape,
               'Parent': (nrbf.resolve(objs[parent['__ref__']]['members']['_name'], objs)
                          if isinstance(parent, dict) and '__ref__' in parent else None),
               'X': x['param'], 'Y': y['param'], 'X dye': x['dye'], 'Y dye': y['dye'],
               'X scale': x['scale'], 'Y scale': y['scale'],
               'Points': _nct_points(objs, members.get('_pointArray')), 'Range': None, 'id': oid}
        if row['Points'] is None and 'DrawLine+_startDataPoint' in members:
            start = nrbf.resolve(members['DrawLine+_startDataPoint'], objs, depth=3)
            end = nrbf.resolve(members['DrawLine+_endDataPoint'], objs, depth=3)
            if isinstance(start, dict) and isinstance(end, dict):
                row['Range'] = [start.get('x'), end.get('x')]
        rows.append(row)

    out = pd.DataFrame(rows, columns=['Name', 'Label', 'Shape', 'Parent', 'X', 'Y', 'X dye',
                                      'Y dye', 'X scale', 'Y scale', 'Points', 'Range', 'id'])
    if show:
        print(f'{len(out)} gate(s) in {os.path.basename(file)}')
        for _, row in out.iterrows():
            drawn = (f'{len(row["Points"])} point(s)' if row['Points']
                     else f'{row["Range"][0]:,.0f} and up' if row['Range'] else row['Shape'])
            print(f'  {row["Name"]} [{row["Label"]}] of {row["Parent"]}: '
                  f'{row["X"]} x {row["Y"]} ({row["X scale"]}, {row["Y scale"]}), {drawn}')
    return out

def _nct_axis(objs: dict, ref, dyes: dict) -> dict:
    '''
    _nct_axis(): the channel, stain and scale of 1 NovoExpress plot axis

    Parameters:
    objs (dict): the template's object table
    ref: the NovoCyte.ExpClass.PlotAxis reference to read
    dyes (dict): {FLChannelID: stain} the template was set up with

    Dependencies: nrbf
    '''
    if not (isinstance(ref, dict) and '__ref__' in ref):
        return {'param': None, 'dye': None, 'scale': None}
    axis = objs[ref['__ref__']]['members']
    par = axis.get('_parameter')
    if not (isinstance(par, dict) and '__ref__' in par):
        return {'param': None, 'dye': None, 'scale': None}
    par = objs[par['__ref__']]['members']
    cid = nrbf.resolve(par['_flChannelID'], objs, depth=3)
    transform = nrbf.resolve(axis['_transform'], objs, depth=3)
    return {'param': nrbf.resolve(par['_name'], objs),
            'dye': dyes.get(cid.get('value__') if isinstance(cid, dict) else None),
            'scale': NCT_TRANSFORMS.get(transform.get('value__') if isinstance(transform, dict)
                                        else None)}

def _nct_points(objs: dict, ref) -> list:
    '''
    _nct_points(): the vertices of 1 NovoExpress polygon, in channel units

    Parameters:
    objs (dict): the template's object table
    ref: the List<PointF> reference to read

    Dependencies: nrbf
    '''
    if not (isinstance(ref, dict) and '__ref__' in ref):
        return None
    held = objs[ref['__ref__']]['members']
    items = nrbf.resolve(held['_items'], objs, depth=4)[:held['_size']]
    return [[p['x'], p['y']] for p in items if isinstance(p, dict) and 'x' in p]

def nct_to_gate(file: str, sample: str, name: str=None) -> dict:
    '''
    nct_to_gate(): turn a NovoExpress .nct template into 1 gate the viewer opens with

    Parameters:
    file (str): input file path (.nct)
    sample (str): path to 1 .fcs file of the run, whose $PnS stains say which detector
                  each of the template's channels is
    name (str, optional): what to call the gate (Default: None; the template's file name)

    Dependencies: os, & nrbf

    Note: the viewer draws 3 gates, so this takes the template's polygons labelled P1, P2 and
          P3 - NovoExpress's own plot names - and, where the template has them, the markers
          named for a stain in NCT_MARKERS as the 2 readout thresholds. Short of those labels
          it walks the hierarchy instead, taking the first polygon of the root population and
          the first polygon of each one after it.
    '''
    gates = nct_gates(file, show=False)
    drawn = gates[gates['Points'].apply(lambda pts: bool(pts) and len(pts) >= 3)]
    picked = {}
    for key in ('P1', 'P2', 'P3'):
        match = drawn[drawn['Label'] == key]
        if len(match):
            picked[key] = match.iloc[0]
    if len(picked) < 3:                                     # no P1/P2/P3 labels: walk the hierarchy
        picked, parent = {}, None
        for key in ('P1', 'P2', 'P3'):
            match = drawn[drawn['Parent'] == parent] if parent else drawn[drawn['Parent'].isin(
                [None, 'All'] + [n for n in drawn['Name'] if n not in set(drawn['Parent'])])]
            if not len(match):
                break
            picked[key] = match.iloc[0]
            parent = match.iloc[0]['Name']
    if len(picked) < 3:
        raise ValueError(f'{os.path.basename(file)} holds {len(drawn)} polygon gate(s); '
                         f'the viewer needs 3 (P1, P2 and P3)')

    kv, _, _ = _fcs_text(sample)
    par = int(kv['$PAR'])
    names = [kv.get(f'$P{i}N', f'P{i}') for i in range(1, par + 1)]
    stains = [kv.get(f'$P{i}S') for i in range(1, par + 1)]
    channel = lambda row, side: _nct_channel(row[f'{side} dye'], row[side], names, stains,
                                             os.path.basename(file), os.path.basename(sample))

    p1, p2, p3 = picked['P1'], picked['P2'], picked['P3']
    out = {'description': f'Gates read from {os.path.basename(file)}',
           'name': name or os.path.splitext(os.path.basename(file))[0],
           'channels': {'time': 'Time', 'fsc_a': channel(p1, 'X'), 'ssc_a': channel(p1, 'Y'),
                        'fsc_h': channel(p2, 'Y'), 'apc_h': channel(p3, 'Y')},
           'axis_log10_min': 1.5,
           'P1': {'x': 'fsc_a', 'y': 'ssc_a', 'pts': p1['Points']},
           'P2': {'x': 'fsc_a', 'y': 'fsc_h', 'pts': p2['Points']},
           'P3': {'x': 'fsc_a', 'y': 'apc_h', 'y_log': True, 'pts': p3['Points']},
           'thresholds_raw': {},
           'nct': {'gates': {k: f"{v['Name']} [{v['Label']}]" for k, v in picked.items()},
                   'scales': {k: [v['X scale'], v['Y scale']] for k, v in picked.items()}}}
    markers = gates[gates['Range'].notna()]
    for key, words in NCT_MARKERS.items():
        for _, row in markers.iterrows():
            if any(word.lower() in str(row['Name']).lower() for word in words):
                out['channels'][key] = channel(row, 'X')
                out['thresholds_raw'][key] = row['Range'][0]
                break
    for key in ('fsc_a', 'ssc_a', 'fsc_h', 'apc_h'):
        if not out['channels'][key]:
            raise ValueError(f'{os.path.basename(file)}: no channel of '
                             f'{os.path.basename(sample)} carries the stain the {key} axis '
                             f'of its gates is drawn on')
    return out

def _nct_channel(dye: str, param: str, names: list, stains: list, template: str,
                 sample: str) -> str:
    '''
    _nct_channel(): the FCS channel 1 NovoExpress plot axis measures

    Parameters:
    dye (str): the stain the template's channel carries ('APC', 'FSC')
    param (str): the template's own name for it ('RL1-H', 'FSC-A')
    names (list): the sample's $PnN channel names, in order
    stains (list): the sample's $PnS stain names, in the same order
    template (str): the template's file name, for the error message
    sample (str): the sample's file name, for the error message

    Dependencies: none

    Note: NovoExpress names a detector by laser and position (RL1-H) while its FCS export names
          it by laser and emission wavelength (R660-H), so the two meet at the stain: the
          template says RL1 carries APC and the sample's $PnS says R660-H is the APC one.
    '''
    if not param:
        return None
    suffix = '-' + param.rsplit('-', 1)[-1] if '-' in param else ''
    if dye in ('FSC', 'SSC'):
        return dye + suffix if dye + suffix in names else None
    if not dye:
        return param if param in names else None
    want = (dye + suffix).lower()
    for name, stain in zip(names, stains):
        if stain and stain.lower() == want:
            return name
    raise ValueError(f'{template} draws on {param} ({dye}) but no channel of {sample} is '
                     f'stained {dye + suffix!r}; it has '
                     f'{[s for s in stains if s] or "no $PnS stain names"}')

# Gate library: the gates kept on this machine, so a run opens on them without naming files
GATE_DEFAULT_ID = 'fcs_gates_default' # name(s) of the gate(s) a run opens on, in mapping order
GATE_MAPPING_ID = 'fcs_gates_mapping' # how viewer() spreads those gates over the run

def gate_dir() -> str:
    '''
    gate_dir(): directory the gate library is kept in, made if it is not there yet

    Dependencies: os & config

    Note: the library sits beside the configuration file, so it stays on this machine & every
          edms run on it reads the same gates.
    '''
    path = os.path.join(os.path.dirname(config.CONFIG_FILE), 'gates')
    os.makedirs(path, exist_ok=True)
    return path

def gate_path(name: str) -> str:
    '''
    gate_path(): the file a gate of this name is kept in

    Parameters:
    name (str): gate name

    Dependencies: os, _slug(), & gate_dir()
    '''
    return os.path.join(gate_dir(), f'{_slug(name)}.json')

def gate_list(show: bool=True) -> pd.DataFrame:
    '''
    gate_list(): the gates of the library, 1 row each

    Parameters:
    show (bool, optional): print the library (Default: True)

    Dependencies: glob, json, os, pandas, gate_dir(), & gate_default()

    Note: 'Role' says what a gate opens on when a run names no gate file: 'normal' goes to the
          clean wells & 'bubble' to the wells fcs_glitch() flags, which is the pair
          'normal_bubble' needs. A gate with no role is there to be picked by hand.
    '''
    names, _ = gate_default(show=False)
    rows = []
    for file in sorted(glob.glob(os.path.join(gate_dir(), '*.json'))):
        try:
            with open(file) as handle:
                gate = json.load(handle)
        except ValueError:
            continue
        if not isinstance(gate, dict):
            continue
        name = gate.get('name') or os.path.splitext(os.path.basename(file))[0]
        role = ''
        if name in names: # the slot a gate sits in is its role; a None slot holds its place
            role = ('normal', 'bubble')[names.index(name)] if names.index(name) < 2 else 'extra'
        rows.append({'Name': name, 'Role': role,
                     'Description': gate.get('description', ''), 'File': file})
    out = pd.DataFrame(rows, columns=['Name', 'Role', 'Description', 'File'])
    if show:
        if not len(out):
            print(f'No gates in {gate_dir()}')
        else:
            print(f'{len(out)} gate(s) in {gate_dir()}')
            for _, row in out.iterrows():
                tag = f" [{row['Role']}]" if row['Role'] else ''
                print(f"  {row['Name']}{tag}")
    return out

def gate_add(gate: str | dict, name: str=None, role: str=None, sample: str=None,
             show: bool=True) -> str:
    '''
    gate_add(): put a gate into the library

    Parameters:
    gate (str | dict): gate .json file, as the viewer saves them, a NovoExpress .nct template,
                       or the gate itself
    name (str, optional): name to keep it under (Default: None; the gate's own 'name', else the
                          file's stem)
    role (str, optional): 'normal' (the clean wells) or 'bubble' (the wells fcs_glitch() flags),
                          which makes this gate 1 of the pair a run opens on
                          (Default: None; the library keeps it without a role)
    sample (str, optional): path to 1 .fcs file, which a .nct needs to say which detector each
                            of its channels is (Default: None)
    show (bool, optional): print what was written (Default: True)

    Dependencies: json, os, viewer_gates(), gate_path(), & gate_default()

    Note: a gate of a named sample's own is kept as a plain gate: the library is what a run
          opens on, so 'specimen' & 'sample' are dropped on the way in.
    '''
    if isinstance(gate, dict):
        loaded = [dict(gate)]
    else:
        loaded = viewer_gates(gate, sample=sample)
    if not loaded:
        raise ValueError(f'No gate to add from {gate!r}')
    if len(loaded) > 1 and name:
        raise ValueError(f'{os.path.basename(str(gate))} holds {len(loaded)} gates, so they '
                         f'keep their own names; drop -n')

    written = []
    for one in loaded:
        one = {k: v for k, v in one.items() if k not in ('file', 'specimen', 'sample')}
        one['name'] = name or one.get('name') or 'gate'
        path = gate_path(one['name'])
        with open(path, 'w') as handle:
            json.dump(one, handle, indent=1)
        written.append(one['name'])
        if show:
            print(f"Added {one['name']!r} to {path}")
    if role:
        gate_role(written[0], role, show=show)
    return gate_path(written[0])

def gate_rm(name: str, show: bool=True):
    '''
    gate_rm(): take a gate out of the library

    Parameters:
    name (str): gate name
    show (bool, optional): print what was removed (Default: True)

    Dependencies: os, gate_path(), gate_list(), config, & gate_default()
    '''
    found = gate_list(show=False)
    match = found[found['Name'] == name]
    path = match['File'].iloc[0] if len(match) else gate_path(name)
    if not os.path.isfile(path):
        raise FileNotFoundError(f'No gate named {name!r} in {gate_dir()}')
    os.remove(path)
    names, _ = gate_default(show=False)
    if name in names: # a gate a run opens on cannot stay in the default once it is gone
        names[names.index(name)] = None # a hole, so no later gate slides into its role
        while names and names[-1] is None:
            names.pop()
        config.set_info(GATE_DEFAULT_ID, names)
    if show:
        print(f'Removed {name!r} from {path}')

def gate_default(names: list | str=None, mapping: str=None, show: bool=True) -> tuple:
    '''
    gate_default(): the gate(s) a run opens on when it names no gate file

    Parameters:
    names (list | str, optional): gate name(s), in mapping order: the 1st goes to the clean
                                  wells & the 2nd to the wells fcs_glitch() flags
                                  (Default: None; read the default instead of setting it, where
                                  an empty list clears it)
    mapping (str, optional): how to spread them, 1 of GATE_MAPPINGS
                             (Default: None; leave it as it is)
    show (bool, optional): print the default (Default: True)

    Dependencies: config, gate_list(), & GATE_MAPPINGS

    Note: 1 name opens every sample on that gate. 2 names are the pair 'normal_bubble' splits
          the run between, which is what a run of mixed wells wants.
    '''
    if names is not None:
        names = [names] if isinstance(names, str) else list(names)
        known = set(gate_list(show=False)['Name'])
        missing = [x for x in names if x is not None and x not in known]
        if missing:
            raise ValueError(f'No gate named {missing[0]!r} in {gate_dir()}; '
                             f'add it first with gate_add()')
        while names and names[-1] is None:
            names.pop()
        config.set_info(GATE_DEFAULT_ID, names)
    if mapping is not None:
        if mapping not in GATE_MAPPINGS:
            raise ValueError(f'Unknown gate mapping {mapping!r}; pick one of {list(GATE_MAPPINGS)}')
        config.set_info(GATE_MAPPING_ID, mapping)

    stored = config.load_config()
    out = list(stored.get(GATE_DEFAULT_ID) or [])
    how = stored.get(GATE_MAPPING_ID) or 'normal_bubble'
    if show:
        said = ', '.join('(no gate)' if x is None else repr(x) for x in out)
        if not out:
            print('No default gate; a run with no -g auto-fits every sample')
        elif None in out:
            print(f'Default gates: {said} spread by {how!r}; the empty slot leaves a run with '
                  f'no -g auto-fitting every sample until it is filled')
        elif len(out) == 1:
            print(f'Default gate: {out[0]!r} on every sample')
        else:
            print(f'Default gates: {said} spread by {how!r}')
    return out, how

def gate_role(name: str, role: str=None, show: bool=True) -> list:
    '''
    gate_role(): put 1 gate of the library into the pair a run opens on, or take it out

    Parameters:
    name (str): gate name
    role (str, optional): 'normal' (the clean wells), 'bubble' (the wells fcs_glitch() flags),
                          or '' / None to take it out of the default
    show (bool, optional): print the default (Default: True)

    Dependencies: gate_default()

    Note: this is the 1-gate way to say what gate_default() says as a whole list, so the viewer
          page can set a role from its picker without sending the rest of the library back.
    '''
    names, _ = gate_default(show=False)
    names = [None if x == name else x for x in names] # out of whatever slot it held
    slot = {'normal': 0, 'bubble': 1}.get((role or '').lower())
    if role and slot is None:
        raise ValueError(f"Unknown role {role!r}; pick 'normal', 'bubble', or none")
    if slot is not None:
        while len(names) <= slot: # the slots below stay empty rather than taking this gate
            names.append(None)
        names[slot] = name
    return gate_default(names, show=show)[0]

def gate_load(names: list | str=None, show: bool=False) -> list:
    '''
    gate_load(): read gate(s) of the library into the list the viewer applies

    Parameters:
    names (list | str, optional): gate name(s) (Default: None; the default a run opens on)
    show (bool, optional): print what was read (Default: False)

    Dependencies: gate_list(), gate_default(), & viewer_gates()
    '''
    if names is None:
        names, _ = gate_default(show=False)
    names = [names] if isinstance(names, str) else list(names or [])
    if not names:
        return []
    holes = [i for i, x in enumerate(names) if x is None]
    if holes:
        slot = ('the clean wells', 'the bubble wells')[holes[0]] if holes[0] < 2 \
            else f'slot {holes[0] + 1}'
        raise ValueError(f'The default has no gate for {slot}; set one with gate_role(), '
                         f"or 'edms fcs gate default -n ...'")
    found = gate_list(show=False)
    paths = []
    for name in names:
        match = found[found['Name'] == name]
        if not len(match):
            raise ValueError(f'No gate named {name!r} in {gate_dir()}')
        paths.append(match['File'].iloc[0])
    out = viewer_gates(paths)
    if show:
        print(f"Read {len(out)} gate(s) from the library: {', '.join(names)}")
    return out

def library_json() -> dict:
    '''
    library_json(): the gate library as the viewer page reads it

    Dependencies: json, os, gate_list(), & gate_default()

    Note: every gate is sent whole, so the page can put one straight into its picker without
          asking the server for it again.
    '''
    names, how = gate_default(show=False)
    out = []
    for _, row in gate_list(show=False).iterrows():
        try:
            with open(row['File']) as handle:
                gate = json.load(handle)
        except (OSError, ValueError):
            continue
        gate['name'] = row['Name']
        out.append({'name': row['Name'], 'role': row['Role'],
                    'description': row['Description'], 'gate': gate})
    return {'gates': out, 'default': names, 'mapping': how, 'dir': gate_dir()}

# A saved session: everything the viewer page holds except the events, which stay in the
# .fcs files it points at. Paths are written relative to the .fcsv, so the run folder moves whole.
SESSION_EXT = '.fcsv'
SESSION_DIR = 'viewer'
# what a source file's keywords must not carry into a gated copy: fcs_write() sets these itself
_FCS_STRUCT = {'$PAR', '$TOT', '$MODE', '$DATATYPE', '$BYTEORD', '$BEGINDATA', '$ENDDATA',
               '$BEGINANALYSIS', '$ENDANALYSIS', '$BEGINSTEXT', '$ENDSTEXT', '$NEXTDATA', '$FIL'}

def session_dir(pt: str) -> str:
    '''
    session_dir(): the folder a run's saved sessions live in

    Parameters:
    pt (str): the run's folder, or any file inside it

    Dependencies: os

    Note: a run keeps its sessions in a 'viewer' subfolder of its own FCS folder, so the
          saved session travels with the data it describes.
    '''
    root = pt if os.path.isdir(pt) else os.path.dirname(os.path.abspath(pt))
    return os.path.join(os.path.abspath(root), SESSION_DIR)

def session_name() -> str:
    '''
    session_name(): the date_time name a session is saved under

    Dependencies: datetime
    '''
    return datetime.datetime.now().strftime('%y%m%d_%H%M%S') + SESSION_EXT

def session_list(pt: str, show: bool=True) -> list:
    '''
    session_list(): every saved session at or under a path, newest first

    Parameters:
    pt (str): a .fcsv file, a run folder, or a folder of runs
    show (bool, optional): print what was found (Default: True)

    Dependencies: glob, os

    Note: the names are date_time, so they sort chronologically; that is what orders them,
          not the file's timestamp, which copying a folder rewrites.
    '''
    if os.path.isfile(pt):
        return [os.path.abspath(pt)]
    root = os.path.abspath(pt)
    found = set(glob.glob(os.path.join(root, '*' + SESSION_EXT)))
    found |= set(glob.glob(os.path.join(root, '**', SESSION_DIR, '*' + SESSION_EXT), recursive=True))
    out = sorted(found, key=lambda f: (os.path.basename(f), f), reverse=True)
    if show:
        print(f'{len(out)} saved session(s) under {root}')
        for f in out[:5]:
            print(f'  {os.path.relpath(f, root)}')
    return out

def session_write(session: dict, paths: list, root: str, name: str=None) -> str:
    '''
    session_write(): write the viewer's session out as a .fcsv

    Parameters:
    session (dict): the session as the page holds it
    paths (list): every sample's file path, indexed as the page's samples name
    root (str): the run's folder; the file lands in its 'viewer' subfolder
    name (str, optional): file name (Default: None; date_time.fcsv)

    Dependencies: json, os, session_dir(), & session_name()

    Note: each sample's path is stored relative to the .fcsv, and so is the out folder, so
          the run folder can be moved or copied whole & still open.
    '''
    folder = session_dir(root)
    os.makedirs(folder, exist_ok=True)
    name = os.path.basename(name or session_name())
    if not name.endswith(SESSION_EXT):
        name += SESSION_EXT
    path = os.path.join(folder, name)

    out = dict(session)
    out['description'] = 'Session of the EDMS flow gating viewer'
    out['saved'] = datetime.datetime.now().isoformat(timespec='seconds')
    for sample in out.get('samples', []):
        i = sample.pop('index', None)
        if isinstance(i, int) and 0 <= i < len(paths):
            sample['path'] = os.path.relpath(paths[i], folder)
    if out.get('out'):
        out['out'] = os.path.relpath(out['out'], folder)
    with open(path, 'w') as handle:
        json.dump(out, handle, indent=1)
    return path

def session_read(file: str, show: bool=True) -> dict:
    '''
    session_read(): read a saved session back, with every path resolved

    Parameters:
    file (str): a .fcsv file, or a folder to take the newest one from
    show (bool, optional): print what was read (Default: True)

    Dependencies: json, os, session_list()

    Note: a sample whose .fcs file has moved away is dropped & named, so the rest still open.
    '''
    found = session_list(file, show=False)
    if not found:
        raise FileNotFoundError(f'No {SESSION_EXT} session found at {file!r}')
    path = found[0]
    with open(path) as handle:
        out = json.load(handle)
    folder = os.path.dirname(os.path.abspath(path))
    kept, lost = [], []
    for sample in out.get('samples', []):
        full = os.path.abspath(os.path.join(folder, sample.get('path', '')))
        if sample.get('path') and os.path.isfile(full):
            sample['path'] = full
            kept.append(sample)
        else:
            lost.append(sample.get('sample') or sample.get('file') or '?')
    out['samples'] = kept
    out['file'] = path
    if out.get('out'):
        out['out'] = os.path.abspath(os.path.join(folder, out['out']))
    if show:
        print(f'{os.path.basename(path)}: {len(kept)} sample(s), saved {out.get("saved", "?")}')
        if lost:
            print(f'  {len(lost)} file(s) are not where the session left them: '
                  f'{", ".join(lost[:6])}{" ..." if len(lost) > 6 else ""}')
    return out

def fcs_subset(file: str, keep, out: str) -> int:
    '''
    fcs_subset(): write the events a gate kept out as their own FCS file

    Parameters:
    file (str): the source .fcs file
    keep: event indices, or a boolean mask over the source's events
    out (str): output file path (.fcs)

    Dependencies: numpy, os, fcs_read(), & fcs_write()

    Returns: how many events were written

    Note: the source's run keywords travel with the copy ($DATE, $BTIM, $VOL & the rest), so
          a gated file still says how much was drawn; only the ones describing the data
          segment itself are written afresh.
    '''
    df = fcs_read(file)
    idx = np.asarray(keep)
    if idx.dtype == bool:
        if len(idx) != len(df):
            raise ValueError(f'{os.path.basename(file)}: the mask is {len(idx)} long, '
                             f'but the file holds {len(df)} events')
        idx = np.flatnonzero(idx)
    idx = idx[(idx >= 0) & (idx < len(df))]
    if not len(idx):
        raise ValueError(f'{os.path.basename(file)}: the gate kept no events')
    kept = df.iloc[idx]
    keywords = {k: v for k, v in (df.attrs.get('keywords') or {}).items()
                if k.upper() not in _FCS_STRUCT and not re.fullmatch(r'\$P\d+[NBERS]', k.upper())}
    fcs_write(kept, out, keywords=keywords, originals=df.attrs.get('originals'))
    return len(idx)

def viewer_manifest(pt: str | list, show: bool=True) -> pd.DataFrame:
    '''
    viewer_manifest(): list the FCS files of a run as 1 row per sample

    Parameters:
    pt (str | list): .fcs file, directory holding .fcs files (searched recursively),
                     glob pattern, or list of any of those
    show (bool, optional): print the specimens found (Default: True)

    Dependencies: glob, os, pandas, & tidy

    Note: a specimen is the folder a sample sits in, relative to the directory handed in, which
          is how NovoExpress writes a plate out ('.../Plate 1/Sample3.fcs'). Files handed in
          one by one, or sitting loose in the directory, take that directory's name instead.
    '''
    items = [pt] if isinstance(pt, str) else list(pt or [])
    rows = []
    for item in items:
        if os.path.isdir(item):
            root = os.path.abspath(item)
            paths = sorted(glob.glob(os.path.join(root, '**', '*.fcs'), recursive=True))
            if not paths:
                raise ValueError(f'No FCS files found in {item!r}')
            for path in paths:
                folder = os.path.dirname(os.path.relpath(path, root))
                rows.append({'Specimen': folder or os.path.basename(root),
                             'Sample': os.path.splitext(os.path.basename(path))[0],
                             'File': os.path.basename(path), 'Path': path})
        else:
            paths = sorted(glob.glob(item)) if any(c in item for c in '*?[') else [item]
            if not paths:
                raise ValueError(f'No FCS files found in {item!r}')
            for path in paths:
                if not os.path.isfile(path):
                    raise FileNotFoundError(f'No such FCS file: {path}')
                rows.append({'Specimen': os.path.basename(os.path.dirname(os.path.abspath(path))),
                             'Sample': os.path.splitext(os.path.basename(path))[0],
                             'File': os.path.basename(path), 'Path': os.path.abspath(path)})

    out = pd.DataFrame(rows, columns=['Specimen', 'Sample', 'File', 'Path'])
    if len(out):
        out = out.drop_duplicates(subset='Path')
        order = sorted(range(len(out)), key=lambda i: (tidy.natural_key(out['Specimen'].iloc[i]),
                                                       tidy.natural_key(out['Sample'].iloc[i])))
        out = out.iloc[order].reset_index(drop=True)
    if show:
        print(f'{len(out)} sample(s) in {out["Specimen"].nunique() if len(out) else 0} specimen(s)')
        for specimen, part in out.groupby('Specimen', sort=False):
            print(f'  {specimen}: {len(part)} sample(s)')
    return out

def viewer_gates(gates: str | list=None, sample: str=None) -> list:
    '''
    viewer_gates(): read gate file(s) into the list of gates the viewer applies

    Parameters:
    gates (str | list, optional): gate .json file(s), as the viewer saves them, and/or
                                  NovoExpress .nct template(s) (Default: None)
    sample (str, optional): path to 1 .fcs file of the run, which a .nct needs to say which
                            detector each of its channels is (Default: None)

    Dependencies: json, os, & nct_to_gate()

    Note: a gate file holding a list contributes every gate in it, so 1 file can carry the pair
          that 'normal_bubble' needs. A gate without a 'name' is named for its position.

          A gate that carries a 'specimen' and a 'sample' is that one sample's own: the viewer
          opens it on that sample alone & leaves every other sample on the shared gates, which
          are the only ones gate_mapping spreads over the run.
    '''
    files = [gates] if isinstance(gates, str) else list(gates or [])
    out = []
    for file in files:
        if not os.path.isfile(file):
            raise FileNotFoundError(f'No such gate file: {file}')
        if os.path.splitext(file)[1].lower() == '.nct':
            if not sample:
                raise ValueError(f'{os.path.basename(file)} is a NovoExpress template, which '
                                 f'needs a sample of the run to say which detector each of its '
                                 f'channels is; name the files with -i, or hand viewer_gates() '
                                 f'one as sample')
            gate = nct_to_gate(file, sample)
            gate['file'] = os.path.abspath(file)
            out.append(gate)
            continue
        with open(file) as handle:
            loaded = json.load(handle)
        for gate in (loaded if isinstance(loaded, list) else [loaded]):
            if not isinstance(gate, dict):
                raise ValueError(f'{os.path.basename(file)} holds {type(gate).__name__}, '
                                 f'not a gate object')
            gate = dict(gate)
            stem = os.path.splitext(os.path.basename(file))[0]
            gate.setdefault('name', stem if not isinstance(loaded, list)
                            else f'{stem} {len(out) + 1}')
            gate['file'] = os.path.abspath(file)
            out.append(gate)
    return out

def viewer_shared(gates: list) -> list:
    '''
    viewer_shared(): the gates of a list that are spread over a run, not a named sample's own

    Parameters:
    gates (list): gates, as viewer_gates() returns

    Note: a gate carrying both a 'specimen' and a 'sample' belongs to that 1 sample, so it is
          left out of the mapping & of the gate list the viewer's picker offers.
    '''
    return [gate for gate in gates or [] if not (gate.get('specimen') and gate.get('sample'))]

def viewer_assign(manifest: pd.DataFrame, gates: list, mapping: str='normal_bubble',
                  verdicts: dict=None, show: bool=True) -> pd.DataFrame:
    '''
    viewer_assign(): pick the gate every sample of a run opens with

    Parameters:
    manifest (dataframe): 1 row per sample, as viewer_manifest() returns
    gates (list): gates to spread over the samples, as viewer_gates() returns
    mapping (str, optional): how to spread them (Default: 'normal_bubble')
                             'normal_bubble': gate 1 to the clean wells & gate 2 to the wells
                                              fcs_glitch() flagged (i.e., the bubbles)
                             'per_specimen': 1 gate per specimen, in order, starting over at the
                                             end of the list
                             'per_sample': 1 gate per sample, in order within each specimen,
                                           starting over at the end of the list
    verdicts (dict, optional): {file path: fcs_glitch() verdict}, needed by 'normal_bubble'
                               (Default: None)
    show (bool, optional): print how many samples each gate took (Default: True)

    Dependencies: pandas & fcs_glitch()

    Note: 1 gate (or none) goes to every sample whatever the mapping says. The viewer opens on
          these and the user may still re-gate a sample, or every sample, by hand.

          A gate of a named sample's own is not spread over the run: viewer_shared() drops it
          before the mapping, so 'Gate' indexes the gates that are left.
    '''
    if mapping not in GATE_MAPPINGS:
        raise ValueError(f'Unknown gate mapping {mapping!r}; pick one of {list(GATE_MAPPINGS)}')
    gates = viewer_shared(gates)
    out = manifest.copy()
    if not len(out):
        out['Gate'] = pd.Series(dtype='int64')
        return out
    if len(gates) < 2:
        out['Gate'] = 0 if gates else -1
        return out

    if mapping == 'normal_bubble':
        verdicts = verdicts or {}
        missing = [path for path in out['Path'] if path not in verdicts]
        if missing:
            raise ValueError(f"'normal_bubble' needs an fcs_glitch() verdict per sample; "
                             f'{len(missing)} are missing, starting with '
                             f'{os.path.basename(missing[0])}')
        out['Verdict'] = [verdicts[path] for path in out['Path']]
        out['Gate'] = (out['Verdict'] != 'clean').astype(int)
    elif mapping == 'per_specimen':
        ordinal = {name: i for i, name in enumerate(out['Specimen'].drop_duplicates())}
        out['Gate'] = [ordinal[name] % len(gates) for name in out['Specimen']]
    else: # per_sample, counted again within every specimen
        out['Gate'] = out.groupby('Specimen', sort=False).cumcount() % len(gates)

    if show:
        for i, gate in enumerate(gates):
            print(f"  {gate.get('name', f'gate {i + 1}')}: {int((out['Gate'] == i).sum())} sample(s)")
    return out

def viewer_html() -> str:
    '''
    viewer_html(): path to the gating viewer page bundled with edms

    Dependencies: importlib.resources
    '''
    path = resources.files('edms.resources').joinpath('viewer/fcs_viewer.html')
    with resources.as_file(path) as real:
        return str(real)

def _viewer_dir(asked: str, out: str) -> str:
    '''
    _viewer_dir(): the folder the page asked to write into, made if its parent is there

    Parameters:
    asked (str): the folder the page named, or '' / None for the viewer's own out folder
    out (str): the viewer's out folder, the fallback

    Dependencies: os

    Note: a folder is made inside one that already exists, the way a Save As does, but a path
          whose parent is missing is refused rather than built out of a typo.
    '''
    root = os.path.abspath(os.path.expanduser((asked or '').strip() or out))
    if not os.path.isdir(root):
        if not os.path.isdir(os.path.dirname(root)):
            raise ValueError(f'{root!r} is not a folder on this machine, and nor is what holds it')
        os.makedirs(root, exist_ok=True)
    return root

def _viewer_export(spec: dict, paths: list, out: str) -> dict:
    '''
    _viewer_export(): write the events a page's gate kept as a folder of FCS files

    Parameters:
    spec (dict): {'dir': where to write, 'population': what the gate kept it by, 'samples':
                  [{'index', 'specimen', 'sample', 'mask': base64 bits, 'n': events}]}
    paths (list): every sample's file path, indexed as the page's samples name
    out (str): the viewer's out folder, used when no directory is named

    Dependencies: base64, numpy, os, datetime, fcs_subset(), & _slug()

    Returns: {'dir': the folder written, 'files': [...], 'events': total, 'skipped': [...]}

    Note: the page does the gating & sends 1 bit per event, so the file on disk holds exactly
          the events the plot showed. The layout mirrors the run: a folder per specimen,
          each sample keeping its own file name.
    '''
    root = _viewer_dir(spec.get('dir'), out)
    stamp = datetime.datetime.now().strftime('%y%m%d_%H%M%S')
    folder = os.path.join(root, stamp)
    files, skipped, total = [], [], 0
    for item in spec.get('samples', []):
        i = item.get('index')
        if not isinstance(i, int) or not 0 <= i < len(paths):
            skipped.append(f'{item.get("sample", "?")}: not a sample of this run')
            continue
        bits = np.unpackbits(np.frombuffer(base64.b64decode(item.get('mask', '')), dtype=np.uint8),
                             bitorder='little')
        keep = bits[:int(item.get('n', 0))].astype(bool)
        name = os.path.basename(paths[i])
        target = os.path.join(folder, _slug(item.get('specimen') or 'samples'), name)
        try:
            total += fcs_subset(paths[i], keep, target)
        except (OSError, ValueError) as e:
            skipped.append(f'{item.get("sample", name)}: {e}')
            continue
        files.append(target)
    if not files:
        raise ValueError('Nothing was written: ' + ('; '.join(skipped) or 'no samples were sent'))
    return {'dir': folder, 'files': files, 'events': total, 'skipped': skipped,
            'population': spec.get('population') or ''}

def _viewer_recent(lone, pt, out: str, show: bool) -> str:
    """
    _viewer_recent(): the newest saved session a run should come back up on, if there is one

    Parameters:
    lone: what -i named, already unwrapped from a 1-item list
    pt: what -i named, as it was given
    out (str): what -o named, if anything
    show (bool): print the session picked up

    Dependencies: os, session_list(), & session_read()

    Returns: the .fcsv path, or None to start on the gate library

    Note: only a folder, or nothing at all, picks 1 up. Files named 1 by 1 or a glob say what
          the run is, & a session naming its own files would quietly replace them.
    """
    if isinstance(lone, str) and os.path.isdir(lone):
        where = lone
    elif pt is None:
        where = out if isinstance(out, str) and os.path.isdir(out) else os.getcwd()
    else:
        return None
    for candidate in session_list(where, show=False):
        try: # a session whose files have all moved away is skipped, not raised over
            if session_read(candidate, show=False)['samples']:
                if show:
                    print(f'Picking up {os.path.relpath(candidate, where)}, the newest saved '
                          f'session here; -f starts on the gate library instead')
                return candidate
        except (OSError, ValueError, KeyError):
            continue
    return None

def _viewer_handler(session: dict, paths: list, page: bytes, out: str, show: bool):
    '''
    _viewer_handler(): build the request handler viewer() serves the page & the run with

    Parameters:
    session (dict): what the page reads on load (specimens, samples, gates & their assignment)
    paths (list): every sample's file path, indexed as session names them
    page (bytes): the viewer page
    out (str): directory the page's Save buttons write into
    show (bool): print a line per request

    Note: paths grows when a saved session names a file the run was not started on, so the
          page can open that session's samples without restarting the viewer.
    '''
    grow = threading.Lock() # 2 tabs opening sessions at once must not race over paths

    class Handler(server.BaseHTTPRequestHandler):

        def _send(self, code: int, body: bytes, kind: str):
            self.send_response(code)
            self.send_header('Content-Type', kind)
            self.send_header('Content-Length', str(len(body)))
            self.send_header('Cache-Control', 'no-store')
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self):
            route = urllib.parse.urlparse(self.path).path
            if route in ('/', '/index.html'):
                return self._send(200, page, 'text/html; charset=utf-8')
            if route == '/session.json':
                return self._send(200, json.dumps(session).encode(), 'application/json')
            if route == '/library.json': # read again, so the page sees what the CLI wrote
                return self._send(200, json.dumps(library_json()).encode(), 'application/json')
            if route == '/sessions.json': # the saved sessions of this run, newest first
                found = session_list(session.get('root') or out, show=False)
                return self._send(200, json.dumps(
                    [{'name': os.path.basename(f), 'path': f} for f in found]).encode(),
                    'application/json')
            if route.startswith('/session/'): # 1 of them, read back into the page
                want = os.path.basename(urllib.parse.unquote(route[len('/session/'):]))
                hit = next((f for f in session_list(session.get('root') or out, show=False)
                            if os.path.basename(f) == want), None)
                if not hit:
                    return self._send(404, b'no such session', 'text/plain')
                try:
                    data = session_read(hit, show=False)
                except (OSError, ValueError) as e:
                    return self._send(400, str(e).encode(), 'text/plain')
                with grow: # a file the run never held is served too, so the page can open it
                    for item in data.get('samples', []):
                        full = os.path.abspath(item.get('path') or '')
                        if not full:
                            continue
                        known = {os.path.abspath(f): i for i, f in enumerate(paths)}
                        if full not in known:
                            known[full] = len(paths)
                            paths.append(full)
                        item['index'] = known[full]
                return self._send(200, json.dumps(data).encode(), 'application/json')
            if route.startswith('/fcs/'):
                try:
                    i = int(route[len('/fcs/'):])
                    path = paths[i]
                except (ValueError, IndexError):
                    return self._send(404, b'no such sample', 'text/plain')
                with open(path, 'rb') as handle:
                    return self._send(200, handle.read(), 'application/octet-stream')
            return self._send(404, b'not found', 'text/plain')

        def _query(self) -> dict:
            return {k: v[0] for k, v in urllib.parse.parse_qs(
                urllib.parse.urlparse(self.path).query).items()}

        def do_DELETE(self):
            route = urllib.parse.urlparse(self.path).path
            if route != '/library':
                return self._send(404, b'not found', 'text/plain')
            name = self._query().get('name', '')
            try:
                gate_rm(name, show=show)
            except (FileNotFoundError, ValueError) as e:
                return self._send(400, str(e).encode(), 'text/plain')
            return self._send(200, json.dumps(library_json()).encode(), 'application/json')

        def do_POST(self):
            route = urllib.parse.urlparse(self.path).path
            if route == '/library': # the page saving a gate it drew into the library
                body = self.rfile.read(int(self.headers.get('Content-Length') or 0))
                query = self._query()
                try:
                    gate = json.loads(body.decode())
                except ValueError:
                    return self._send(400, b'not valid JSON', 'text/plain')
                if isinstance(gate, list): # the page sends 1 gate, but be forgiving
                    gate = gate[0] if gate else None
                if not isinstance(gate, dict):
                    return self._send(400, b'not a gate object', 'text/plain')
                try:
                    gate_add(gate, name=query.get('name') or None,
                             role=query.get('role') or None, show=show)
                except (ValueError, OSError) as e:
                    return self._send(400, str(e).encode(), 'text/plain')
                return self._send(200, json.dumps(library_json()).encode(), 'application/json')
            if route == '/session': # the page saving everything but the events as a .fcsv
                body = self.rfile.read(int(self.headers.get('Content-Length') or 0))
                query = self._query()
                try:
                    saved = json.loads(body.decode())
                except ValueError:
                    return self._send(400, b'not valid JSON', 'text/plain')
                root = session.get('root') or out
                try:
                    path = session_write(saved, paths, root, name=query.get('name') or None)
                except (OSError, ValueError) as e:
                    return self._send(400, str(e).encode(), 'text/plain')
                print(f'Wrote {path}')
                return self._send(200, json.dumps({'path': path}).encode(), 'application/json')
            if route == '/export': # the events a gate kept, written back out as FCS files
                body = self.rfile.read(int(self.headers.get('Content-Length') or 0))
                try:
                    spec = json.loads(body.decode())
                except ValueError:
                    return self._send(400, b'not valid JSON', 'text/plain')
                try:
                    return self._send(200, json.dumps(
                        _viewer_export(spec, paths, out)).encode(), 'application/json')
                except (OSError, ValueError) as e:
                    return self._send(400, str(e).encode(), 'text/plain')
            if route == '/library/role': # which half of the default pair a gate is, or neither
                query = self._query()
                try:
                    gate_role(query.get('name', ''), query.get('role') or None, show=show)
                except ValueError as e:
                    return self._send(400, str(e).encode(), 'text/plain')
                return self._send(200, json.dumps(library_json()).encode(), 'application/json')
            if route not in ('/gates', '/results'):
                return self._send(404, b'not found', 'text/plain')
            body = self.rfile.read(int(self.headers.get('Content-Length') or 0))
            query = self._query()
            name = os.path.basename(query.get('name', ''))
            name = name or ('gates.json' if route == '/gates' else 'gating_results.csv')
            try: # the page may name a folder of its own; the out folder is the fallback
                path = os.path.join(_viewer_dir(query.get('dir'), out), name)
            except (OSError, ValueError) as e:
                return self._send(400, str(e).encode(), 'text/plain')
            if route == '/gates': # refuse anything that is not the gate file it claims to be
                try:
                    json.loads(body.decode())
                except ValueError:
                    return self._send(400, b'not valid JSON', 'text/plain')
            with open(path, 'wb') as handle:
                handle.write(body)
            print(f'Wrote {path}')
            return self._send(200, json.dumps({'path': path}).encode(), 'application/json')

        def log_message(self, fmt, *args):
            if show:
                sys.stderr.write(f'  {fmt % args}\n')

    return Handler

def viewer(pt: str | list=None, gates: str | list=None, gate_mapping: str='normal_bubble',
           session: str=None, fresh: bool=False, out: str=None, port: int=0, browser: bool=True,
           show: bool=True):
    '''
    viewer(): open the gating viewer on a sample, a plate, or a whole run

    Parameters:
    pt (str | list, optional): .fcs file, directory holding .fcs files (searched recursively),
                               glob pattern, or list of any of those (Default: None; the page
                               opens empty & the files are chosen in the browser)
    gates (str | list, optional): gate .json file(s) and/or NovoExpress .nct template(s) the
                                  samples open with; a gate naming a 'specimen' and a 'sample'
                                  opens on that sample alone (Default: None)
    gate_mapping (str, optional): how a list of gates is spread over the samples
                                  (Default: 'normal_bubble'; see viewer_assign())
    session (str, optional): a saved .fcsv session to open on, or a folder to take the newest
                             one from (Default: None; pt may also be a .fcsv on its own)
    fresh (bool, optional): start on the gate library rather than picking the run's newest
                            saved session up (Default: False)
    out (str, optional): directory the page's Save buttons write into (Default: None; the
                         directory handed in, else the working directory)
    port (int, optional): port to serve on (Default: 0; a free one the operating system picks)
    browser (bool, optional): open the page in a browser (Default: True)
    show (bool, optional): print the run & the requests the page makes (Default: True)

    Dependencies: http.server, json, os, socketserver, sys, threading, urllib, webbrowser,
                  pandas, viewer_manifest(), viewer_gates(), viewer_assign(), fcs_summary(),
                  fcs_glitch(), & viewer_html()

    Note: the page runs in the browser & the server only hands it the files, so nothing leaves
          this machine. It serves on 127.0.0.1 until Ctrl-C.

    Note: a run pointed at a folder, or at nothing at all, opens on that folder's newest saved
          session when one is there, so the viewer comes back up where it was left. Naming
          files 1 by 1, naming gates with -g, or passing fresh starts on the library instead.
    '''
    # a .fcsv names its own files, gates & which sample is on which, so it replaces all 3
    lone = pt[0] if isinstance(pt, (list, tuple)) and len(pt) == 1 else pt
    if session is None and isinstance(lone, str) and lone.lower().endswith(SESSION_EXT):
        session, pt = lone, None
    if session is None and gates is None and not fresh:
        session = _viewer_recent(lone, pt, out, show)
    saved = session_read(session, show=show) if session else None
    if saved:
        manifest = pd.DataFrame([
            {'Specimen': x.get('specimen', ''), 'Sample': x.get('sample', ''),
             'File': os.path.basename(x['path']), 'Path': x['path'],
             'Gate': int(x.get('gate') or 0), 'Verdict': x.get('verdict')}
            for x in saved['samples']], columns=['Specimen', 'Sample', 'File', 'Path',
                                                 'Gate', 'Verdict'])
        if not len(manifest):
            raise ValueError(f'{os.path.basename(saved["file"])} names no file that is still there')
        loaded = list(saved.get('gates') or [])
        for x in saved['samples']: # a sample that was gated on its own carries its gate along
            if x.get('override'):
                own = dict(x['override'])
                own['specimen'], own['sample'] = x.get('specimen'), x.get('sample')
                loaded.append(own)
        gate_mapping = saved.get('mapping') or gate_mapping
        out = out or saved.get('out')
        pt = os.path.dirname(os.path.dirname(os.path.abspath(saved['file'])))
        if show:
            print(f'Opening on {os.path.basename(saved["file"])}: '
                  f'{len(manifest)} sample(s) on {len(loaded)} gate(s)')
    else:
        manifest = viewer_manifest(pt, show=show) if pt else pd.DataFrame(
            columns=['Specimen', 'Sample', 'File', 'Path'])
    if saved:
        pass # the session already says which gate each sample is on
    elif gates is None: # nothing named, so the run opens on the library's default
        stored, how = gate_default(show=False)
        try:
            loaded = gate_load(stored) if stored else []
        except ValueError as e: # a slot stands empty, so open as if no default were set
            print(f'{e}; auto-fitting every sample instead')
            loaded = []
        if loaded:
            gate_mapping = how if gate_mapping == 'normal_bubble' else gate_mapping
            if show:
                print(f"Opening on the library's default: "
                      f"{', '.join(g.get('name', '?') for g in loaded)}")
    else:
        loaded = viewer_gates(gates, sample=manifest['Path'].iloc[0] if len(manifest) else None)

    shared = viewer_shared(loaded) # a gate naming a specimen & sample is that sample's own
    if show and not saved and len(shared) < len(loaded):
        print(f'{len(loaded) - len(shared)} gate(s) belong to a named sample; '
              f'{len(shared)} spread over the run')

    verdicts = None
    if saved:
        pass # the glitch call was made when the session was saved, & is in the file
    elif gate_mapping == 'normal_bubble' and len(shared) > 1 and len(manifest):
        if show:
            print(f'Reading {len(manifest)} file(s) to tell the bubbles from the clean wells...')
        summary = fcs_summary(list(manifest['Path']), channels=['FSC-A'], stats=['median'],
                              show=False)
        summary = summary.merge(manifest[['Path', 'Specimen']], left_on='File', right_on='Path')
        summary = fcs_glitch(summary, group='Specimen', show=show)
        verdicts = dict(zip(summary['File'], summary['Verdict']))
    if not saved:
        manifest = viewer_assign(manifest, loaded, mapping=gate_mapping, verdicts=verdicts,
                                 show=show)

    first = pt[0] if isinstance(pt, (list, tuple)) and pt else pt
    out = out or (first if isinstance(first, str) and os.path.isdir(first) else os.getcwd())
    os.makedirs(out, exist_ok=True)

    first_dir = first if isinstance(first, str) and os.path.isdir(first) else None
    if not first_dir and len(manifest): # files named 1 by 1 still sit in a folder together
        first_dir = os.path.dirname(os.path.abspath(manifest['Path'].iloc[0]))
    state = {'gates': loaded, 'mapping': gate_mapping, 'out': os.path.abspath(out),
               'library': library_json(), 'root': first_dir,
               'opened': os.path.basename(saved['file']) if saved else '',
               'run': os.path.basename(os.path.normpath(first_dir)) if first_dir else '',
               'samples': [{'index': i, 'specimen': row['Specimen'], 'sample': row['Sample'],
                            'file': row['File'], 'gate': int(row['Gate']),
                            'verdict': row.get('Verdict')}
                           for i, (_, row) in enumerate(manifest.iterrows())]}
    with open(viewer_html(), 'rb') as handle:
        page = handle.read()

    handler = _viewer_handler(state, list(manifest['Path']), page, os.path.abspath(out), show)
    class Server(socketserver.ThreadingTCPServer):
        # a named port is free again at once, so restarting the viewer on it does not have to
        # wait out the socket's TIME_WAIT
        allow_reuse_address = True
        daemon_threads = True

    with Server(('127.0.0.1', port), handler) as httpd:
        url = f'http://127.0.0.1:{httpd.server_address[1]}/'
        print(f'Gating viewer on {url} (Ctrl-C to stop)')
        if browser:
            threading.Timer(0.3, webbrowser.open, args=(url,)).start()
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            print('\nGating viewer stopped')
# Flow cytometry plots
# 1 extra metric panel's settings; a spec overrides what it names & the rest fall back here
_METRIC_DEFAULTS = {'x': None, 'df': None, 'axis': None, 'graph': 'bar_swarm', 'stat': 'mean',
                    'reps': None, 'errorbar': 'sd', 'scale': 'linear', 'dims': (0, 0),
                    'width': None, 'missing': 'n.d.'}

def _metric_spec(spec, df: pd.DataFrame | str=None, reps: str=None, width: float=0.5) -> dict:
    ''' 
    _metric_spec(): fill 1 offset_summary() metric panel specification out to every setting

    Parameters:
    spec (str | tuple | dict): column name, (column, axis name), or a dictionary of _METRIC_DEFAULTS keys
    df (dataframe | str, optional): dataframe the panel is summarized from when the spec names none (Default: None)
    reps (str, optional): replicate column name when the spec names none (Default: None)
    width (float, optional): panel width relative to the distribution panel when the spec names none (Default: 0.5)

    Dependencies: pandas & io

    Note: a spec's 'reps' of False pools the panel's values rather than inheriting the replicate column.
    '''
    if isinstance(spec, str):
        spec = {'x': spec}
    elif isinstance(spec, (list, tuple)):
        if not 1 <= len(spec) <= 2:
            raise ValueError(f'Invalid metric panel {spec}! (column,) or (column, axis name)')
        spec = dict(zip(('x', 'axis'), spec))
    elif isinstance(spec, dict):
        spec = dict(spec)
    else:
        raise ValueError(f'Invalid metric panel {spec}! a column name, (column, axis name), or a dictionary')

    unknown = [key for key in spec if key not in _METRIC_DEFAULTS]
    if unknown:
        raise ValueError(f'Invalid metric panel setting(s) {unknown}! {list(_METRIC_DEFAULTS)}')

    spec = {**_METRIC_DEFAULTS, **spec}
    if spec['x'] is None:
        raise ValueError(f"A metric panel needs an 'x' column! {spec}")
    if spec['df'] is None:
        spec['df'] = df
    if spec['df'] is None:
        raise ValueError(f"Metric panel '{spec['x']}' has no dataframe! set metrics_df or the spec's 'df'")
    spec['df'] = io.get(pt=spec['df']) if isinstance(spec['df'], str) else spec['df']
    if spec['x'] not in spec['df'].columns:
        raise ValueError(f"Metric panel x '{spec['x']}' is not a column! {list(spec['df'].columns)}")
    if spec['axis'] is None:
        spec['axis'] = spec['x']
    if spec['reps'] is None:
        spec['reps'] = reps
    if spec['width'] is None:
        spec['width'] = width
    return spec

def _metric_dims(stats: dict, scale: str='linear') -> tuple:
    ''' 
    _metric_dims(): 1 window wide enough for every facet of 1 metric panel

    Parameters:
    stats (dict): {(row, column): 1 panel of plot._offset_stats() output}
    scale (str, optional): panel x-axis scale, 'linear' or 'log' (Default: 'linear')

    Dependencies: numpy

    Note: the window is anchored at 0 (or at whole decades on a log scale) & rounded out to a
    readable tick, since these panels are drawn as bars by default & a bar has to start at the
    axis to have a length to read.
    '''
    # The replicates belong in the window too, since a swarm or strip draws every one of them & a
    # replicate can sit outside its own error bar.
    values = [value for panel in stats.values() for summary in panel.values() if summary is not None
              for value in ((summary['center'], summary['lower'], summary['upper'])
                            + tuple(summary.get('reps', {}).values()))
              if value is not None and np.isfinite(value)]
    if scale == 'log':
        values = [value for value in values if value > 0]
        if not values:
            return (1.0, 10.0)
        return (float(10 ** np.floor(np.log10(min(values)))), float(10 ** np.ceil(np.log10(max(values)))))

    if not values:
        return (0.0, 1.0)
    low, high = min(min(values), 0), max(max(values), 0)
    span = high - low
    if span <= 0:
        return (0.0, 1.0)
    step = 10 ** np.floor(np.log10(span)) / 2 # Round out to a half decade, which lands on a tick
    return (float(np.floor(low / step) * step), float(np.ceil(high / step) * step))

def _draw_metric_panel(ax, spec: dict, stats: dict, cats: list, dims: tuple, colors: dict,
                       geometry: dict, style: dict, xlabel: bool=True, xticklabels: bool=True) -> None:
    ''' 
    _draw_metric_panel(): draw 1 cat() style mark per half-offset baseline on an extra metric panel

    Parameters:
    ax: the panel the marks are drawn on
    spec (dict): 1 _metric_spec() specification
    stats (dict): 1 panel of plot._offset_stats() output, keyed by baseline
    cats (list): baseline values, top baseline first
    dims (tuple): panel (start, end)
    colors (dict): {baseline: color}
    geometry (dict): 'spacing', 'shift', 'height', 'size', 'edgecol', 'lw', 'alpha', 'errwid' & 'errcap',
                     which are plot.dist()'s half-offset geometry so the marks sit on their own ridges
    style (dict): 'axis_size', 'axis_weight', 'axis_font', 'ticks_size' & 'ticks_font'
    xlabel (bool, optional): name the axis, which only the bottom facet row does (Default: True)
    xticklabels (bool, optional): label the ticks, following the distribution panel (Default: True)

    Dependencies: numpy, matplotlib, & plot
    '''
    ax.set_xscale(spec['scale'])
    ax.set_xlim(*dims)
    # A log axis cannot start a bar at 0, & neither can an axis that opens above it
    base = dims[0] if (spec['scale'] == 'log' or dims[0] > 0) else 0

    n = len(cats)
    for k, cat in enumerate(cats): # Same baselines as the distribution panel, so the rows line up
        position = (n - 1 - k) * geometry['spacing'] + geometry['spacing'] * geometry['shift']
        summary = stats.get(cat)
        center = None if summary is None else summary.get('center')
        if center is None or not np.isfinite(center) or (spec['scale'] == 'log' and center <= 0):
            if spec['missing']: # Say it was not measured rather than leave a blank that reads as 0
                ax.text(dims[0] + 0.02 * (dims[1] - dims[0]), position, str(spec['missing']),
                        fontsize=style['ticks_size'] - 2, style='italic', color='0.45',
                        family=style['ticks_font'], ha='left', va='center')
            continue

        p._offset_cat_marks(
            ax, spec['graph'], position, summary,
            scale=spec['scale'], dims=dims, base=base,
            height=geometry['spacing'] * geometry['height'],
            color=colors.get(cat, colors.get(str(cat), 'grey')),
            edgecol=geometry['edgecol'], lw=geometry['lw'], alpha=geometry['alpha'],
            size=geometry['size'], errwid=geometry['errwid'], errcap=geometry['errcap'], seed=k
        )

    ax.set_xlim(*dims) # A box or violin autoscales as it is drawn, so pin it again
    if spec['scale'] == 'log':
        p.log_ticks(ax, 'x')
    ax.set_xlabel(spec['axis'] if xlabel else '', fontsize=style['axis_size'],
                  fontweight=style['axis_weight'], fontfamily=style['axis_font'])
    ax.set_ylabel('')
    ax.tick_params(axis='y', left=False, labelleft=False) # The baselines are labeled on the distribution panel
    ax.tick_params(axis='x', labelsize=style['ticks_size'], labelbottom=xticklabels)
    plt.setp(ax.get_xticklabels(), fontfamily=style['ticks_font'])

def _place_panels(fig, rows: list, ratios: list, margins: tuple, gaps: tuple) -> None:
    ''' 
    _place_panels(): put every facet row's panels on 1 shared grid

    Parameters:
    fig (Figure | SubFigure): the figure the panels live in
    rows (list): 1 list of panels per facet row, left to right
    ratios (list): 1 width per panel in a row, relative to a distribution panel
    margins (tuple): (left, right, bottom, top) margins in inches
    gaps (tuple): (between panels, between facet rows) gaps in inches

    Note: tight_layout cannot see panels added outside the gridspec, so once a metric panel is
    added every panel is positioned here instead. The margins & gaps are held in inches so that
    adding a panel or a facet row grows the figure rather than eating into the labels.
    '''
    width, height = fig.bbox.width / fig.dpi, fig.bbox.height / fig.dpi
    left, right = margins[0] / width, 1 - margins[1] / width
    bottom, top = margins[2] / height, 1 - margins[3] / height
    gap_x, gap_y = gaps[0] / width, gaps[1] / height

    unit = ((right - left) - gap_x * (len(ratios) - 1)) / sum(ratios)
    row_height = ((top - bottom) - gap_y * (len(rows) - 1)) / len(rows)
    if unit <= 0 or row_height <= 0:
        raise ValueError(f'Margins & gaps leave no room for the panels! margins={margins}, gaps={gaps}')

    y = top - row_height
    for panels in rows:
        x = left
        for ax, ratio in zip(panels, ratios):
            ax.set_position([x, y, unit * ratio, row_height])
            x += unit * ratio + gap_x
        y -= row_height + gap_y

def _shows_xticklabels(ax) -> bool:
    ''' 
    _shows_xticklabels(): True when a panel carries its own x tick labels

    Parameters:
    ax: the panel to check

    Note: plot.dist() shares x down each facet column when it can, which leaves the tick labels to
    the bottom row; a metric panel added beside it follows whatever the distribution panel does.
    A shared panel turns its labels off through its tick parameters, which is what this reads, since
    get_xticklabels() comes back empty there rather than invisible.
    '''
    return bool(ax.xaxis.get_tick_params(which='major').get('labelbottom', True))

def offset_summary(df: pd.DataFrame | str, x: str, cols: str, cols_order: list=None,
                   reps: str=None, ref: str | list=None,
                   facetx: str=None, facety: str=None, facetx_order: list=None, facety_order: list=None,
                   stat: str | bool='auto', stat_graph: str='swarm', stat_width: float=0.5,
                   stat_errorbar: str='sd', stat_axis: str=None, ref_axis: str=None, ref_paired: bool=False,
                   metrics: list=None, metrics_df: pd.DataFrame | str=None,
                   margins: tuple=(2.2,0.13,0.95,1.05), gaps: tuple=(0.29,0.75),
                   x_axis: str=None, x_axis_scale: str='log', x_axis_dims: tuple | list=(0,0),
                   floor: float=1, panel: tuple=(6.5,7),
                   title: str='', title_size: int=12, file: str=None, show: bool=True,
                   dpi: int=0, transparent: bool=True, fig=None, **dist_kwargs) -> tuple:
    ''' 
    offset_summary(): draw a half-offset distribution of a flow channel beside its summary statistic,
                      that statistic as a % difference from reference sample(s), and any further
                      per-sample metric measured on the same samples

    Parameters:
    df (dataframe | str): tidy event dataframe (or file path); 1 row per event
    x (str): channel column name (i.e., 'PE-A')
    cols (str): sample column name; 1 baseline per value
    cols_order (list, optional): sample order, top baseline first (Default: None; appearance order)
    reps (str, optional): replicate column name; the statistic panel then holds 1 mark per replicate
                          rather than 1 over the pooled events (Default: None)
    ref (str | list, optional): cols value(s) the % difference panel reads every baseline against;
                                several are combined into 1 reference per panel
                                (Default: None; no % difference panel)
    facetx (str, optional): column name for facet columns (Default: None)
    facety (str, optional): column name for facet rows (Default: None)
    facetx_order (list, optional): facet column order (Default: None)
    facety_order (list, optional): facet row order (Default: None)
    stat (str | bool, optional): summary statistic per baseline ('gmean', 'mean', or 'auto', which is
                                 'gmean' on a log scale; Default: 'auto'). None drops the panel, which
                                 ref overrides since a % difference is of a statistic
    stat_graph (str, optional): cat() graph type the statistic is drawn as (Default: 'swarm', which
                                draws every replicate; see plot.dist() for the rest)
    stat_width (float, optional): width of each statistic panel relative to its distribution panel (Default: 0.5)
    stat_errorbar (str, optional): 'sd', 'sem' or None (Default: 'sd')
    stat_axis (str, optional): statistic panel axis name (Default: None; 'gMFI' for a geometric mean
                               of a log scaled channel, otherwise the statistic's name)
    ref_axis (str, optional): % difference panel axis name (Default: None; '% diff. vs <ref>')
    ref_paired (bool, optional): divide each reps replicate by its own replicate's reference rather than
                                 by 1 reference shared by them all (Default: False). Pairing cancels what
                                 a replicate shares across samples, so it suits replicates that are
                                 batches, but it puts every reference replicate at exactly 0% & so hides
                                 the noise floor the other samples are read against
    metrics (list, optional): further panels hung off each facet, 1 per per-sample metric measured on
                              the same samples (i.e., the NGS editing behind each flow sample), each
                              given as a column name, a (column, axis name) pair, or a dictionary of
                              {x, df, axis, graph, stat, reps, errorbar, scale, dims, width, missing}
                              (Default: None; see Note). Every metric is summarized onto the same
                              baselines as the distribution, so a row is read across the whole figure
    metrics_df (dataframe | str, optional): tidy dataframe the metrics are summarized from, 1 row per
                                            sample & replicate, carrying cols & the facet column(s)
                                            (Default: None; each metric names its own 'df')
    margins (tuple, optional): (left, right, bottom, top) margins in inches, which only apply once a
                               metric panel is added & the panels are positioned here rather than by
                               tight_layout (Default: (2.2,0.13,0.95,1.05); left holds the baseline
                               names & top the figure title over the facet titles)
    gaps (tuple, optional): (between panels, between facet rows) gaps in inches, as margins (Default: (0.29,0.75))
    x_axis (str, optional): distribution panel axis name (Default: None; the channel column name)
    x_axis_scale (str, optional): 'log' or 'linear' (Default: 'log')
    x_axis_dims (tuple, optional): distribution panel (start, end) in channel units (Default: (0,0), which autoscales)
    floor (float, optional): clip values below this before a log scale, since a compensated channel
                             holds non-positive values that log10 cannot take (Default: 1; None skips it)
    panel (tuple, optional): (width, height) in inches of 1 distribution panel, which the statistic
                             panels, metric panels & facets are sized against (Default: (6.5,7));
                             ignored when fig is given
    title (str, optional): figure title (Default: '')
    title_size (int, optional): title font size (Default: 12)
    file (str, optional): output file path (Default: None)
    show (bool, optional): show plot (Default: True)
    dpi (int, optional): figure dpi (Default: 0, which is plot.save_fig()'s default)
    transparent (bool, optional): save with a transparent background (Default: True)
    fig (Figure | SubFigure, optional): draw into this figure instead of making one, which ignores
                                        panel & leaves saving & showing to the caller (Default: None)
    **dist_kwargs: passed through to plot.dist() (i.e., palette_or_cmap, offset_bw_adjust, subplot_titles)

    Returns: (fig, axes) where axes holds the distribution panels; the statistic & metric panels sit
             beside them in fig.axes, 1 distribution panel then its statistic panel(s) per facet,
             with the metric panels added after them

    Dependencies: numpy, matplotlib, io, & plot

    Note: the figure is sized so that each distribution panel keeps `panel` whatever the panel count
    is, rather than every panel sharing a fixed figure, since a statistic or metric panel added to a
    facet would otherwise squeeze the distribution it belongs to.

    A metric panel is drawn from a per-sample dataframe rather than from the events, so it holds a
    quantity the flow channel cannot report: 1 cat() mark per baseline, a bar with its replicates by
    default, on the same ridge geometry as the statistic panel. Each metric autoscales over its own
    window across the facets, since 2 metrics on 1 scale hide whichever is smaller, & a baseline the
    metric dataframe has nothing for is marked 'missing' rather than left blank, which would read
    as 0. Adding one takes the layout out of tight_layout's hands, which cannot see panels added
    outside the gridspec, so margins & gaps position every panel instead; a caller-supplied fig is
    therefore positioned too, & should be a SubFigure so that a later save_fig() leaves it alone.
    '''
    df = io.get(pt=df) if isinstance(df, str) else df.copy()

    if cols not in df.columns:
        raise ValueError(f"cols '{cols}' is not a column! {list(df.columns)}")
    if ref is not None and not isinstance(ref, (list, tuple)):
        ref = [ref]

    specs = [_metric_spec(spec, df=metrics_df, reps=reps, width=stat_width)
             for spec in (metrics if metrics is not None else [])]
    for spec in specs: # A metric is read onto the distribution's baselines & facets, so it needs them
        missing = [col for col in (cols, facetx, facety) if col is not None and col not in spec['df'].columns]
        if missing:
            raise ValueError(f"Metric panel '{spec['x']}' is missing column(s) {missing}! "
                             f"{list(spec['df'].columns)}")

    # A compensated channel holds non-positive values that a log scale cannot take, & dropping
    # those events would quietly thin the very baselines that sit lowest.
    if x_axis_scale == 'log' and floor is not None:
        below = int((df[x] < floor).sum())
        if below:
            print(f'Floored {below:,} of {len(df):,} {x} events to {floor}')
        df[x] = df[x].clip(lower=floor)

    # 1 statistic panel, plus 1 more for the % difference; ref turns the statistic on by itself
    stat_panels = 0
    if ref is not None or stat not in (None, False):
        stat_panels += 1
    if ref is not None:
        stat_panels += 1
    ratios = [1] + [stat_width] * stat_panels + [spec['width'] for spec in specs]

    # The gMFI of a log scaled channel is what a flow plot calls its geometric mean
    if stat_axis is None:
        resolved = 'gmean' if stat in (True, 'auto') and x_axis_scale == 'log' else stat
        stat_axis = 'gMFI' if resolved == 'gmean' and x_axis_scale == 'log' else ''
    if ref_axis is None and ref is not None:
        ref_axis = f"% diff. vs {ref[0] if len(ref) == 1 else 'references'}"

    # Each facet column holds a distribution panel plus its statistic & metric panel(s), so the
    # figure grows with the panel count & the facet grid instead of the panels shrinking inside it.
    col_vals = p._facet_values(df, facetx, order=facetx_order)
    row_vals = p._facet_values(df, facety, order=facety_order)
    ncols, nrows = len(col_vals), len(row_vals)
    figsize = (panel[0] * sum(ratios) * ncols, panel[1] * nrows)

    fig, owns_fig = p._resolve_fig(fig, figsize)
    # save_fig() skips tight_layout on a figure holding subfigures, which would otherwise move the
    # gridspec panels out from under the metric panels that add_axes() keeps outside it.
    target = fig.subfigures(1, 1) if (specs and owns_fig) else fig
    drawn = list(target.axes)

    _, axes = p.dist(
        graph='half_offset', df=df, x=x,
        cols=cols, cols_order=cols_order,
        facetx=facetx, facety=facety, facetx_order=facetx_order, facety_order=facety_order,
        x_axis=x if x_axis is None else x_axis,
        x_axis_scale=x_axis_scale, x_axis_dims=x_axis_dims,
        offset_stat=stat, offset_stat_graph=stat_graph, offset_stat_width=stat_width,
        offset_stat_reps=reps, offset_stat_errorbar=stat_errorbar, offset_stat_axis=stat_axis,
        offset_stat_ref=ref, offset_stat_ref_axis='' if ref_axis is None else ref_axis,
        offset_stat_ref_paired=ref_paired,
        title=title, title_size=title_size,
        fig=target, **dist_kwargs
    )

    if specs:
        cats = p._facet_values(df, cols, order=cols_order) # The baselines, top one first
        colors = p._category_color_map(df[cols], palette_or_cmap=dist_kwargs.get('palette_or_cmap', 'colorblind'),
                                       order=cols_order, shift=dist_kwargs.get('palette_shift', 0))
        # plot.dist()'s own half-offset geometry, so a metric mark sits on the ridge it belongs to
        spacing = dist_kwargs.get('offset_spacing') or 0.5
        geometry = {'spacing': spacing,
                    'shift': dist_kwargs.get('offset_stat_shift', 0.25),
                    'height': dist_kwargs.get('offset_stat_height', 0.5),
                    'size': dist_kwargs.get('offset_stat_size', 5),
                    'edgecol': dist_kwargs.get('edgecol', 'black'),
                    'lw': dist_kwargs.get('lw', 1),
                    'alpha': dist_kwargs.get('offset_alpha', 1),
                    'errwid': dist_kwargs.get('offset_stat_errwid', 1),
                    'errcap': dist_kwargs.get('offset_stat_errcap', 3)}
        style = {'axis_size': dist_kwargs.get('x_axis_size', 12),
                 'axis_weight': dist_kwargs.get('x_axis_weight', 'bold'),
                 'axis_font': dist_kwargs.get('x_axis_font', 'Arial'),
                 'ticks_size': dist_kwargs.get('x_ticks_size', 12),
                 'ticks_font': dist_kwargs.get('x_ticks_font', 'Arial')}

        for spec in specs: # 1 summary per baseline per facet, & 1 window over all of them
            spec['stats'] = {
                (i, j): p._offset_stats(p._subset_for_facet(spec['df'], facetx=facetx, facety=facety,
                                                            c=c, r=r),
                                        x=spec['x'], cols=cols, cats=cats, stat=spec['stat'],
                                        reps=None if spec['reps'] is False else spec['reps'],
                                        errorbar=spec['errorbar'])
                for i, r in enumerate(row_vals) for j, c in enumerate(col_vals)}
            spec['dims'] = (_metric_dims(spec['stats'], spec['scale'])
                            if tuple(spec['dims']) == (0, 0) else tuple(spec['dims']))

        # dist() creates its panels row-major, 1 distribution panel then its statistic panel(s)
        # per facet column, so each facet's panels sit together in the order they were created.
        panels = [ax for ax in target.axes if ax not in drawn]
        span = 1 + stat_panels
        if len(panels) != nrows * ncols * span:
            raise RuntimeError(f'Expected {nrows * ncols * span} panels from dist(), got {len(panels)}')

        rows = []
        for i in range(nrows):
            row = []
            for j in range(ncols):
                group = panels[(i * ncols + j) * span:(i * ncols + j) * span + span]
                dist_ax = group[0]
                for spec in specs:
                    ax = target.add_axes([0, 0, 0.1, 0.1]) # Positioned by _place_panels() below
                    ax.set_ylim(*dist_ax.get_ylim())
                    if not dist_ax.get_visible(): # An empty facet has nothing to hang a metric off
                        ax.set_visible(False)
                        group.append(ax)
                        continue
                    _draw_metric_panel(ax, spec, spec['stats'][(i, j)], cats, spec['dims'], colors,
                                       geometry, style, xlabel=i == nrows - 1,
                                       xticklabels=_shows_xticklabels(dist_ax))
                    group.append(ax)
                row += group
            rows.append(row)

        _place_panels(target, rows, ratios * ncols, margins, gaps)
        if getattr(target, '_suptitle', None) is not None: # Over the facet titles, in the top margin
            target._suptitle.set_y(1 - 0.3 / (target.bbox.height / target.dpi))

    elif owns_fig:
        fig.tight_layout()
        if getattr(fig, '_suptitle', None) is not None: # Clear of the top panel, whatever its height
            top = max(ax.get_position().y1 for ax in np.ravel(axes) if ax.get_visible())
            fig._suptitle.set_y(min(0.995, top + (2.2 * title_size / 72) / fig.get_figheight()))

    if not owns_fig: # The caller saves & shows
        return fig, axes

    p._final_save_show(fig, file=file, dpi=dpi, transparent=transparent, icon='histogram', show=show)
    return fig, axes
