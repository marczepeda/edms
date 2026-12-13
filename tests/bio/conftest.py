"""Builders shared by the bio tests.

NrbfWriter emits the handful of MS-NRBF records a .NET BinaryFormatter writes for a
NovoExpress template, so edms.bio.nrbf and the .nct reader in edms.bio.fcs can be tested
against streams built here rather than against a vendor file.
"""
import struct

import pytest

# Primitive type enums, as MS-NRBF numbers them
BOOL, BYTE, DOUBLE, INT32, SINGLE, STRING = 1, 2, 6, 8, 11, 18

# Binary type enums
_PRIMITIVE, _STRING, _OBJECT = 0, 1, 2

_PACK = {BOOL: '?', BYTE: 'B', DOUBLE: 'd', INT32: 'i', SINGLE: 'f'}


def lps(text: str) -> bytes:
    """a length-prefixed UTF-8 string, the length written 7 bits per byte"""
    raw = text.encode('utf-8')
    n, out = len(raw), bytearray()
    while True:
        byte = n & 0x7f
        n >>= 7
        out.append(byte | (0x80 if n else 0))
        if not n:
            break
    return bytes(out) + raw


def i32(n: int) -> bytes:
    return struct.pack('<i', n)


class NrbfWriter:
    """Builds one MS-NRBF stream; .bytes() closes it with a MessageEnd record.

    A member is given as (name, spec), where spec is one of
      ('prim', code, value)  an inline primitive
      ('str', text)          a string, or None for a null
      ('ref', object id)     a reference to another record
      ('null',)              a null
    """

    def __init__(self, root: int=1, library: str='Vendor, Version=1.0.0.0'):
        self.b = bytearray()
        self.b += b'\x00' + i32(root) + i32(-1) + i32(1) + i32(0)
        self.library = 2
        self.b += b'\x0c' + i32(self.library) + lps(library)
        self._next = 1000            # well clear of the ids a test picks by hand

    def oid(self) -> int:
        self._next += 1
        return self._next

    def klass(self, oid: int, name: str, members: list) -> int:
        """ClassWithMembersAndTypes: the definition, then one value per member"""
        self.b += b'\x05' + i32(oid) + lps(name) + i32(len(members))
        for member, _ in members:
            self.b += lps(member)
        for _, spec in members:                     # the member types, then their extra info
            self.b += bytes([_PRIMITIVE if spec[0] == 'prim'
                             else _STRING if spec[0] == 'str' else _OBJECT])
        for _, spec in members:
            if spec[0] == 'prim':
                self.b += bytes([spec[1]])
        self.b += i32(self.library)
        for _, spec in members:
            self._value(spec)
        return oid

    def string(self, oid: int, text: str) -> int:
        self.b += b'\x06' + i32(oid) + lps(text)
        return oid

    def object_array(self, oid: int, specs: list) -> int:
        self.b += b'\x10' + i32(oid) + i32(len(specs))
        for spec in specs:
            self._value(spec)
        return oid

    def primitive_array(self, oid: int, code: int, values: list) -> int:
        self.b += b'\x0f' + i32(oid) + i32(len(values)) + bytes([code])
        for v in values:
            self.b += struct.pack('<' + _PACK[code], v)
        return oid

    def binary_array(self, oid: int, code: int, values: list) -> int:
        """a BinaryArray of primitives, the record BinaryFormatter uses for a typed array"""
        self.b += b'\x07' + i32(oid) + bytes([0]) + i32(1) + i32(len(values)) + bytes([7, code])
        for v in values:
            self.b += struct.pack('<' + _PACK[code], v)
        return oid

    def nulls(self, count: int) -> None:
        self.b += (b'\x0d' + bytes([count])) if count < 256 else (b'\x0e' + i32(count))

    def _value(self, spec) -> None:
        kind = spec[0]
        if kind == 'prim':
            code, value = spec[1], spec[2]
            self.b += lps(value) if code == STRING else struct.pack('<' + _PACK[code], value)
        elif kind == 'str':
            if spec[1] is None:
                self.b += b'\x0a'
            else:
                self.string(self.oid(), spec[1])
        elif kind == 'ref':
            self.b += b'\x09' + i32(spec[1])
        elif kind == 'null':
            self.b += b'\x0a'
        else:
            raise ValueError(f'unknown member spec {spec!r}')

    def bytes(self) -> bytes:
        return bytes(self.b) + b'\x0b'


@pytest.fixture
def nrbf_writer():
    return NrbfWriter


# --------------------------------------------------------------------------- #
# A miniature NovoExpress template
# --------------------------------------------------------------------------- #
# {stain: FLChannelID}, the handful a template of this shape needs
TEMPLATE_DYES = {'FSC': -2, 'SSC': -1, 'FITC': 1, 'APC': 6, 'PE': 14}

# {NovoExpress channel: (FLChannelID, stain)}
TEMPLATE_CHANNELS = {'FSC-H': (-2, 'FSC'), 'FSC-A': (-2, 'FSC'), 'SSC-H': (-1, 'SSC'),
                     'RL1-H': (6, 'APC'), 'BL1-A': (1, 'FITC'), 'YL1-A': (14, 'PE'),
                     'Count': (0, None)}


def write_template(path, gates: list, dyes: dict=None) -> str:
    """Write a .nct-shaped stream holding the gates described.

    Each gate is a dict of
      name, label      what NovoExpress calls the gate and the plot it is drawn on
      parent           the gate it cuts, by name, or None for the root population
      x, y             its plot's channels, as TEMPLATE_CHANNELS names them
      x_scale, y_scale 1 linear, 2 log, 3 logicle
      pts              a polygon's vertices, or
      span             a marker's (start, end) on the x channel
    """
    w = NrbfWriter()
    dyes = TEMPLATE_DYES if dyes is None else dyes
    for dye, cid in dyes.items():
        w.klass(w.oid(), 'NovoCyte.ExpClass.FLChannel',
                [('_id', ('ref', w.klass(w.oid(), 'NovoCyte.ExpClass.FLChannelID',
                                         [('value__', ('prim', INT32, cid))]))),
                 ('_dye', ('str', dye))])

    params = {}
    for channel, (cid, _) in TEMPLATE_CHANNELS.items():
        params[channel] = w.klass(w.oid(), 'NovoCyte.ExpClass.Parameter',
                                  [('_name', ('str', channel)),
                                   ('_flChannelID', ('ref', w.klass(
                                       w.oid(), 'NovoCyte.ExpClass.FLChannelID',
                                       [('value__', ('prim', INT32, cid))])))])

    def axis(channel, scale):
        return w.klass(w.oid(), 'NovoCyte.ExpClass.PlotAxis',
                       [('_parameter', ('ref', params[channel])),
                        ('_transform', ('ref', w.klass(w.oid(), 'NovoCyte.ExpClass.Transform',
                                                       [('value__', ('prim', INT32, scale))])))])

    named = {'All': w.klass(w.oid(), 'NovoCyte.ExpClass.Gate',   # the root population draws nothing
                            [('_name', ('str', 'All')), ('_drawObject', ('null',))])}
    for gate in gates:                              # parent before child, so a plot can cite one
        plot = w.klass(w.oid(), 'NovoCyte.ExpClass.Plot',
                       [('_axisX', ('ref', axis(gate['x'], gate.get('x_scale', 1)))),
                        ('_axisY', ('ref', axis(gate['y'], gate.get('y_scale', 1)))),
                        ('_gate', ('ref', named[gate.get('parent') or 'All']))])
        members = [('DrawObject+name', ('str', gate['label'])),
                   ('DrawObject+_plot', ('ref', plot))]
        if 'pts' in gate:
            shape = 'DrawTools.DrawPolyLine'
            items = w.object_array(w.oid(), [('ref', w.klass(
                w.oid(), 'System.Drawing.PointF',
                [('x', ('prim', SINGLE, x)), ('y', ('prim', SINGLE, y))])) for x, y in gate['pts']])
            members.append(('_pointArray', ('ref', w.klass(
                w.oid(), 'System.Collections.Generic.List`1[[System.Drawing.PointF]]',
                [('_items', ('ref', items)), ('_size', ('prim', INT32, len(gate['pts'])))]))))
        else:
            shape = 'DrawTools.DrawHLine'
            start, end = gate['span']
            for side, value in (('DrawLine+_startDataPoint', start), ('DrawLine+_endDataPoint', end)):
                members.append((side, ('ref', w.klass(w.oid(), 'System.Drawing.PointF',
                                                      [('x', ('prim', SINGLE, value)),
                                                       ('y', ('prim', SINGLE, 0.0))]))))
        draw = w.klass(w.oid(), shape, members)
        named[gate['name']] = w.klass(w.oid(), 'NovoCyte.ExpClass.Gate',
                                      [('_name', ('str', gate['name'])),
                                       ('_drawObject', ('ref', draw))])

    path = str(path)
    with open(path, 'wb') as fh:
        fh.write(w.bytes())
    return path


@pytest.fixture
def novo_template():
    return write_template


# The three polygons and two markers of a NovoExpress experiment of the shape edms reads
TEMPLATE_GATES = [
    {'name': 'P1', 'label': 'P1', 'parent': None, 'x': 'FSC-H', 'y': 'SSC-H',
     'pts': [[1e6, 1e5], [6e6, 1e5], [6e6, 2e6], [1e6, 2e6]]},
    {'name': 'Singlet', 'label': 'P2', 'parent': 'P1', 'x': 'FSC-H', 'y': 'FSC-A',
     'pts': [[1e6, 5e5], [6e6, 4e6], [6e6, 6e6], [1e6, 1.5e6]]},
    {'name': 'Doublet', 'label': 'P4', 'parent': 'P1', 'x': 'FSC-H', 'y': 'FSC-A',
     'pts': [[1e6, 2e6], [6e6, 7e6], [6e6, 9e6], [1e6, 3e6]]},
    {'name': 'APC- (Singlet)', 'label': 'P3', 'parent': 'Singlet', 'x': 'FSC-H', 'y': 'RL1-H',
     'y_scale': 3, 'pts': [[1e6, 1e2], [6e6, 1e2], [6e6, 1e4], [1e6, 1e4]]},
    {'name': 'EGFP+', 'label': 'M6', 'parent': 'APC- (Singlet)', 'x': 'BL1-A', 'y': 'Count',
     'x_scale': 2, 'span': (25000.0, 1.6e7)},
    {'name': 'mCherry+', 'label': 'M7', 'parent': 'APC- (Singlet)', 'x': 'YL1-A', 'y': 'Count',
     'x_scale': 3, 'span': (21000.0, 1.6e7)},
]
