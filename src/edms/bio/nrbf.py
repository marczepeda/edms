'''
Module: nrbf.py
Author: Marc Zepeda
Created: 2026-12-13
Description: .NET Remoting Binary Format (MS-NRBF) streams

Usage:
[Reading a stream]
- read(): parse an MS-NRBF file into its object table
- parse(): parse MS-NRBF bytes into its object table
- resolve(): follow the references of one object into plain dicts, lists and scalars

Notes:
A .NET BinaryFormatter stream is a flat list of records: class definitions carrying
their member names and types, then one value per member, with anything shared written
once and referred to by id afterwards. parse() keeps that flat table ({object id:
object}) because the graphs are cyclic - a child points back at its parent - and
resolve() walks it on demand, stopping wherever the path repeats an id.

A class instance comes back as {'__class__': name, 'members': {...}}, an array as
{'__array__': [...]}, and a reference as {'__ref__': id}; resolve() replaces the
references with the objects themselves and a repeat with {'__cycle__': id}.

NovoExpress writes its .nct templates in this format, which is what edms.bio.fcs
reads them with. Only the records BinaryFormatter emits for such a template are
implemented; a stream using method calls (records 21 and 22) raises ValueError.
'''
# Import packages
import struct

# Record types that end a stream or carry no value of their own
_HEADER, _END = 0, 11

# {primitive type enum: (struct format, width in bytes)} for the fixed-width primitives
_PRIMITIVE = {1: ('?', 1), 2: ('B', 1), 6: ('d', 8), 7: ('h', 2), 8: ('i', 4), 9: ('q', 8),
              10: ('b', 1), 11: ('f', 4), 12: ('q', 8), 13: ('q', 8), 14: ('H', 2),
              15: ('I', 4), 16: ('Q', 8)}

# Binary type enums whose member type carries extra information
_EXTRA_BYTE = (0, 7)        # Primitive, PrimitiveArray: a primitive type enum
_EXTRA_NAME = 3             # SystemClass: the class name
_EXTRA_CLASS = 4            # Class: the class name and the library it lives in


class _Cursor:
    '''Reads the primitives of an MS-NRBF stream in order'''

    def __init__(self, buf: bytes):
        self.b, self.i = buf, 0

    def byte(self) -> int:
        v = self.b[self.i]
        self.i += 1
        return v

    def int32(self) -> int:
        return struct.unpack_from('<i', self.b, self._advance(4))[0]

    def _advance(self, n: int) -> int:
        i = self.i
        self.i += n
        if self.i > len(self.b):
            raise ValueError(f'MS-NRBF stream ends inside a value at byte {i}')
        return i

    def string(self) -> str:
        '''a length-prefixed UTF-8 string, the length written 7 bits per byte'''
        n, shift = 0, 0
        while True:
            c = self.byte()
            n |= (c & 0x7f) << shift
            if not c & 0x80:
                break
            shift += 7
            if shift > 35:
                raise ValueError('MS-NRBF string length is not 7-bit encoded')
        return self.b[self._advance(n):self.i].decode('utf-8', 'replace')

    def primitive(self, code: int):
        if code == 18:                                      # String
            return self.string()
        if code == 3:                                       # Char, 1 UTF-8 code point
            lead = self.b[self.i]
            n = 1 if lead < 0x80 else 2 if lead < 0xe0 else 3 if lead < 0xf0 else 4
            return self.b[self._advance(n):self.i].decode('utf-8', 'replace')
        if code == 5:                                       # Decimal, written as a string
            return self.string()
        if code == 17:                                      # Null
            return None
        if code not in _PRIMITIVE:
            raise ValueError(f'unsupported MS-NRBF primitive type {code} at byte {self.i}')
        fmt, n = _PRIMITIVE[code]
        return struct.unpack_from('<' + fmt, self.b, self._advance(n))[0]


class Stream:
    '''One parsed MS-NRBF stream: .objects is {object id: object} and .root its entry point'''

    def __init__(self, data: bytes):
        self.c = _Cursor(data)
        self.objects = {}
        self.root = None
        self._classes = {}          # metadata id -> (name, member names, member types)
        while self.c.i < len(self.c.b):
            rec = self.c.byte()
            if rec == _END:
                break
            self._record(rec)

    # ---- type descriptors ------------------------------------------------
    def _member_types(self, count: int) -> list:
        c = self.c
        kinds = [c.byte() for _ in range(count)]
        out = []
        for k in kinds:
            if k in _EXTRA_BYTE:
                out.append((k, c.byte()))
            elif k == _EXTRA_NAME:
                out.append((k, c.string()))
            elif k == _EXTRA_CLASS:
                out.append((k, (c.string(), c.int32())))
            else:
                out.append((k, None))
        return out

    def _class_info(self) -> tuple:
        c = self.c
        oid, name, n = c.int32(), c.string(), c.int32()
        return oid, name, [c.string() for _ in range(n)]

    # ---- records ---------------------------------------------------------
    def _record(self, rec: int):
        c = self.c
        if rec == _HEADER:                                  # SerializationHeader
            self.root = c.int32()
            c.int32(), c.int32(), c.int32()
            return None
        if rec == 12:                                       # BinaryLibrary
            c.int32(), c.string()
            return None
        if rec == 6:                                        # BinaryObjectString
            oid = c.int32()
            self.objects[oid] = c.string()
            return {'__ref__': oid}
        if rec == 9:                                        # MemberReference
            return {'__ref__': c.int32()}
        if rec == 10:                                       # ObjectNull
            return None
        if rec == 13:                                       # ObjectNullMultiple256
            return {'__nulls__': c.byte()}
        if rec == 14:                                       # ObjectNullMultiple
            return {'__nulls__': c.int32()}
        if rec == 8:                                        # MemberPrimitiveTyped
            return c.primitive(c.byte())
        if rec in (1, 2, 3, 4, 5):
            return self._class(rec)
        if rec == 15:                                       # ArraySinglePrimitive
            oid, n = c.int32(), c.int32()
            code = c.byte()
            self.objects[oid] = {'__array__': [c.primitive(code) for _ in range(n)]}
            return {'__ref__': oid}
        if rec in (16, 17):                                 # ArraySingleObject, ArraySingleString
            oid, n = c.int32(), c.int32()
            self.objects[oid] = {'__array__': self._values([(2, None)] * n)}
            return {'__ref__': oid}
        if rec == 7:                                        # BinaryArray
            return self._array()
        raise ValueError(f'unsupported MS-NRBF record {rec} at byte {c.i}')

    def _class(self, rec: int):
        c = self.c
        if rec == 1:                                        # ClassWithId, reusing a definition
            oid, meta = c.int32(), c.int32()
            if meta not in self._classes:
                raise ValueError(f'MS-NRBF class id {meta} is used before it is defined')
            name, names, types = self._classes[meta]
        else:
            oid, name, names = self._class_info()
            types = self._member_types(len(names)) if rec in (4, 5) else [(2, None)] * len(names)
            if rec in (3, 5):
                c.int32()                                   # the library the class lives in
            self._classes[oid] = (name, names, types)
        obj = {'__class__': name, 'members': {}}
        self.objects[oid] = obj                             # before the members, which may point back
        obj['members'] = dict(zip(names, self._values(types)))
        return {'__ref__': oid}

    def _array(self):
        c = self.c
        oid, kind, rank = c.int32(), c.byte(), c.int32()
        lengths = [c.int32() for _ in range(rank)]
        if kind in (3, 4, 5):                               # the offset flavours carry lower bounds
            [c.int32() for _ in range(rank)]
        t = c.byte()
        extra = (c.byte() if t in _EXTRA_BYTE else c.string() if t == _EXTRA_NAME
                 else (c.string(), c.int32()) if t == _EXTRA_CLASS else None)
        n = 1
        for length in lengths:
            n *= length
        vals = ([c.primitive(extra) for _ in range(n)] if t == 7
                else self._values([(t, extra)] * n))
        self.objects[oid] = {'__array__': vals}
        return {'__ref__': oid}

    def _values(self, types: list) -> list:
        '''1 value per member, expanding the runs of nulls that stand in for several'''
        c, out = self.c, []
        for kind, extra in types:
            if len(out) >= len(types):
                break
            if kind == 0:                                   # a primitive is written inline
                out.append(c.primitive(extra))
                continue
            v = self._record(c.byte())
            if isinstance(v, dict) and '__nulls__' in v:
                out.extend([None] * v['__nulls__'])
            else:
                out.append(v)
        return out[:len(types)]


def parse(data: bytes) -> Stream:
    '''
    parse(): parse MS-NRBF bytes into its object table

    Parameters:
    data (bytes): the serialized stream

    Dependencies: struct
    '''
    return Stream(data)


def read(file: str) -> Stream:
    '''
    read(): parse an MS-NRBF file into its object table

    Parameters:
    file (str): path to the file

    Dependencies: struct
    '''
    with open(file, 'rb') as fh:
        return Stream(fh.read())


def resolve(node, objects: dict, seen: set=None, depth: int=0):
    '''
    resolve(): follow the references of one object into plain dicts, lists and scalars

    Parameters:
    node: the object, reference or scalar to walk
    objects (dict): the object table resolve() looks references up in
    seen (set, optional): the object ids already on this path (Default: none)
    depth (int, optional): how far resolve() has walked, stopping at 60 (Default: 0)

    Dependencies: none
    '''
    if depth > 60:
        return {'__deep__': depth}
    seen = seen or set()
    if isinstance(node, dict) and '__ref__' in node:
        oid = node['__ref__']
        if oid in seen:
            return {'__cycle__': oid}
        return resolve(objects.get(oid), objects, seen | {oid}, depth + 1)
    if isinstance(node, dict) and '__array__' in node:
        return [resolve(v, objects, seen, depth + 1) for v in node['__array__']]
    if isinstance(node, dict) and '__class__' in node:
        return {'__class__': node['__class__'],
                **{k: resolve(v, objects, seen, depth + 1) for k, v in node['members'].items()}}
    return node
