"""
Tests for edms.bio.nrbf

Covers the MS-NRBF records a .NET BinaryFormatter stream is made of: the 7-bit string
lengths, the class definitions that carry their member names and types, the values written
inline against the ones written as records, arrays in each of the three shapes, the
references that let one object be written once and cited afterwards, and the runs of nulls
that stand in for several members at a time.

Covers what parse() hands back -- a flat {object id: object} table, because the graphs are
cyclic -- and what resolve() does walking it: references replaced by the objects themselves,
and a path that comes back to an id it has already been through cut off with __cycle__
rather than followed forever.

The streams are built by NrbfWriter in conftest.py rather than taken from a vendor file.
"""
import struct

import pytest

from edms.bio import nrbf

from conftest import INT32, SINGLE, STRING, lps


# --------------------------------------------------------------------------- #
# primitives and strings
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize('text', ['', 'P1', 'APC- (Singlet)', 'x' * 200, 'long', 'µ·°'])
def test_a_string_is_read_back_whatever_its_length_needs(nrbf_writer, text):
    text = 'y' * 20000 if text == 'long' else text          # past a 2 byte length prefix
    w = nrbf_writer()
    w.string(101, text)
    assert nrbf.parse(w.bytes()).objects[101] == text


@pytest.mark.parametrize('n, prefix', [(5, [0x05]), (200, [0xc8, 0x01]), (20000, [0xa0, 0x9c, 0x01])])
def test_a_length_is_written_7_bits_at_a_time(n, prefix):
    assert list(lps('a' * n)[:len(prefix)]) == prefix


def test_a_string_length_that_never_ends_is_refused():
    bad = b'\x00' + struct.pack('<iiii', 1, -1, 1, 0) + b'\x06' + struct.pack('<i', 7) + b'\xff' * 8
    with pytest.raises(ValueError, match='7-bit'):
        nrbf.parse(bad)


def test_the_members_written_inline_come_back_as_python_scalars(nrbf_writer):
    w = nrbf_writer()
    w.klass(101, 'Vendor.Thing', [('count', ('prim', INT32, -7)), ('level', ('prim', SINGLE, 0.5)),
                                  ('label', ('prim', STRING, 'ok'))])
    got = nrbf.parse(w.bytes()).objects[101]['members']
    assert (got['count'], got['level'], got['label']) == (-7, 0.5, 'ok')


# --------------------------------------------------------------------------- #
# classes, references and nulls
# --------------------------------------------------------------------------- #
def test_a_class_comes_back_named_with_its_members(nrbf_writer):
    w = nrbf_writer()
    w.klass(101, 'NovoCyte.ExpClass.Gate', [('_name', ('str', 'P1')), ('_id', ('prim', INT32, 1))])
    obj = nrbf.parse(w.bytes()).objects[101]
    assert obj['__class__'] == 'NovoCyte.ExpClass.Gate'
    assert set(obj['members']) == {'_name', '_id'}


def test_an_object_written_once_is_cited_by_the_others(nrbf_writer):
    w = nrbf_writer()
    w.string(101, 'shared')
    w.klass(102, 'Vendor.A', [('to', ('ref', 101))])
    w.klass(103, 'Vendor.B', [('to', ('ref', 101))])
    stream = nrbf.parse(w.bytes())
    assert stream.objects[102]['members']['to'] == {'__ref__': 101}
    assert nrbf.resolve(stream.objects[103]['members']['to'], stream.objects) == 'shared'


def test_a_null_member_comes_back_as_none(nrbf_writer):
    w = nrbf_writer()
    w.klass(101, 'Vendor.Thing', [('_drawObject', ('null',)), ('_name', ('str', None))])
    assert nrbf.parse(w.bytes()).objects[101]['members'] == {'_drawObject': None, '_name': None}


def test_a_run_of_nulls_fills_the_members_it_stands_for(nrbf_writer):
    w = nrbf_writer()
    w.b += b'\x05' + struct.pack('<i', 101) + lps('Vendor.Thing') + struct.pack('<i', 4)
    for name in ('a', 'b', 'c', 'd'):
        w.b += lps(name)
    w.b += bytes([2, 2, 2, 2]) + struct.pack('<i', w.library)
    w.nulls(3)                                                 # 3 members in 1 record
    w.string(w.oid(), 'last')
    got = nrbf.parse(w.bytes()).objects[101]['members']
    assert [got['a'], got['b'], got['c']] == [None, None, None]
    assert nrbf.resolve(got['d'], nrbf.parse(w.bytes()).objects) == 'last'


def test_a_second_object_of_a_class_reuses_its_definition(nrbf_writer):
    """ClassWithId: the class is defined once and the members follow on their own"""
    w = nrbf_writer()
    w.klass(101, 'System.Drawing.PointF', [('x', ('prim', SINGLE, 1.0)), ('y', ('prim', SINGLE, 2.0))])
    w.b += b'\x01' + struct.pack('<ii', 102, 101) + struct.pack('<ff', 3.0, 4.0)
    objs = nrbf.parse(w.bytes()).objects
    assert objs[102]['__class__'] == 'System.Drawing.PointF'
    assert (objs[102]['members']['x'], objs[102]['members']['y']) == (3.0, 4.0)


def test_a_class_id_used_before_it_is_defined_is_refused(nrbf_writer):
    w = nrbf_writer()
    w.b += b'\x01' + struct.pack('<ii', 102, 999)
    with pytest.raises(ValueError, match='before it is defined'):
        nrbf.parse(w.bytes())


# --------------------------------------------------------------------------- #
# arrays
# --------------------------------------------------------------------------- #
def test_an_array_of_objects_keeps_its_order(nrbf_writer):
    w = nrbf_writer()
    w.object_array(101, [('str', 'a'), ('str', 'b'), ('null',)])
    assert nrbf.resolve({'__ref__': 101}, nrbf.parse(w.bytes()).objects) == ['a', 'b', None]


def test_an_array_of_primitives_comes_back_as_numbers(nrbf_writer):
    w = nrbf_writer()
    w.primitive_array(101, SINGLE, [1.5, -2.5, 0.0])
    assert nrbf.parse(w.bytes()).objects[101] == {'__array__': [1.5, -2.5, 0.0]}


def test_a_typed_array_is_read_the_same_way(nrbf_writer):
    """BinaryArray, which BinaryFormatter uses where the element type is written out"""
    w = nrbf_writer()
    w.binary_array(101, INT32, [4, 5, 6])
    assert nrbf.parse(w.bytes()).objects[101] == {'__array__': [4, 5, 6]}


# --------------------------------------------------------------------------- #
# parse(), read() and resolve()
# --------------------------------------------------------------------------- #
def test_the_header_says_which_object_the_stream_is_about(nrbf_writer):
    w = nrbf_writer(root=101)
    w.string(101, 'root')
    assert nrbf.parse(w.bytes()).root == 101


def test_read_takes_the_same_stream_off_disk(nrbf_writer, tmp_path):
    w = nrbf_writer()
    w.string(101, 'from disk')
    path = tmp_path / 'stream.bin'
    path.write_bytes(w.bytes())
    assert nrbf.read(str(path)).objects[101] == 'from disk'


def test_resolve_follows_a_chain_into_plain_dicts(nrbf_writer):
    w = nrbf_writer()
    inner = w.klass(101, 'Vendor.Inner', [('value', ('prim', INT32, 42))])
    w.klass(102, 'Vendor.Outer', [('inner', ('ref', inner))])
    stream = nrbf.parse(w.bytes())
    assert nrbf.resolve({'__ref__': 102}, stream.objects) == {
        '__class__': 'Vendor.Outer',
        'inner': {'__class__': 'Vendor.Inner', 'value': 42}}


def test_resolve_stops_where_a_graph_points_back_at_itself(nrbf_writer):
    """a gate's plot cites the gate, so resolve() has to cut the loop rather than follow it"""
    w = nrbf_writer()
    w.klass(101, 'Vendor.Gate', [('plot', ('ref', 102))])
    w.klass(102, 'Vendor.Plot', [('gate', ('ref', 101))])
    got = nrbf.resolve({'__ref__': 101}, nrbf.parse(w.bytes()).objects)
    assert got['plot']['gate'] == {'__cycle__': 101}


def test_resolve_gives_back_what_is_not_a_reference_untouched():
    assert nrbf.resolve(5, {}) == 5
    assert nrbf.resolve(None, {}) is None


def test_a_record_the_reader_does_not_know_is_refused(nrbf_writer):
    w = nrbf_writer()
    w.b += bytes([21])                                          # MethodCall
    with pytest.raises(ValueError, match='unsupported MS-NRBF record 21'):
        nrbf.parse(w.bytes())


def test_a_stream_that_ends_mid_value_is_refused(nrbf_writer):
    w = nrbf_writer()
    w.klass(101, 'Vendor.Thing', [('count', ('prim', INT32, 1))])
    with pytest.raises(ValueError, match='ends inside a value'):
        nrbf.parse(bytes(w.b)[:-2])
