"""
Tests for edms.gen.io

I/O functions - all reads/writes are confined to tmp_path fixtures; nothing
touches the real filesystem outside pytest's temp area.
"""
import os
import shlex
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from edms.gen import io


# --------------------------------------------------------------------------- #
# Parsing Python literals
# --------------------------------------------------------------------------- #

def test_df_try_parse_converts_literal_strings():
    df = pd.DataFrame({"a": ["[1, 2, 3]", "hello"], "b": ["{'x': 1}", "5"]})
    out = io.df_try_parse(df)
    assert out["a"].iloc[0] == [1, 2, 3]
    assert out["a"].iloc[1] == "hello"
    assert out["b"].iloc[0] == {"x": 1}
    assert out["b"].iloc[1] == 5


def test_recursive_json_decode_nested():
    obj = {"a": '{"b": [1, 2, "x"]}', "c": "not json"}
    out = io.recursive_json_decode(obj)
    # "x" is not valid JSON so it stays a string; the outer JSON string is
    # decoded into a real dict/list structure.
    assert out == {"a": {"b": [1, 2, "x"]}, "c": "not json"}


def test_recursive_json_decode_list_of_dicts():
    obj = ['{"x": 1}', '{"y": 2}']
    out = io.recursive_json_decode(obj)
    assert out == [{"x": 1}, {"y": 2}]


# --------------------------------------------------------------------------- #
# get() / get_dir()
# --------------------------------------------------------------------------- #

def test_get_csv_round_trip(tmp_path):
    df = pd.DataFrame({"a": [1, 2], "b": ["x", "y"]})
    pt = tmp_path / "data.csv"
    df.to_csv(pt, index=False)
    out = io.get(str(pt))
    pd.testing.assert_frame_equal(out, df)


def test_get_tsv_round_trip(tmp_path):
    df = pd.DataFrame({"a": [1, 2], "b": ["x", "y"]})
    pt = tmp_path / "data.tsv"
    df.to_csv(pt, index=False, sep="\t")
    out = io.get(str(pt))
    pd.testing.assert_frame_equal(out, df)


def test_get_csv_literal_eval(tmp_path):
    df = pd.DataFrame({"a": ["[1, 2]", "[3, 4]"]})
    pt = tmp_path / "data.csv"
    df.to_csv(pt, index=False)
    out = io.get(str(pt), literal_eval=True)
    assert out["a"].iloc[0] == [1, 2]
    assert out["a"].iloc[1] == [3, 4]


def test_get_xlsx_round_trip(tmp_path):
    df1 = pd.DataFrame({"a": [1, 2]})
    df2 = pd.DataFrame({"b": [3, 4]})
    pt = tmp_path / "data.xlsx"
    with pd.ExcelWriter(pt) as writer:
        df1.to_excel(writer, sheet_name="sheet1", index=False)
        df2.to_excel(writer, sheet_name="sheet2", index=False)
    out = io.get(str(pt))
    assert set(out.keys()) == {"sheet1", "sheet2"}
    pd.testing.assert_frame_equal(out["sheet1"], df1)
    pd.testing.assert_frame_equal(out["sheet2"], df2)


def test_get_unknown_suffix_falls_back_to_csv(tmp_path):
    df = pd.DataFrame({"a": [1, 2]})
    pt = tmp_path / "data.txt"
    df.to_csv(pt, index=False)
    out = io.get(str(pt))
    pd.testing.assert_frame_equal(out, df)


def test_get_dir(tmp_path):
    pd.DataFrame({"a": [1]}).to_csv(tmp_path / "one.csv", index=False)
    pd.DataFrame({"b": [2]}).to_csv(tmp_path / "two.csv", index=False)
    (tmp_path / "ignore.txt").write_text("not a csv")
    dc = io.get_dir(str(tmp_path))
    assert set(dc.keys()) == {"one", "two"}
    assert dc["one"]["a"].iloc[0] == 1
    assert dc["two"]["b"].iloc[0] == 2


# --------------------------------------------------------------------------- #
# save() / save_dir()
# --------------------------------------------------------------------------- #

def test_save_dataframe_csv(tmp_path):
    df = pd.DataFrame({"a": [1, 2], "b": [3, 4]})
    io.save(obj=df, file=str(tmp_path / "out.csv"))
    out = pd.read_csv(tmp_path / "out.csv")
    pd.testing.assert_frame_equal(out, df)


def test_save_dataframe_isolate_cols(tmp_path):
    df = pd.DataFrame({"a": [1, 2], "b": [3, 4], "c": [5, 6]})
    io.save(obj=df, file=str(tmp_path / "out.csv"), cols=["a", "c"])
    out = pd.read_csv(tmp_path / "out.csv")
    assert list(out.columns) == ["a", "c"]


def test_save_dataframe_invalid_cols_type_raises(tmp_path):
    df = pd.DataFrame({"a": [1]})
    with pytest.raises(ValueError):
        io.save(obj=df, file=str(tmp_path / "out.csv"), cols=[1, 2])


def test_save_dataframe_tsv(tmp_path):
    df = pd.DataFrame({"a": [1], "b": [2]})
    io.save(obj=df, file=str(tmp_path / "out.tsv"))
    out = pd.read_csv(tmp_path / "out.tsv", sep="\t")
    pd.testing.assert_frame_equal(out, df)


def test_save_dataframe_xlsx(tmp_path):
    df = pd.DataFrame({"a": [1], "b": [2]})
    io.save(obj=df, file=str(tmp_path / "out.xlsx"))
    out = pd.read_excel(tmp_path / "out.xlsx")
    pd.testing.assert_frame_equal(out, df)


def test_save_dataframe_with_index(tmp_path):
    df = pd.DataFrame({"a": [1, 2]}, index=["r1", "r2"])
    io.save(obj=df, file=str(tmp_path / "out.csv"), id=True)
    out = pd.read_csv(tmp_path / "out.csv", index_col=0)
    assert list(out.index) == ["r1", "r2"]


def test_save_list_sorted(tmp_path):
    io.save(obj=[3, 1, 2], file=str(tmp_path / "out.csv"))
    content = (tmp_path / "out.csv").read_text().strip()
    assert content == "1,2,3"


def test_save_list_unsorted(tmp_path):
    io.save(obj=[3, 1, 2], file=str(tmp_path / "out.csv"), sort=False)
    content = (tmp_path / "out.csv").read_text().strip()
    assert content == "3,1,2"


def test_save_set(tmp_path):
    io.save(obj={2, 1, 3}, file=str(tmp_path / "out.csv"))
    content = (tmp_path / "out.csv").read_text().strip()
    assert content == "1,2,3"


def test_save_dict_to_xlsx(tmp_path):
    dc = {"a": pd.DataFrame({"x": [1]}), "b": pd.DataFrame({"x": [2]})}
    io.save(obj=dc, file=str(tmp_path / "out.xlsx"))
    result = pd.read_excel(tmp_path / "out.xlsx", sheet_name=None)
    assert set(result.keys()) == {"a", "b"}
    assert result["a"]["x"].iloc[0] == 1
    assert result["b"]["x"].iloc[0] == 2


def test_save_unsupported_type_raises(tmp_path):
    with pytest.raises(ValueError):
        io.save(obj=42, file=str(tmp_path / "out.csv"))


def test_save_dir(tmp_path):
    dc = {"one": pd.DataFrame({"a": [1]}), "two": pd.DataFrame({"a": [2]})}
    io.save_dir(dir=str(tmp_path), dc=dc)
    assert (tmp_path / "one.csv").exists()
    assert (tmp_path / "two.csv").exists()


def test_save_file_none_returns_without_error(tmp_path, capsys):
    # file=None -> check_outpath returns None; save() should warn
    # and return without raising.
    io.save(obj=pd.DataFrame({"a": [1]}), file=None)
    captured = capsys.readouterr()
    assert "not saved" in captured.out


# --------------------------------------------------------------------------- #
# excel_csvs()
# --------------------------------------------------------------------------- #

def test_excel_csvs(tmp_path):
    df1 = pd.DataFrame({"a": [1, 2]})
    df2 = pd.DataFrame({"b": [3, 4]})
    xlsx_pt = tmp_path / "book.xlsx"
    with pd.ExcelWriter(xlsx_pt) as writer:
        df1.to_excel(writer, sheet_name="sheet1", index=False)
        df2.to_excel(writer, sheet_name="sheet2", index=False)

    out_dir = tmp_path / "csvs"
    io.excel_csvs(str(xlsx_pt), dir=str(out_dir))

    out1 = pd.read_csv(out_dir / "sheet1.csv")
    out2 = pd.read_csv(out_dir / "sheet2.csv")
    pd.testing.assert_frame_equal(out1, df1)
    pd.testing.assert_frame_equal(out2, df2)


# --------------------------------------------------------------------------- #
# df_to_dc_txt() / dc_txt_to_df()
# --------------------------------------------------------------------------- #

def test_df_to_dc_txt_and_back_roundtrip():
    df = pd.DataFrame({"col1": [1, 2], "col2": ["a", "b"]})
    txt = io.df_to_dc_txt(df)
    assert "col1" in txt and "col2" in txt
    # dc_txt_to_df's default transpose=True is what makes the round trip
    # symmetric: df_to_dc_txt() emits {index: {col: val, ...}, ...}, and
    # transposing after ast.literal_eval puts columns back on the columns
    # axis and the original index back on the index axis.
    back = io.dc_txt_to_df(txt)
    assert list(back["col1"]) == [1, 2]
    assert list(back["col2"]) == ["a", "b"]


# --------------------------------------------------------------------------- #
# in_subs() / out_subs()
# --------------------------------------------------------------------------- #

def test_in_subs_basename(tmp_path):
    (tmp_path / "sample1.txt").write_text("a")
    (tmp_path / "sample2.txt").write_text("b")
    io.in_subs(str(tmp_path), suf=".txt")
    assert (tmp_path / "sample1" / "sample1.txt").exists()
    assert (tmp_path / "sample2" / "sample2.txt").exists()


def test_in_subs_prefix_sep(tmp_path):
    (tmp_path / "sampleA_R1.txt").write_text("a")
    (tmp_path / "sampleA_R2.txt").write_text("b")
    io.in_subs(str(tmp_path), suf=".txt", group_by="prefix", prefix_sep="_")
    assert (tmp_path / "sampleA" / "sampleA_R1.txt").exists()
    assert (tmp_path / "sampleA" / "sampleA_R2.txt").exists()


def test_in_subs_prefix_len(tmp_path):
    (tmp_path / "abcdef.txt").write_text("a")
    io.in_subs(str(tmp_path), suf=".txt", group_by="prefix", prefix_len=3)
    assert (tmp_path / "abc" / "abcdef.txt").exists()


def test_in_subs_prefix_missing_sep_and_len_raises(tmp_path):
    (tmp_path / "a.txt").write_text("x")
    with pytest.raises(ValueError):
        io.in_subs(str(tmp_path), suf=".txt", group_by="prefix", prefix_sep=None, prefix_len=None)


def test_in_subs_invalid_dir_raises():
    with pytest.raises(ValueError):
        io.in_subs("/nonexistent/dir/path/xyz", suf=".txt")


def test_out_subs(tmp_path):
    sub = tmp_path / "sub"
    sub.mkdir()
    (sub / "file1.txt").write_text("a")
    io.out_subs(str(tmp_path))
    assert (tmp_path / "file1.txt").exists()
    assert not sub.exists()


def test_out_subs_resolves_name_conflicts(tmp_path):
    (tmp_path / "file1.txt").write_text("top-level")
    sub = tmp_path / "sub"
    sub.mkdir()
    (sub / "file1.txt").write_text("nested")
    io.out_subs(str(tmp_path))
    assert (tmp_path / "file1.txt").read_text() == "top-level"
    assert (tmp_path / "file1_1.txt").read_text() == "nested"


def test_out_subs_invalid_dir_raises():
    with pytest.raises(ValueError):
        io.out_subs("/nonexistent/dir/path/xyz")


# --------------------------------------------------------------------------- #
# create_sh()
# --------------------------------------------------------------------------- #

def test_create_sh_writes_expected_content(tmp_path):
    io.create_sh(file=str(tmp_path / "job.sh"), cores=2, mem=2000, email="test@example.com")
    content = (tmp_path / "job.sh").read_text()
    assert "#!/bin/bash" in content
    assert "-n 2" in content
    assert "--mem=2000" in content
    assert "test@example.com" in content


def test_create_sh_requires_sh_extension(tmp_path):
    with pytest.raises(ValueError):
        io.create_sh(file=str(tmp_path / "job.txt"), email="test@example.com")


# --------------------------------------------------------------------------- #
# combine()
# --------------------------------------------------------------------------- #

def test_combine_concatenates_with_headers(tmp_path):
    in_dir = tmp_path / "in"
    in_dir.mkdir()
    (in_dir / "b.txt").write_text("second\n")
    (in_dir / "a.txt").write_text("first\n")
    out_dir = tmp_path / "out"

    out_path = io.combine(in_dir=str(in_dir), out_dir=str(out_dir), out_file="combined.txt")
    content = out_path.read_text()

    assert "### SOURCE_FILE: a.txt" in content
    assert "### SOURCE_FILE: b.txt" in content
    # natural-sorted: a.txt before b.txt
    assert content.index("a.txt") < content.index("b.txt")
    assert "first" in content and "second" in content


def test_combine_no_matching_files_raises(tmp_path):
    in_dir = tmp_path / "in"
    in_dir.mkdir()
    (in_dir / "irrelevant.csv").write_text("x")
    with pytest.raises(FileNotFoundError):
        io.combine(in_dir=str(in_dir), out_dir=str(tmp_path / "out"), out_file="combined.txt")


def test_combine_empty_suffixes_raises(tmp_path):
    in_dir = tmp_path / "in"
    in_dir.mkdir()
    (in_dir / "a.txt").write_text("x")
    with pytest.raises(ValueError):
        io.combine(in_dir=str(in_dir), out_dir=str(tmp_path / "out"), out_file="combined.txt", suffixes=[])


def test_combine_recursive(tmp_path):
    in_dir = tmp_path / "in"
    (in_dir / "sub").mkdir(parents=True)
    (in_dir / "top.txt").write_text("top\n")
    (in_dir / "sub" / "nested.txt").write_text("nested\n")
    out_path = io.combine(in_dir=str(in_dir), out_dir=str(tmp_path / "out"), out_file="combined.txt", recursive=True)
    content = out_path.read_text()
    assert "top" in content and "nested" in content


# --------------------------------------------------------------------------- #
# split_R1_R2()
# --------------------------------------------------------------------------- #

def test_split_r1_r2(tmp_path):
    (tmp_path / "sample_R1_001.fastq").write_text("r1")
    (tmp_path / "sample_R2_001.fastq").write_text("r2")
    (tmp_path / "other.fastq").write_text("other")
    io.split_R1_R2(str(tmp_path))
    assert (tmp_path / "R1" / "sample_R1_001.fastq").exists()
    assert (tmp_path / "R2" / "sample_R2_001.fastq").exists()
    # non-matching file untouched
    assert (tmp_path / "other.fastq").exists()


# --------------------------------------------------------------------------- #
# Directory methods
# --------------------------------------------------------------------------- #

def test_relative_paths(tmp_path):
    (tmp_path / "a.txt").write_text("x")
    sub = tmp_path / "sub"
    sub.mkdir()
    (sub / "b.txt").write_text("y")
    paths = io.relative_paths(str(tmp_path))
    assert set(paths) == {"a.txt", os.path.join("sub", "b.txt")}


def test_sorted_file_names(tmp_path):
    (tmp_path / "b.csv").write_text("x")
    (tmp_path / "a.csv").write_text("y")
    (tmp_path / "c.txt").write_text("z")
    names = io.sorted_file_names(str(tmp_path), suf=".csv")
    assert names == ["a.csv", "b.csv"]


# --------------------------------------------------------------------------- #
# create_pipeline()
# --------------------------------------------------------------------------- #

def _write_pipeline(tmp_path, rows, cols=None, name="pipeline.csv"):
    """Write a pipeline spec .csv and return its path."""
    cols = cols or ["step", "sample", "command", "scatter", "depends_on", "script",
                    "sbatch_time", "sbatch_mem", "fastq_dir", "out_dir", "n_extra_nt",
                    "save_alignments", "sh"]
    pt = tmp_path / name
    pd.DataFrame(rows, columns=cols).fillna("").to_csv(pt, index=False)
    return str(pt)


def test_create_pipeline_writes_one_script_per_scattered_sample(tmp_path):
    pt = _write_pipeline(tmp_path, [
        {"step": "trim", "command": "fastq trim",
         "sbatch_time": "0-02:00", "sbatch_mem": "10000",
         "fastq_dir": "/raw", "out_dir": "/trim", "sh": "TRUE"},
        {"step": "count", "command": "fastq signatures", "scatter": "A;B;C",
         "depends_on": "trim", "sbatch_time": "1-00:00", "sbatch_mem": "15000",
         "fastq_dir": "/trim/{sample}", "out_dir": "/count/{sample}", "sh": "TRUE"},
    ])
    out = tmp_path / "out"
    written = io.create_pipeline(pt=pt, dir=str(out), email="test@example.com")

    assert written == ["trim", "A", "B", "C"]
    for name in ["trim.sh", "A.sh", "B.sh", "C.sh", "submit.sh"]:
        assert (out / name).exists()

    # {sample} is substituted, and blank cells are omitted entirely
    b = (out / "B.sh").read_text()
    assert "--fastq_dir /trim/B" in b
    assert "--out_dir /count/B" in b
    assert "--n_extra_nt" not in b
    # Per-step SLURM settings land in the SBATCH header
    assert "-t 1-00:00" in b
    assert "--mem=15000" in b


def test_create_pipeline_boolean_and_numeric_cells(tmp_path):
    pt = _write_pipeline(tmp_path, [
        {"step": "count", "command": "fastq signatures",
         "n_extra_nt": "0", "save_alignments": "FALSE", "sh": "TRUE"},
    ])
    out = tmp_path / "out"
    io.create_pipeline(pt=pt, dir=str(out), email="test@example.com")
    text = (out / "count.sh").read_text()

    # TRUE renders the bare store_true flag
    assert "--sh" in text
    # FALSE omits the flag entirely
    assert "--save_alignments" not in text
    # A numeric 0 is a value, NOT a false-y boolean
    assert "--n_extra_nt 0" in text


def test_create_pipeline_per_sample_override(tmp_path):
    pt = _write_pipeline(tmp_path, [
        {"step": "count", "command": "fastq signatures", "scatter": "A;B",
         "sbatch_time": "1-00:00", "sbatch_mem": "15000", "n_extra_nt": "0"},
        # Override row: 'step' and 'sample' both filled, blank cells inherit
        {"step": "count", "sample": "B", "sbatch_mem": "64000", "n_extra_nt": "2"},
    ])
    out = tmp_path / "out"
    io.create_pipeline(pt=pt, dir=str(out), email="test@example.com")

    a, b = (out / "A.sh").read_text(), (out / "B.sh").read_text()
    assert "--mem=15000" in a and "--n_extra_nt 0" in a
    assert "--mem=64000" in b and "--n_extra_nt 2" in b
    # Un-overridden fields are inherited from the step row
    assert "-t 1-00:00" in a and "-t 1-00:00" in b


def test_create_pipeline_scatter_from_file(tmp_path):
    (tmp_path / "samples.txt").write_text("A\n# skip me\n\nB\n")
    pt = _write_pipeline(tmp_path, [
        {"step": "count", "command": "fastq signatures", "scatter": "@samples.txt"},
    ])
    out = tmp_path / "out"
    written = io.create_pipeline(pt=pt, dir=str(out), email="test@example.com")
    # Comments and blank lines are skipped
    assert written == ["A", "B"]


def test_create_pipeline_submit_chains_afterok_dependencies(tmp_path):
    pt = _write_pipeline(tmp_path, [
        {"step": "trim", "command": "fastq trim"},
        {"step": "split", "command": "io in", "depends_on": "trim"},
        {"step": "count", "command": "fastq signatures", "scatter": "A;B",
         "depends_on": "split"},
    ])
    out = tmp_path / "out"
    io.create_pipeline(pt=pt, dir=str(out), email="test@example.com")
    submit = (out / "submit.sh").read_text()

    # trim has no dependency; the later steps wait on the previous step's ids
    assert "sbatch --parsable trim.sh" in submit
    assert "--dependency=afterok:${trim_DEP} split.sh" in submit
    assert "--dependency=afterok:${split_DEP} A.sh" in submit
    assert "--dependency=afterok:${split_DEP} B.sh" in submit
    # Scattered steps expose all of their job ids for downstream steps
    assert 'count_DEP=$(IFS=:; echo "${count_JIDS[*]}")' in submit
    assert os.access(out / "submit.sh", os.X_OK)


def test_create_pipeline_script_column_overrides_name(tmp_path):
    pt = _write_pipeline(tmp_path, [
        {"step": "count", "command": "fastq signatures", "scatter": "A;B",
         "script": "count_{sample}"},
    ])
    out = tmp_path / "out"
    written = io.create_pipeline(pt=pt, dir=str(out), email="test@example.com")
    assert written == ["count_A", "count_B"]


@pytest.mark.parametrize("rows, match", [
    # Two scattered steps would both write A.sh / B.sh
    ([{"step": "count", "command": "fastq signatures", "scatter": "A;B"},
      {"step": "plot", "command": "fastq cat", "scatter": "A;B"}],
     "both want to write"),
    # Dependency defined later in the file
    ([{"step": "count", "command": "fastq signatures", "depends_on": "trim"},
      {"step": "trim", "command": "fastq trim"}],
     "not defined earlier"),
    # Dependency that does not exist at all
    ([{"step": "count", "command": "fastq signatures", "depends_on": "nope"}],
     "has no step row"),
    # Override pointing at a sample the step does not scatter over
    ([{"step": "count", "command": "fastq signatures", "scatter": "A"},
      {"step": "count", "sample": "ZZ"}],
     "does not scatter over"),
    # Step row with no command
    ([{"step": "trim"}], "missing a 'command'"),
    # Same step name twice
    ([{"step": "trim", "command": "fastq trim"},
      {"step": "trim", "command": "fastq trim"}], "Duplicate step"),
])
def test_create_pipeline_rejects_bad_specs(tmp_path, rows, match):
    pt = _write_pipeline(tmp_path, rows)
    with pytest.raises(ValueError, match=match):
        io.create_pipeline(pt=pt, dir=str(tmp_path / "out"), email="test@example.com")


def test_create_pipeline_requires_step_and_command_columns(tmp_path):
    pt = tmp_path / "bad.csv"
    pd.DataFrame({"stage": ["trim"]}).to_csv(pt, index=False)
    with pytest.raises(ValueError, match="'step' column"):
        io.create_pipeline(pt=str(pt), dir=str(tmp_path / "out"), email="test@example.com")

    pd.DataFrame({"step": ["trim"]}).to_csv(pt, index=False)
    with pytest.raises(ValueError, match="'command' column"):
        io.create_pipeline(pt=str(pt), dir=str(tmp_path / "out"), email="test@example.com")


def test_create_sh_cmd_and_log_prefix_are_backward_compatible(tmp_path):
    # Default: still runs the same-named python script
    io.create_sh(file=str(tmp_path / "legacy.sh"), email="test@example.com")
    assert "python legacy.py" in (tmp_path / "legacy.sh").read_text()

    # cmd= replaces the body, log_prefix= names the SLURM logs
    io.create_sh(file=str(tmp_path / "job.sh"), email="test@example.com",
                 cmd="edms fastq trim -q /raw", log_prefix="job")
    text = (tmp_path / "job.sh").read_text()
    assert "edms fastq trim -q /raw" in text
    assert "python job.py" not in text
    assert "-o job_%j.out" in text


def test_create_pipeline_dry_run_writes_nothing(tmp_path, capsys):
    pt = _write_pipeline(tmp_path, [
        {"step": "trim", "command": "fastq trim", "out_dir": "/trim"},
        {"step": "count", "command": "fastq signatures", "scatter": "A;B",
         "depends_on": "trim", "sbatch_mem": "15000", "fastq_dir": "/trim/{sample}"},
    ])
    out = tmp_path / "out"
    written = io.create_pipeline(pt=pt, dir=str(out), email="test@example.com", dry_run=True)

    # The return value still describes every job that would be created
    assert written == ["trim", "A", "B"]
    # ...but nothing reached the filesystem, not even the output directory
    assert not out.exists()

    text = capsys.readouterr().out
    assert "DRY RUN" in text
    # Each job is previewed with its resolved command and SLURM settings
    assert "trim.sh" in text and "A.sh" in text and "B.sh" in text
    assert "--fastq_dir /trim/B" in text
    assert "15000 MB" in text
    # ...along with the dependency chain that submit.sh would encode
    assert "afterok: trim" in text


def test_create_pipeline_dry_run_still_validates(tmp_path):
    # A dry run parses and validates the whole spec, so mistakes surface
    # before any files are written.
    pt = _write_pipeline(tmp_path, [
        {"step": "count", "command": "fastq signatures", "depends_on": "nope"},
    ])
    with pytest.raises(ValueError, match="has no step row"):
        io.create_pipeline(pt=pt, dir=str(tmp_path / "out"),
                           email="test@example.com", dry_run=True)


def test_create_pipeline_dry_run_matches_real_run(tmp_path):
    """The commands previewed by a dry run are the ones actually written."""
    rows = [
        {"step": "trim", "command": "fastq trim", "out_dir": "/trim", "sh": "TRUE"},
        {"step": "count", "command": "fastq signatures", "scatter": "A;B",
         "depends_on": "trim", "fastq_dir": "/trim/{sample}", "n_extra_nt": "0"},
    ]
    preview = io.create_pipeline(pt=_write_pipeline(tmp_path, rows, name="a.csv"),
                                 dir=str(tmp_path / "dry"), email="test@example.com",
                                 dry_run=True)
    real = io.create_pipeline(pt=_write_pipeline(tmp_path, rows, name="b.csv"),
                              dir=str(tmp_path / "real"), email="test@example.com")
    assert preview == real


def test_create_pipeline_hash_columns_and_rows_are_ignored(tmp_path):
    pt = _write_pipeline(
        tmp_path,
        [{"step": "count", "command": "fastq signatures", "fastq_dir": "/trim",
          "#notes": "a note for the reader, not a flag"},
         {"step": "#parked", "command": "fastq cat", "fastq_dir": "/x"}],
        cols=["step", "sample", "command", "scatter", "depends_on", "script",
              "sbatch_time", "sbatch_mem", "fastq_dir", "#notes"],
    )
    out = tmp_path / "out"
    written = io.create_pipeline(pt=pt, dir=str(out), email="test@example.com")

    # The '#' step row is skipped entirely
    assert written == ["count"]
    assert not (out / "parked.sh").exists()
    # The '#' column never reaches the command line
    text = (out / "count.sh").read_text()
    assert "--fastq_dir /trim" in text
    assert "notes" not in text
    assert "#notes" not in text


def test_create_pipeline_example_writes_template(tmp_path):
    out = tmp_path / "out"
    written = io.create_pipeline(dir=str(out), example=True)
    pt = out / io.PIPELINE_EXAMPLE
    assert pt.exists() and str(pt) == written

    # The shipped template is itself a valid spec that generates cleanly
    jobs = io.create_pipeline(pt=str(pt), dir=str(tmp_path / "gen"),
                              email="test@example.com", dry_run=True)
    assert jobs  # it produces at least one job
    # It exercises scatter, overrides and the '#' conventions
    text = pt.read_text()
    assert "{sample}" in text and "#notes" in text


def test_create_pipeline_requires_pt_without_example(tmp_path):
    with pytest.raises(ValueError, match="pt is required"):
        io.create_pipeline(dir=str(tmp_path / "out"), email="test@example.com")


# ---------------------------------------------------------------------------
# create_pipeline: the 'mkdir' column -> directory block in submit.sh
# ---------------------------------------------------------------------------

_MKDIR_COLS = ["step", "sample", "command", "scatter", "depends_on", "script", "mkdir",
               "fastq_dir", "out_dir"]


def _submit_text(tmp_path, rows, out="scripts"):
    pt = _write_pipeline(tmp_path, rows, cols=_MKDIR_COLS)
    io.create_pipeline(pt=pt, dir=str(tmp_path / out), email="test@example.com")
    return (tmp_path / out / "submit.sh").read_text()


def test_pipeline_mkdir_resolves_a_column_name_to_that_rows_value():
    vals = {"out_dir": "./work/count", "fastq_dir": "./raw"}
    assert io._pipeline_mkdir("out_dir", vals, lambda v: v) == ["./work/count"]


def test_pipeline_mkdir_treats_an_unknown_token_as_a_literal_path():
    assert io._pipeline_mkdir("./work/logs", {}, lambda v: v) == ["./work/logs"]


def test_pipeline_mkdir_mixes_column_names_and_literal_paths():
    vals = {"out_dir": "./work/count"}
    assert io._pipeline_mkdir("out_dir;./work/logs", vals, lambda v: v) == ["./work/count", "./work/logs"]


def test_pipeline_mkdir_substitutes_sample_in_both_forms():
    vals = {"out_dir": "./count/{sample}"}
    sub = lambda v: v.replace("{sample}", "A1")
    assert io._pipeline_mkdir("out_dir;./logs/{sample}", vals, sub) == ["./count/A1", "./logs/A1"]


def test_pipeline_mkdir_skips_blank_resolved_values_and_deduplicates():
    vals = {"out_dir": "./work", "dir": "", "save_dir": "./work"}
    assert io._pipeline_mkdir("out_dir;dir;save_dir", vals, lambda v: v) == ["./work"]


def test_create_pipeline_detects_paths_without_an_mkdir_column(tmp_path):
    # Path-like values are picked up on their own, so the directory block appears
    # even when nothing is declared in 'mkdir'.
    submit = _submit_text(tmp_path, [
        ["trim", "", "fastq trim", "", "", "", "", "./raw", "./work/trim"],
    ])
    directories = submit.split("---------- directories ----------")[1].split("done")[0]
    assert "./raw" in directories
    assert "./work/trim" in directories


def test_create_pipeline_writes_no_directory_block_without_any_paths(tmp_path):
    # Nothing here looks like a path, so there is nothing to create. 'basename'
    # and a bare suffix must not be mistaken for one.
    submit = _submit_text(tmp_path, [
        ["split", "", "io in", "", "", "", "", "basename", ".fastq"],
    ])
    assert "---------- directories ----------" not in submit


def test_create_pipeline_mkdir_block_runs_before_the_first_sbatch(tmp_path):
    submit = _submit_text(tmp_path, [
        ["trim", "", "fastq trim", "", "", "", "out_dir", "./raw", "./work/trim"],
    ])
    # SLURM opens the .out/.err logs at submit time, so directories must come first
    assert submit.index("---------- directories ----------") < submit.index("sbatch --parsable")
    assert submit.index('cd "$(dirname') < submit.index("---------- directories ----------")


def test_create_pipeline_creates_inputs_as_well_as_declared_outputs(tmp_path):
    submit = _submit_text(tmp_path, [
        ["trim", "", "fastq trim", "", "", "", "out_dir", "./raw", "./work/trim"],
    ])
    assert "./work/trim" in submit.split("---------- trim ----------")[0]
    # An input directory is created too, rather than left to fail the job later.
    # The trade-off is that a typo'd input becomes an empty folder, so submit.sh
    # reports every directory it had to create and the reader can spot it.
    directories = submit.split("---------- directories ----------")[1].split("done")[0]
    assert "./raw" in directories
    assert 'echo "  Created $_dir"' in submit


def test_create_pipeline_mkdir_expands_per_scattered_sample(tmp_path):
    submit = _submit_text(tmp_path, [
        ["count", "", "fastq signatures", "A1;B2", "", "", "out_dir;./logs/{sample}",
         "./work/trim/{sample}", "./work/count/{sample}"],
    ])
    directories = submit.split("---------- directories ----------")[1].split("done")[0]
    for expected in ["./work/count/A1", "./work/count/B2", "./logs/A1", "./logs/B2"]:
        assert expected in directories


def test_create_pipeline_mkdir_deduplicates_across_steps_preserving_order(tmp_path):
    submit = _submit_text(tmp_path, [
        ["trim", "", "fastq trim", "", "", "", "out_dir", "./raw", "./shared"],
        ["count", "", "fastq signatures", "", "trim", "", "out_dir", "./shared", "./shared"],
    ])
    directories = submit.split("---------- directories ----------")[1].split("done")[0]
    assert directories.count("./shared") == 1


def test_create_pipeline_mkdir_honors_an_override_row(tmp_path):
    submit = _submit_text(tmp_path, [
        ["count", "", "fastq signatures", "A1;B2", "", "", "out_dir", "", "./work/count/{sample}"],
        ["count", "B2", "", "", "", "", "./scratch/B2", "", ""],
    ])
    directories = submit.split("---------- directories ----------")[1].split("done")[0]
    assert "./work/count/A1" in directories
    assert "./scratch/B2" in directories


def test_create_pipeline_mkdir_quotes_paths_with_spaces(tmp_path):
    submit = _submit_text(tmp_path, [
        ["trim", "", "fastq trim", "", "", "", "out_dir", "./raw", "./my work/trim"],
    ])
    assert "'./my work/trim'" in submit


def test_create_pipeline_mkdir_block_is_idempotent_and_survives_set_e(tmp_path):
    """The generated block runs under `set -euo pipefail`; a missing directory makes
    `[ -d ] && continue` return non-zero, which must not abort submit.sh."""
    submit = _submit_text(tmp_path, [
        ["trim", "", "fastq trim", "", "", "", "out_dir;./logs", "./raw", "./work/trim"],
    ])
    block = submit.split("---------- directories ----------")[1].split("done")[0] + "done"
    script = tmp_path / "block.sh"
    script.write_text("set -euo pipefail\ncd " + shlex.quote(str(tmp_path)) + "\n" + block + "\n")

    first = subprocess.run(["bash", str(script)], capture_output=True, text=True)
    assert first.returncode == 0, first.stderr
    assert (tmp_path / "work" / "trim").is_dir()
    assert (tmp_path / "logs").is_dir()

    second = subprocess.run(["bash", str(script)], capture_output=True, text=True)
    assert second.returncode == 0, second.stderr
    assert "Created" not in second.stdout  # nothing left to do the second time


def test_create_pipeline_dry_run_reports_the_directories(tmp_path, capsys):
    pt = _write_pipeline(tmp_path, [
        ["trim", "", "fastq trim", "", "", "", "out_dir", "./raw", "./work/trim"],
    ], cols=_MKDIR_COLS)
    io.create_pipeline(pt=pt, dir=str(tmp_path / "scripts"), email="test@example.com", dry_run=True)
    out = capsys.readouterr().out
    assert "directories submit.sh would create" in out
    assert "./work/trim" in out
    assert not (tmp_path / "scripts").exists()


def test_create_pipeline_mkdir_is_not_passed_as_a_command_flag(tmp_path):
    pt = _write_pipeline(tmp_path, [
        ["trim", "", "fastq trim", "", "", "", "out_dir", "./raw", "./work/trim"],
    ], cols=_MKDIR_COLS)
    io.create_pipeline(pt=pt, dir=str(tmp_path / "scripts"), email="test@example.com")
    assert "--mkdir" not in (tmp_path / "scripts" / "trim.sh").read_text()


def test_bundled_example_pipeline_csv_declares_mkdir(tmp_path, capsys):
    io.create_pipeline(dir=str(tmp_path), example=True)
    capsys.readouterr()
    pt = tmp_path / io.PIPELINE_EXAMPLE
    assert "mkdir" in pd.read_csv(pt, dtype=str, keep_default_na=False).columns
    io.create_pipeline(pt=str(pt), dir=str(tmp_path / "scripts"), email="test@example.com",
                       dry_run=True)
    assert "directories submit.sh would create" in capsys.readouterr().out


# --------------------------------------------------------------------------- #
# create_pipeline() path detection
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("value, is_path", [
    ("/n/netscratch/lab/trim", True),
    ("./work/trim", True),
    ("../shared/ref", True),
    ("~/scratch/trim", True),
    # Arguments that merely contain a slash are not paths. edms pe designer's
    # pe_format and edit syntax both look like this.
    ("NNNNNNNNNNNNNNNNN/NNN[NGG]", False),
    ("(G/A)", False),
    ("spMUZ88_spMUZ89", False),
    ("basename", False),
    (".fastq", False),
])
def test_pipeline_is_path(value, is_path):
    assert io._pipeline_is_path(value) is is_path


@pytest.mark.parametrize("value, is_file", [
    ("./epegRNA_pool_signature.csv", True),
    ("/n/lab/ref.csv", True),
    ("/n/netscratch/lab/trim", False),
    ("./work/count/SAMPLE_A1", False),
    ("/n/lab/trim/", False),
])
def test_pipeline_is_file(value, is_file):
    assert io._pipeline_is_file(value) is is_file


def test_create_pipeline_creates_parent_of_an_input_file_and_reports_the_file(tmp_path):
    cols = ["step", "sample", "command", "scatter", "depends_on", "script", "mkdir",
            "df_ref", "out_dir"]
    pt = _write_pipeline(tmp_path, [
        {"step": "count", "command": "fastq signatures", "mkdir": "out_dir",
         "df_ref": "./ref/pool.csv", "out_dir": "./work/count"},
    ], cols=cols)
    out = tmp_path / "scripts"
    io.create_pipeline(pt=pt, dir=str(out), email="test@example.com")
    submit = (out / "submit.sh").read_text()

    # The file itself cannot be created, but its parent directory can be
    directories = submit.split("---------- directories ----------")[1].split("done")[0]
    assert "./ref" in directories
    assert "./ref/pool.csv" not in directories
    # ...and its absence is reported rather than silently ignored
    files = submit.split("---------- input files ----------")[1]
    assert "./ref/pool.csv" in files
    assert "input file(s) not found" in files


def test_create_pipeline_does_not_report_output_files_as_missing(tmp_path):
    cols = ["step", "sample", "command", "scatter", "depends_on", "script", "mkdir",
            "df_ref", "out_file"]
    pt = _write_pipeline(tmp_path, [
        {"step": "count", "command": "fastq signatures",
         "df_ref": "./ref.csv", "out_file": "./results/counts.csv"},
    ], cols=cols)
    out = tmp_path / "scripts"
    io.create_pipeline(pt=pt, dir=str(out), email="test@example.com")
    submit = (out / "submit.sh").read_text()

    files = submit.split("---------- input files ----------")[1]
    assert "./ref.csv" in files          # an input, expected to exist
    assert "counts.csv" not in files     # an output, written by the job
    # The output's parent is still created so the job can write into it
    directories = submit.split("---------- directories ----------")[1].split("done")[0]
    assert "./results" in directories


def test_create_pipeline_path_blocks_are_valid_shell(tmp_path):
    import subprocess
    cols = ["step", "sample", "command", "scatter", "depends_on", "script", "mkdir",
            "df_ref", "fastq_dir", "out_dir"]
    pt = _write_pipeline(tmp_path, [
        {"step": "count", "command": "fastq signatures", "scatter": "A1;B2",
         "mkdir": "out_dir", "df_ref": "./ref.csv",
         "fastq_dir": "./work/trim/{sample}", "out_dir": "./work/count/{sample}"},
    ], cols=cols)
    out = tmp_path / "scripts"
    io.create_pipeline(pt=pt, dir=str(out), email="test@example.com")
    assert subprocess.run(["bash", "-n", str(out / "submit.sh")]).returncode == 0


def test_create_pipeline_submit_creates_directories_when_run(tmp_path):
    """Run the real submit.sh end to end with sbatch stubbed, and check the effects."""
    import subprocess
    cols = ["step", "sample", "command", "scatter", "depends_on", "script", "mkdir",
            "df_ref", "fastq_dir", "out_dir"]
    pt = _write_pipeline(tmp_path, [
        {"step": "count", "command": "fastq signatures", "mkdir": "out_dir",
         "df_ref": "./ref.csv", "fastq_dir": "./deep/nested/input",
         "out_dir": "./deep/other/output"},
    ], cols=cols)
    out = tmp_path / "scripts"
    io.create_pipeline(pt=pt, dir=str(out), email="test@example.com")

    # Stub sbatch so the script runs to completion without a scheduler
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "sbatch").write_text("#!/bin/bash\necho 12345\n")
    (bin_dir / "sbatch").chmod(0o755)
    env = {**os.environ, "PATH": f"{bin_dir}:{os.environ['PATH']}"}

    done = subprocess.run(["bash", "submit.sh"], cwd=str(out), env=env,
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr

    # Parents are created all the way down, for inputs as well as outputs
    assert (out / "deep/nested/input").is_dir()
    assert (out / "deep/other/output").is_dir()
    # Each creation is reported, so a typo'd input is visible in the output
    assert "Created ./deep/nested/input" in done.stdout
    # The missing input file is reported, not invented
    assert "input file(s) not found" in done.stdout
    assert "./ref.csv" in done.stdout
    assert not (out / "ref.csv").exists()


def test_create_pipeline_submit_is_quiet_when_paths_already_exist(tmp_path):
    import subprocess
    cols = ["step", "sample", "command", "scatter", "depends_on", "script", "mkdir",
            "df_ref", "fastq_dir", "out_dir"]
    pt = _write_pipeline(tmp_path, [
        {"step": "count", "command": "fastq signatures", "mkdir": "out_dir",
         "df_ref": "./ref.csv", "fastq_dir": "./raw", "out_dir": "./counts"},
    ], cols=cols)
    out = tmp_path / "scripts"
    io.create_pipeline(pt=pt, dir=str(out), email="test@example.com")
    # Everything the .csv names already exists
    (out / "raw").mkdir(parents=True)
    (out / "counts").mkdir(parents=True)
    (out / "ref.csv").write_text("x\n")

    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "sbatch").write_text("#!/bin/bash\necho 12345\n")
    (bin_dir / "sbatch").chmod(0o755)
    env = {**os.environ, "PATH": f"{bin_dir}:{os.environ['PATH']}"}

    done = subprocess.run(["bash", "submit.sh"], cwd=str(out), env=env,
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert "Created" not in done.stdout
    assert "not found" not in done.stdout


# --------------------------------------------------------------------------- #
# FCS (flow cytometry standard)
# --------------------------------------------------------------------------- #

def _write_fcs(path, version, datatype, byteord, channels, data,
               header_offsets=True, delim=b"/", extra=()):
    """Write a minimal but spec-shaped .fcs file for round-trip testing.

    channels: list of dicts with N (+ optional S/B/R/E); data: (events, par) ndarray.
    """
    import numpy as np

    par, tot = len(channels), data.shape[0]
    endian = "<" if byteord.split(",")[0] == "1" else ">"
    kw = [("$BEGINANALYSIS", "0"), ("$ENDANALYSIS", "0"), ("$NEXTDATA", "0"),
          ("$DATATYPE", datatype), ("$MODE", "L"), ("$BYTEORD", byteord),
          ("$PAR", str(par)), ("$TOT", str(tot)), ("$CYT", "TestCyt")]
    kw += list(extra)
    fmts = []
    for i, c in enumerate(channels, start=1):
        kw += [(f"$P{i}N", c["N"]), (f"$P{i}S", c.get("S", "")),
               (f"$P{i}B", str(c["B"])), (f"$P{i}R", c.get("R", "1024")),
               (f"$P{i}E", c.get("E", "0,0"))]
        fmts.append({"I": f"{endian}u{c['B'] // 8}",
                     "F": f"{endian}f4", "D": f"{endian}f8"}[datatype])

    event_bytes = sum(c["B"] for c in channels) // 8
    offs = np.cumsum([0] + [c["B"] // 8 for c in channels[:-1]]).tolist()
    dt = np.dtype({"names": [f"c{i}" for i in range(par)], "formats": fmts,
                   "offsets": offs, "itemsize": event_bytes})
    arr = np.zeros(tot, dtype=dt)
    for i in range(par):
        arr[f"c{i}"] = data[:, i]
    payload = arr.tobytes()

    # Two passes so $BEGINDATA/$ENDDATA and the HEADER offsets agree.
    text_start = 256
    for _ in range(3):
        body = delim + delim.join(
            delim.join([k.encode(), v.encode()]) for k, v in kw) + delim
        text_end = text_start + len(body) - 1
        data_start, data_end = text_end + 1, text_end + len(payload)
        kw = [(k, v) for k, v in kw if k not in ("$BEGINDATA", "$ENDDATA")]
        kw += [("$BEGINDATA", str(data_start)), ("$ENDDATA", str(data_end))]

    f8 = lambda v: str(v).rjust(8).encode()
    header = version.ljust(6).encode() + b"    " + f8(text_start) + f8(text_end)
    header += (f8(data_start) + f8(data_end)) if header_offsets else (f8(0) + f8(0))
    header += f8(0) + f8(0)
    path.write_bytes(header + b" " * (text_start - len(header)) + body + payload)


def test_get_fcs_float32(tmp_path):
    import numpy as np
    data = np.array([[1.5, -2.25, 1e4], [0.0, 3.75, 2e4]], dtype=np.float32)
    pt = tmp_path / "floaty.fcs"
    # $P1S is empty, which is byte-identical to an escaped delimiter.
    _write_fcs(pt, "FCS3.1", "F", "1,2,3,4",
               [{"N": "FSC-A", "S": "", "B": 32, "R": "262144"},
                {"N": "SSC-A", "S": "ssc", "B": 32, "R": "262144"},
                {"N": "FITC-A", "S": "GFP", "B": 32, "R": "262144"}], data)

    df = io.get(str(pt))
    assert list(df.columns) == ["FSC-A", "SSC-A", "FITC-A"]
    assert np.allclose(df.values, data)
    assert df.attrs["fcs_version"] == "FCS3.1"
    assert df.attrs["fcs"]["$CYT"] == "TestCyt"
    assert df.attrs["fcs_channels"][2]["$PnS"] == "GFP"


def test_get_fcs_integer_mask_and_log_amp(tmp_path):
    import numpy as np
    # 1724 overflows $PnR=1024, so the high bits are masked off to 700.
    data = np.array([[1023, 512], [0, 1724]], dtype=np.uint16)
    pt = tmp_path / "ints.fcs"
    _write_fcs(pt, "FCS3.0", "I", "1,2,3,4",
               [{"N": "FSC-H", "S": "fwd", "B": 16, "R": "1024"},
                {"N": "FL1-H", "S": "fl1", "B": 16, "R": "1024", "E": "4,1"}], data)

    df = io.get(str(pt))
    assert np.allclose(df["FSC-H"], [1023, 0])
    assert np.allclose(df["FL1-H"], [10 ** (4 * 512 / 1024), 10 ** (4 * 700 / 1024)])

    raw = io.get(str(pt), transform=False)
    assert np.allclose(raw["FL1-H"], [512, 700])


def test_get_fcs_big_endian_mixed_widths_and_begindata(tmp_path):
    import numpy as np
    data = np.array([[65535, 100000], [1, 2]], dtype=np.uint32)
    pt = tmp_path / "mixed.fcs"
    # HEADER data offsets are 0, so $BEGINDATA/$ENDDATA must be used instead.
    _write_fcs(pt, "FCS2.0", "I", "4,3,2,1",
               [{"N": "A", "S": "a", "B": 16, "R": "65536"},
                {"N": "B", "S": "b", "B": 32, "R": "262144"}],
               data, header_offsets=False)

    df = io.get(str(pt))
    assert np.allclose(df.values, data)
    assert df.attrs["fcs_version"] == "FCS2.0"


def test_get_fcs_duplicate_and_escaped_delimiter(tmp_path):
    import numpy as np
    data = np.array([[1.0, 2.0]], dtype=np.float32)
    pt = tmp_path / "dup.fcs"
    _write_fcs(pt, "FCS3.1", "F", "1,2,3,4",
               [{"N": "Time", "S": "t", "B": 32, "R": "0"},
                {"N": "Time", "S": "t", "B": 32, "R": "0"}], data,
               delim=b"|", extra=[("$COM", "Test||Cyt")])

    df = io.get(str(pt))
    assert list(df.columns) == ["Time", "Time.1"]
    assert df.attrs["fcs"]["$COM"] == "Test|Cyt"


def test_get_fcs_bad_file_raises(tmp_path):
    pt = tmp_path / "nope.fcs"
    pt.write_bytes(b"not an fcs file at all, just some bytes" * 3)
    with pytest.raises(ValueError):
        io.get(str(pt))


def test_get_dir_fcs(tmp_path):
    import numpy as np
    a = np.array([[1.0], [2.0]], dtype=np.float32)
    b = np.array([[3.0]], dtype=np.float32)
    ch = [{"N": "X", "S": "x", "B": 32, "R": "0"}]
    _write_fcs(tmp_path / "a.fcs", "FCS3.1", "F", "1,2,3,4", ch, a)
    (tmp_path / "sub").mkdir()
    _write_fcs(tmp_path / "sub" / "b.fcs", "FCS3.1", "F", "1,2,3,4", ch, b)
    (tmp_path / "ignore.csv").write_text("x\n1\n")

    dc = io.get_dir(str(tmp_path), suf=".fcs")
    assert set(dc) == {"a"}
    assert np.allclose(dc["a"]["X"], [1.0, 2.0])
    assert dc["a"].attrs["fcs"]["$PAR"] == "1"

    dc = io.get_dir(str(tmp_path), suf=".fcs", recursive=True)
    assert set(dc) == {"a", os.path.join("sub", "b")}
    assert np.allclose(dc[os.path.join("sub", "b")]["X"], [3.0])


def test_get_fcs_nextdata_reads_first_dataset_and_warns(tmp_path, capsys):
    """A file holding more than 1 dataset reads its first and says the rest went unread."""
    import numpy as np
    data = np.array([[1.0, 2.0], [3.0, 4.0]], dtype=np.float32)
    pt = tmp_path / "multi.fcs"
    _write_fcs(pt, "FCS3.1", "F", "1,2,3,4",
               [{"N": "FSC-A", "B": 32}, {"N": "SSC-A", "B": 32}], data,
               extra=(("$NEXTDATA", "98304"),))

    df = io.get(str(pt))
    out = capsys.readouterr().out
    assert "$NEXTDATA/98304" in out and "only the first" in out
    # The first dataset still reads in full rather than being refused outright.
    assert df.shape == (2, 2)
    assert np.allclose(df.values, data)


def test_get_fcs_nextdata_zero_is_quiet(tmp_path, capsys):
    """$NEXTDATA/0 is the ordinary single-dataset case and must not warn."""
    import numpy as np
    data = np.array([[1.0], [2.0]], dtype=np.float32)
    pt = tmp_path / "single.fcs"
    _write_fcs(pt, "FCS3.1", "F", "1,2,3,4", [{"N": "FSC-A", "B": 32}], data)

    io.get(str(pt))
    assert "$NEXTDATA" not in capsys.readouterr().out


# --------------------------------------------------------------------------- #
# Real NovoCyte/NovoExpress export (skipped when the data is not on this machine)
# --------------------------------------------------------------------------- #

PEGO9_FCS = Path(
    "~/Downloads/Analysis/Flow/MUZ360_361_362/flow/FCS/261202_MUZ360_D5_PEGO9/EFP/E201-1.fcs"
).expanduser()


def _read_fcs_minimal(path):
    """The inline reader the PEGO9 notebook validated against NovoExpress's own gated output.

    Deliberately independent of io.read_fcs(): it hardcodes what these exports are known to be
    (FCS3.1, $DATATYPE/F, $BYTEORD/1,2,3,4, every $PnB 32) so the general reader is checked
    against something that does not share its code.
    """
    import numpy as np

    with open(path, "rb") as f:
        hdr = f.read(58)
        tb, te = int(hdr[10:18]), int(hdr[18:26])
        f.seek(tb)
        txt = f.read(te - tb + 1).decode("utf-8", "replace")
        parts = txt[1:].split(txt[0])
        kv = dict(zip(parts[0::2], parts[1::2]))
        npar, tot = int(kv["$PAR"]), int(kv["$TOT"])
        db, de = int(kv["$BEGINDATA"]), int(kv["$ENDDATA"])
        f.seek(db)
        raw = f.read(de - db + 1)
    arr = np.frombuffer(raw, dtype="<f4", count=npar * tot).reshape(tot, npar).copy()
    return kv, [kv[f"$P{i}N"] for i in range(1, npar + 1)], arr


@pytest.mark.skipif(not PEGO9_FCS.exists(), reason="PEGO9 .fcs export is not on this machine")
def test_get_fcs_matches_novoexpress_export():
    """io.get() reproduces the notebook's inline reader on a real NovoExpress export."""
    import numpy as np

    kv, channels, arr = _read_fcs_minimal(PEGO9_FCS)
    df = io.get(str(PEGO9_FCS))

    assert list(df.columns) == channels
    assert len(df) == int(kv["$TOT"])          # $TOT is the gated subset, not the acquired total
    assert np.array_equal(df.to_numpy(), arr.astype(np.float64))
    assert df.attrs["fcs"]["$TOT"] == kv["$TOT"]
    assert df.attrs["fcs"]["$SMNO"] == kv["$SMNO"]

    # The mCherry+ gate recovered from the recorded NovoExpress percentages.
    mcherry = df["Y586-A"].to_numpy()
    assert len(mcherry) == 5024
    assert 100 * (mcherry > 21531.0).sum() / len(mcherry) == pytest.approx(48.4275, abs=1e-3)

    # $SPILLOVER is written but is the identity, so compensation is a no-op on these files.
    from edms.bio import fcs as bio_fcs
    matrix = bio_fcs.spillover(df)
    assert np.allclose(matrix.to_numpy(), np.eye(len(matrix)))
