"""
Tests for src/edms/scripts/autocomplete.sh

The script edits a shell rc file, so every test drives it with
AUTOCOMPLETE_RC_FILE and AUTOCOMPLETE_SHELL pointed at tmp_path: the user's
real ~/.bashrc and ~/.zshrc are never opened.

What is being pinned down is the bug this script was rewritten to prevent.
The line argcomplete's own docs suggest,

    eval "$(register-python-argcomplete edms)"

resolves through PATH at shell start, which happens before any
`conda activate`, so it is not found: completion silently never works and
every shell -- including the non-interactive ones SLURM starts -- prints
"command not found" into its log.
"""
import os
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "src" / "edms" / "scripts" / "autocomplete.sh"
RPA = shutil.which("register-python-argcomplete")

pytestmark = pytest.mark.skipif(
    RPA is None,
    reason="register-python-argcomplete is not on PATH in this environment",
)


def run(rc_file, shell="zsh", expect_ok=True):
    """run(): invoke the installer against a throwaway rc file"""
    env = {**os.environ,
           "AUTOCOMPLETE_RC_FILE": str(rc_file),
           "AUTOCOMPLETE_SHELL": shell}
    proc = subprocess.run(["bash", str(SCRIPT)], env=env,
                          capture_output=True, text=True)
    if expect_ok:
        assert proc.returncode == 0, proc.stderr
    return proc


def completion_lines(rc_file):
    """completion_lines(): every line that registers argcomplete for edms"""
    return [ln for ln in rc_file.read_text().splitlines()
            if "register-python-argcomplete" in ln and " edms)" in ln]


def test_writes_an_absolute_path_not_a_bare_command(tmp_path):
    rc = tmp_path / ".zshrc"
    rc.write_text("# conda initialize\n")
    run(rc)
    line, = completion_lines(rc)
    # the whole point: no reliance on PATH at shell-start time
    assert RPA in line
    assert not line.lstrip().startswith('eval "$(register-python-argcomplete')


def test_line_is_guarded_so_a_missing_binary_is_silent(tmp_path):
    # bash, so the rc holds only the guarded line: zsh's compinit is not a
    # bash builtin and would be the thing printing to stderr, not the guard
    rc = tmp_path / ".bashrc"
    rc.write_text("")
    run(rc, shell="bash")
    line, = completion_lines(rc)
    assert line.startswith("[ -x ")

    # sourcing it with the binary gone must stay quiet and not fail the shell
    broken = tmp_path / "broken_rc"
    broken.write_text(rc.read_text().replace(RPA, str(tmp_path / "gone")))
    proc = subprocess.run(["bash", "-c", f"source {broken}; echo alive"],
                          capture_output=True, text=True)
    assert proc.returncode == 0
    assert "alive" in proc.stdout
    assert proc.stderr == ""


def test_replaces_a_hand_written_bare_line(tmp_path):
    rc = tmp_path / ".zshrc"
    rc.write_text('# conda initialize\n'
                  'eval "$(register-python-argcomplete edms)"\n'
                  'export EDMS="/somewhere"\n')
    run(rc)
    assert len(completion_lines(rc)) == 1
    assert 'eval "$(register-python-argcomplete edms)"' not in rc.read_text()
    assert 'export EDMS="/somewhere"' in rc.read_text()


def test_rerunning_does_not_stack_duplicates(tmp_path):
    rc = tmp_path / ".zshrc"
    rc.write_text("")
    for _ in range(3):
        run(rc)
    assert len(completion_lines(rc)) == 1
    assert rc.read_text().count("autoload -U compinit") == 1


def test_bash_and_zsh_get_their_own_dialect(tmp_path):
    for shell in ("bash", "zsh"):
        rc = tmp_path / f".{shell}rc"
        rc.write_text("")
        run(rc, shell=shell)
        line, = completion_lines(rc)
        assert f"-s {shell}" in line
    # compinit is a zsh thing only
    assert "compinit" not in (tmp_path / ".bashrc").read_text()
    assert "compinit" in (tmp_path / ".zshrc").read_text()


def test_generated_line_actually_registers_completion(tmp_path):
    rc = tmp_path / ".bashrc"
    rc.write_text("")
    run(rc, shell="bash")
    proc = subprocess.run(["bash", "-c", f"source {rc}; complete -p edms"],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    assert "edms" in proc.stdout
