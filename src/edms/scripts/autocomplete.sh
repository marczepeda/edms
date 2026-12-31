#!/usr/bin/env bash
#
# Install shell completion for this package's CLI.
#
# What this writes is deliberately NOT the line argcomplete's own docs suggest:
#
#     eval "$(register-python-argcomplete edms)"
#
# That resolves register-python-argcomplete through PATH when the shell starts,
# which is before any `conda activate`, so it is not found.  Completion then
# silently never works, and every shell prints "command not found" -- including
# the non-interactive ones SLURM starts, where it lands at the top of each job
# log.  Worse, whether it works at all depends on where in the rc file the line
# happens to sit relative to the conda block, which is luck.
#
# So resolve the absolute path once, here, at install time, and write a guarded
# line that cannot depend on PATH order.
#
# Environment overrides, used by the tests:
#   AUTOCOMPLETE_RC_FILE  write here instead of ~/.bashrc or ~/.zshrc
#   AUTOCOMPLETE_SHELL    'bash' or 'zsh' instead of reading $SHELL
set -euo pipefail

CLI_COMMAND="edms"
MARKER="# ${CLI_COMMAND} completion, written by ${CLI_COMMAND} autocomplete.sh"

# The interpreter that owns this CLI is the one running the install, so take
# the path from here rather than trusting PATH later.
RPA="$(command -v register-python-argcomplete || true)"
if [[ -z "$RPA" ]]; then
    echo "register-python-argcomplete is not on PATH." >&2
    echo "Activate the environment ${CLI_COMMAND} is installed in, then re-run." >&2
    exit 1
fi

SHELL_TYPE="${AUTOCOMPLETE_SHELL:-$(basename "${SHELL:-}")}"
case "$SHELL_TYPE" in
    bash) RC_FILE="${AUTOCOMPLETE_RC_FILE:-$HOME/.bashrc}" ;;
    zsh)  RC_FILE="${AUTOCOMPLETE_RC_FILE:-$HOME/.zshrc}"  ;;
    *) echo "Unsupported shell: ${SHELL_TYPE:-unset}" >&2; exit 1 ;;
esac
touch "$RC_FILE"

# zsh resolves completions through compinit; argcomplete's zsh output needs it
if [[ "$SHELL_TYPE" == "zsh" ]] && ! grep -q "compinit" "$RC_FILE"; then
    printf '\nautoload -U compinit && compinit\n' >> "$RC_FILE"
    echo "Added compinit to $RC_FILE"
fi

# Re-running updates the path in place.  Drop every earlier registration for
# this CLI -- the ones this script wrote and any hand-written bare line -- so a
# rebuilt environment does not leave a stale path behind a working one.
# The CLI is always the last argument, so " <cli>)" identifies both the bare
# line from argcomplete's docs and the guarded one this script writes, whatever
# flags sit in between.
TMP="$(mktemp)"
awk -v rpa="register-python-argcomplete" -v cli=" $CLI_COMMAND)" -v marker="$MARKER" '
    index($0, rpa) && index($0, cli) { next }
    index($0, marker)                { next }
    NF  { blank = 0 }
    !NF { blank++ }
    blank < 2
' "$RC_FILE" > "$TMP"
# command substitution eats trailing newlines, so the block below is always
# separated by exactly one blank line however many removals just happened
printf '%s\n' "$(cat "$TMP")" > "$RC_FILE"
rm -f "$TMP"

# -s picks argcomplete's shell dialect; without it zsh gets bash-shaped output
cat >> "$RC_FILE" <<EOF

$MARKER
[ -x "$RPA" ] && eval "\$("$RPA" -s $SHELL_TYPE $CLI_COMMAND)"
EOF

echo "Wrote $CLI_COMMAND completion to $RC_FILE"
echo "  using $RPA"
echo "Run: source $RC_FILE"
