#!/usr/bin/env bash
# Claude Code PostToolUse hook (Edit|Write): lint an edited Rust or shell file.
#
# Reads the hook JSON from stdin. For a *.rs file it runs rustfmt in check mode; for a shell
# script it runs `bash -n` and, when installed, ShellCheck at warning severity. Findings go to
# stderr with exit code 2 so the agent sees and fixes them; every other file passes silently.
set -uo pipefail

file="$(python3 -c '
import json, sys
try:
    data = json.load(sys.stdin)
except ValueError:
    sys.exit(0)
inp = data.get("tool_input") or {}
resp = data.get("tool_response") or {}
print(inp.get("file_path") or resp.get("filePath") or "")
')" || exit 0

[[ -n "$file" && -f "$file" ]] || exit 0
case "$file" in
  */target/*|*/target-port/*|*/.git/*) exit 0 ;;
esac

if [[ "$file" == *.rs ]]; then
  if ! out="$(rustfmt --edition 2021 --check "$file" 2>&1)"; then
    printf 'rustfmt reports differences in %s (run cargo fmt):\n%s\n' "$file" "$out" | head -40 >&2
    exit 2
  fi
  exit 0
fi

if [[ "$file" != *.sh ]] && ! grep -qE '^#!.*\b(ba)?sh\b' < <(head -n 1 "$file"); then
  exit 0
fi
if ! syntax="$(bash -n "$file" 2>&1)"; then
  printf 'bash -n found syntax errors in %s:\n%s\n' "$file" "$syntax" >&2
  exit 2
fi
if command -v shellcheck >/dev/null 2>&1; then
  if ! findings="$(shellcheck -S warning -e SC1091 "$file" 2>&1)"; then
    printf 'ShellCheck found issues in %s:\n%s\n' "$file" "$findings" >&2
    exit 2
  fi
fi
exit 0
