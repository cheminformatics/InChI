# InChI in Rust

All project guidance lives in AGENTS.md (shared with other agents); edit it
there, not here.

@AGENTS.md

## Claude Code specifics

- `.claude/settings.json` pre-approves validation commands (`cargo fmt/clippy/test/build`,
  `scripts/ci_diff.sh`, `bash -n`, read-only `git`, `gh run list/view/watch -R cheminformatics/InChI`)
  and denies `git push --force`, `gh pr merge`, `gh release edit`, `gh repo edit` and `cargo publish`.
  Personal overrides go in `.claude/settings.local.json` (ignored by Git).
- A PostToolUse hook (`.claude/hooks/lint-cargo.sh`) runs rustfmt in check mode on every `.rs` file and
  `bash -n` / ShellCheck on every shell script you edit; fix what it reports.
- Run `scripts/gate.sh` (about 40 minutes) and the whole-file runs with the Bash tool's background mode.
- Unlike chembience, this port keeps AI attribution on purpose: commits end with the
  `Co-Authored-By:` trailer and pull request descriptions with the "Generated with Claude Code" line the
  harness gives, and the README says upfront that Claude wrote the port. Do not blank the `attribution` settings.
