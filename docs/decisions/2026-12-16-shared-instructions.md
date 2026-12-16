# Shared contributor instructions

**Context.** Several tools work on the same numerical code in separate worktrees.
Local exclusions previously hid instructions from a new checkout.

**Decision.** Track AGENTS.md and .agents/skills. Import instructions through CLAUDE.md
and link .claude/skills to the same directory. Transfer per-commit handoffs as local files.

**Why.** One reviewed change reaches every tool. A separate checkout can build and
verify the precise revision while the author retains local run data.

**Alternatives.** Per-tool copies drift. Committing current status makes branches
disagree. A shared writable worktree makes measurements hard to attribute.
