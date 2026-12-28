---
name: review
description: Independently review a Beren3D change at a recorded commit and report findings through files.
---
1. Read AGENTS.md then .work/handoff.md. Verify the SHA with `git rev-parse HEAD`.
   Inspect `git diff BASE HEAD`. Use a separate worktree and a different tool/model.
2. Build from AGENTS.md and independently run relevant tests. Record counts and commands.
   Reject empty selections, unexplained tolerance changes and references fitted to the result.
3. For numerical changes check a numbered equation against source, staggering, units, boundary
   fluxes and invariants. Require documented deviations. Check names and flow for a physicist.
4. Inspect hot loops for new allocations, string keys, maps and virtual calls. Require matched
   timings and an independent correctness check. Flag unexplained exceptions to AGENTS.md.
5. Write only the report named in the handoff and disposable build/test output. Include the
   full SHA, checks, limitations and verdict. Each issue needs severity (Blocker, Should fix,
   Note), file:line, evidence and remedy. Never edit source or send chat feedback.
6. Recheck each response once. Escalate unresolved issues after round two. Leave a PR summary
   in the report for the human to post or for an explicitly authorized GitHub action.
