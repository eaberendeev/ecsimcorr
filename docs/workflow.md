# Author and reviewer

Authors use a GitHub issue or PR and the commit history for status. Start with `git status -sb`,
`git log -5 --oneline`, `git worktree list`, `gh issue list` and `gh pr list`.
Keep one purpose per branch. The author edits a topic worktree. The reviewer uses a
different tool and model in a detached worktree. The default pair here is Codex and
Agy (Gemini). They exchange files only.

## Author

1. Run `python3 scripts/work.py start` once for a new task. Fill .work/current.md.
   Resume existing work by reading that file. Each template command overwrites its target.
2. Run the [relevant checks](testing.md). Commit only the intended changes locally.
   Confirm `git diff --check master...HEAD` and inspect `git status -sb`.
3. Run `python3 scripts/work.py handoff`. Fill .work/handoff.md with the base SHA,
   scope, reproduction commands, actual results, evidence, limitations and review focus.
   Preserve earlier responses when refreshing the handoff for another round.
4. From the author root prepare the isolated review at that exact commit.

```bash
git worktree add --detach ../beren-review HEAD
python3 scripts/work.py send ../beren-review
```

Ignored files are local to a worktree. The script copies the handoff, checks both
revisions and names the report using the URL-encoded branch (slash becomes %2F).

## Reviewer

Open only the review worktree. Read AGENTS.md, .work/handoff.md and the
[review skill](../.agents/skills/review/SKILL.md). Run your own checks and write the
report to the exact path given by the handoff. No source edits, commits, pushes or chat.
For a CLI session place the following instruction in .work/request.txt in that worktree.

```text
Read AGENTS.md and .work/handoff.md, execute the review skill, and write the requested report.
```

Run `agy models` to identify a Gemini model, then from the review root run
`agy --model "$GEMINI_MODEL" --mode accept-edits -p "$(cat .work/request.txt)" >.work/session.log 2>&1`
with GEMINI_MODEL set to that ID. Verify a report exists, tests really ran,
and `git status --short` has no source changes. The session log is local tool output.

The report includes the full reviewed SHA, commands, results, limitations, verdict
and a short PR summary. Use one row per issue.

| Severity | File:line | Evidence and consequence | Suggested fix | Author response |
| --- | --- | --- | --- | --- |
| Blocker / Should fix / Note | path:line | observed vs expected | specific change | Fixed with SHA / Disagree with reason |

## Close the loop

From the author root run `python3 scripts/work.py collect ../beren-review` before
advancing the branch. Read the report and answer each issue in the handoff. Fix or
explain disagreement. For round two check the review worktree is clean, switch it
to the new detached SHA, update the handoff commit, evidence and responses, then
send again. Replace the previous report. After two rounds the human decides.

Use the [PR template](../.github/pull_request_template.md). The human posts the final
summary as a PR comment, or explicitly authorizes that action. Do not publish local
notes. Update current.md and promote durable results to [findings](findings/) and
[decisions](decisions/). Keep raw runs and temporary review files outside Git.
