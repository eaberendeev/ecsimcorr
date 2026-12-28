"""Overwrite local session notes or transfer a review between worktrees."""
import argparse
from pathlib import Path
import shutil
import subprocess
from urllib.parse import quote

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / ".work"


def git(root, *args):
    return subprocess.check_output(["git", *args], cwd=root, text=True).strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["start", "handoff", "send", "collect"])
    parser.add_argument("reviewer", nargs="?", type=Path, help="review worktree for send/collect")
    args = parser.parse_args()
    branch = git(ROOT, "branch", "--show-current")
    if not branch:
        parser.error("Run from the author's topic branch")
    sha = git(ROOT, "rev-parse", "HEAD")
    review = Path("reviews") / (quote(branch, safe="") + ".md")
    (WORK / "reviews").mkdir(parents=True, exist_ok=True)
    handoff = WORK / "handoff.md"
    if args.action == "start":
        (WORK / "current.md").write_text(
            f"# {branch}\n\n## Task\n\n## Done\n\n## Next\n\n## Blockers\n")
    elif args.action == "handoff":
        handoff.write_text(f"# Review {branch}\n\nCommit {sha}\nReport .work/{review}\n\n"
                           "## Change and base SHA\n\n## Verification commands and results\n\n"
                           "## Review focus\n\n## Known limitations\n\n## Responses\n")
    else:
        if not args.reviewer or args.reviewer.resolve() == ROOT:
            parser.error("Provide a separate review worktree")
        other = args.reviewer.resolve()
        if Path(git(other, "rev-parse", "--show-toplevel")) != other:
            parser.error("Provide the review worktree root")
        if git(other, "rev-parse", "HEAD") != sha or f"Commit {sha}" not in handoff.read_text().splitlines():
            parser.error("Author, handoff and review commit must agree")
        target = other / ".work"
        if args.action == "send":
            if git(other, "status", "--porcelain", "--untracked-files=no"):
                parser.error("Review worktree has tracked edits")
            (target / "reviews").mkdir(parents=True, exist_ok=True)
            shutil.copyfile(handoff, target / "handoff.md")
        else:
            if sha not in (target / review).read_text():
                parser.error("Missing reviewed SHA in report")
            shutil.copyfile(target / review, WORK / review)
            print(WORK / review)


if __name__ == "__main__":
    main()
