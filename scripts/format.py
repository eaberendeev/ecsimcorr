"""Format selected project C++ files. With no paths, select working changes."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
CLANG_FORMAT_VERSION = "21.1.8"


def hook_paths(event):
    args = event.get("tool_input") or event.get("toolCall", {}).get("args", {})
    if isinstance(args, str):
        args = json.loads(args)
    for key in ("file_path", "path", "TargetFile", "target_file", "filePath", "file"):
        if args.get(key):
            yield args[key]
            return
    if event.get("tool_name") == "apply_patch":
        yield from re.findall(r"^\*\*\* (?:Update File|Add File|Move to): (.+)$",
                              args.get("command", ""), re.MULTILINE)


def changed(base):
    for command in (["diff", "--name-only", "--diff-filter=ACMR", "-z", base, "--", "srcBeren"],
                    ["ls-files", "-z", "--others", "--exclude-standard", "--", "srcBeren"]):
        names = subprocess.check_output(["git", *command], cwd=ROOT)
        for name in names.split(b"\0"):
            if name:
                yield ROOT / os.fsdecode(name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="report differences without writing")
    parser.add_argument("--base", default="HEAD", help="Git revision for change detection")
    parser.add_argument("--hook", action="store_true", help="read a post-edit event on stdin")
    parser.add_argument("paths", nargs="*")
    args = parser.parse_args()
    if args.hook:
        event = json.load(sys.stdin)
        paths = [Path(event.get("cwd") or ROOT) / p for p in hook_paths(event)]
    else:
        paths = args.paths or changed(args.base)
    files = set()
    for path in paths:
        file = Path(path).resolve()
        if (file.is_file() and (ROOT / "srcBeren") in file.parents
                and "3rd_party" not in file.parts and file.suffix in {".cpp", ".cc", ".h", ".hpp"}):
            files.add(file)
    if not files:
        return
    tool = shutil.which("clang-format-21") or shutil.which("clang-format")
    version = subprocess.check_output([tool, "--version"], text=True).strip() if tool else ""
    if not re.search(r"\bversion " + re.escape(CLANG_FORMAT_VERSION) + r"(?:\s|$)", version):
        raise SystemExit(f"Install clang-format {CLANG_FORMAT_VERSION} for project C++ files "
                         f"(found {version or 'no clang-format'})")
    flags = ["--dry-run", "--Werror"] if args.check else ["-i"]
    sys.exit(subprocess.call([tool, *flags, *sorted(files)]))


if __name__ == "__main__":
    main()
