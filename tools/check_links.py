#!/usr/bin/env python3
"""Every relative link in the documentation leads to a file, and no file links a private repository."""
from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parents[1]
HISTORICAL_LINKS = Path(__file__).with_name("historical_links.txt")
PRIVATE = tuple("github.com/muellerberndt/" + name for name in ("openwave", "oph-meta", "oph-models"))
LIMIT = 8 * 1024 * 1024
LINK = re.compile(r"""\]\(\s*<?([^)\s>]+)>?(?:\s+"[^"]*")?\s*\)|(?:href|src)="([^"]+)\"""")
FENCE = re.compile(r"^(```|~~~).*?^\1", re.M | re.S)


def tracked(root: Path = ROOT) -> list[str]:
    listed = subprocess.run(["git", "ls-files", "-z"], cwd=root, capture_output=True, check=True).stdout
    return [name for name in listed.decode().split("\0") if name]


def broken(text: str, folder: Path, root: Path = ROOT) -> list[str]:
    out = []
    for match in LINK.finditer(FENCE.sub("", text)):
        target = match.group(1) or match.group(2)
        if re.match(r"[a-z][a-z0-9+.-]*:|#|//|\{", target, re.I):
            continue
        path = unquote(target.split("#", 1)[0].split("?", 1)[0])
        place = root / path.lstrip("/") if path.startswith("/") else folder / path
        if path and not place.exists():
            out.append(target)
    return out


def main() -> int:
    problems = []
    historical = set(HISTORICAL_LINKS.read_text(encoding="utf-8").splitlines())
    inherited = set()
    for name in tracked():
        path = ROOT / name
        if not path.is_file() or path.stat().st_size > LIMIT:
            continue
        data = path.read_bytes()
        low = data.lower()
        problems += [f"{name}: links the private {target}" for target in PRIVATE
                     if re.search(re.escape(target).encode() + rb"(?![\w-])", low)]
        if name.endswith(".md") and not name.startswith("evidence/custody/"):
            for target in broken(data.decode("utf-8"), path.parent):
                issue = f"{name}: no file at {target}"
                if issue in historical:
                    inherited.add(issue)
                else:
                    problems.append(issue)
    if problems:
        print("\n".join(problems))
    elif inherited:
        print(f"links: all current checks passed, with {len(inherited)} documented historical exceptions")
    else:
        print("links: every relative link leads to a file")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
