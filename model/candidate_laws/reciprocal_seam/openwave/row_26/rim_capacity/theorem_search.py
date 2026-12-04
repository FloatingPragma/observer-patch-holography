"""Index gravity declarations, named paper statements, and their in-repository import closure."""

import argparse
from collections import defaultdict, deque
import json
import posixpath
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[6]
ANCHOR = "1f2ac14609d0e4946acb008fa4898380a71cbf0e"
TOPIC = re.compile(
    r"Einstein|gravitation|gravity|gravito.?electr|Newtonian|Newton.{0,14}(coupling|constant|limit)|"
    r"small.?ball|fixed.{0,6}volume|area.{0,8}deficit|entropy.{0,8}stationar|proper.{0,6}volume|"
    r"rest.?frame.{0,10}stress|null.{0,8}balance|universal.{0,8}coupling|geodesic.?deviation|"
    r"curvature|tidal|holographic.{0,12}area|active.{0,7}mass|inverse.?square",
    re.I,
)
DECL = re.compile(
    r"(?m)^[ \t]*(?:@\[[^\]\n]+\][ \t]*)*(?:(?:private|protected|noncomputable)\s+)*(?:theorem|lemma)\s+([^\s:{(]+)"
)
STMT = re.compile(
    r"\\begin\{(?:theorem|proposition|corollary|lemma)\}(?:\[([^\]]+)\])?"
)
IMPORT = re.compile(r"(?m)^\s*import[ \t]+([^\n/-]+)")


def search(revision):
    ls = subprocess.check_output(
        ["git", "ls-tree", "-r", "--name-only", revision], cwd=ROOT, text=True
    ).splitlines()
    files = [f for f in ls if f.endswith((".lean", ".tex"))]
    raw = subprocess.check_output(
        ["git", "cat-file", "--batch"],
        cwd=ROOT,
        input="".join(f"{revision}:{f}\n" for f in files).encode(),
    )
    texts = {}
    offset = 0
    for f in files:
        end = raw.index(b"\n", offset)
        n = int(raw[offset:end].split()[-1])
        texts[f] = raw[end + 1 : end + n + 1].decode(errors="replace")
        offset = end + n + 2
    direct = {f for f, s in texts.items() if TOPIC.search(f) or TOPIC.search(s)}
    short = defaultdict(set)
    for f in files:
        parts = f.removesuffix(".lean").split("/")
        if f.endswith(".lean"):
            for i in range(len(parts)):
                short[".".join(parts[i:])].add(f)
    closure = set(direct)
    queue = deque(sorted(direct))
    while queue:
        f = queue.popleft()
        deps = set()
        if f.endswith(".lean"):
            for line in IMPORT.findall(texts[f]):
                for name in line.split():
                    deps.update(short.get(name, ()))
        else:
            for name in re.findall(r"\\(?:input|include)\{([^{}]+)\}", texts[f]):
                target = name if name.endswith(".tex") else name + ".tex"
                for parent in (posixpath.dirname(f), "paper", "flagship", ""):
                    candidate = posixpath.normpath(posixpath.join(parent, target))
                    if candidate in texts:
                        deps.add(candidate)
        for dep in sorted(deps - closure):
            closure.add(dep)
            queue.append(dep)
    results = {}
    for f in sorted(closure):
        s = texts[f]
        patterns = DECL if f.endswith(".lean") else STMT
        results[f] = [
            {"line": s.count("\n", 0, m.start()) + 1, "name": m.group(1) or "(unnamed)"}
            for m in patterns.finditer(s)
        ]
    summary = {
        "revision": revision,
        "lean_files_examined": sum(f.endswith(".lean") for f in files),
        "tex_files_examined": sum(f.endswith(".tex") for f in files),
        "direct_matching_files": len(direct),
        "lean_and_tex_with_import_closure": len(closure),
        "theorem_declarations_in_indexed_lean_files": sum(
            len(v) for f, v in results.items() if f.endswith(".lean")
        ),
        "paper_statement_environments_in_indexed_tex_files": sum(
            len(v) for f, v in results.items() if f.endswith(".tex")
        ),
    }
    return summary, results


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--full", action="store_true")
    cli.add_argument("--revision", default=ANCHOR)
    args = cli.parse_args()
    stats, results = search(args.revision)
    print(
        json.dumps(
            {"summary": stats, "files": results} if args.full else stats, indent=2
        )
    )
