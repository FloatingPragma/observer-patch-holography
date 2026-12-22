"""Check compiled theorem numbers, formal source declarations and evidence bindings."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import unicodedata

ROOT = Path(__file__).resolve().parent.parent
DEFAULT = Path(__file__).with_name("GRAVITY_THEOREMS.json")


def compact(value):
    return "".join(c.lower() for c in unicodedata.normalize("NFKC", value) if c.isalnum())


def included_labels(paper, bound):
    """Collect labels only from the paper and its reachable, bound TeX inputs."""
    pending = [paper]
    visited = set()
    labels = set()
    while pending:
        source = pending.pop()
        if source in visited:
            continue
        if source.relative_to(ROOT).as_posix() not in bound:
            raise ValueError(f"Unbound TeX input: {source}")
        visited.add(source)
        body = re.sub(r"(?<!\\)%[^\n]*", "", source.read_text())
        labels.update(re.findall(r"\\label\{([^}]+)\}", body))
        for name in re.findall(r"\\(?:input|include)\{([^}]+)\}", body):
            path = Path(name)
            if not path.suffix:
                path = path.with_suffix(".tex")
            # The papers support builds from their own directory or the RER
            # root. Conditional branches can refer to the same file by both.
            for base in (paper.parent, source.parent, paper.parent.parent):
                candidate = (base / path).resolve()
                if candidate.is_file():
                    pending.append(candidate)
                    break
    return labels


def check(manifest):
    data = json.loads(manifest.read_text())
    lean_root = ROOT / "reverse-engineering-reality/Lean"
    for relative, expected in data["sha256"].items():
        path = ROOT / relative
        if not path.is_file() or sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Bound evidence differs: {relative}")
        if path.suffix == ".lean" and path.is_relative_to(lean_root):
            for imports in re.findall(r"(?m)^\s*(?:(?:public|meta)\s+)*import\s+([^\n]+)", path.read_text()):
                for module in imports.partition("--")[0].split():
                    target = lean_root.joinpath(*module.split(".")).with_suffix(".lean")
                    if target.is_file() and target.relative_to(ROOT).as_posix() not in data["sha256"]:
                        raise ValueError(f"Unbound local Lean import {module} in {relative}")
    pdf_text = {}
    labels = {}
    for result in data["theorems"]:
        paper = ROOT / result["paper"]
        if paper not in labels:
            labels[paper] = included_labels(paper, data["sha256"])
        if result["label"] not in labels[paper]:
            raise ValueError(f"Missing paper label: {result['label']}")
        aux = paper.with_suffix(".aux")
        if aux.is_file():
            pattern = r"\\newlabel\{" + re.escape(result["label"]) + r"\}\{\{([^}]+)\}"
            numbers = re.findall(pattern, aux.read_text())
            if numbers != [result["number"]]:
                raise ValueError(f"Compiled number differs for {result['label']}: {numbers}")
        pdf = paper.with_suffix(".pdf")
        if pdf not in pdf_text:
            text = subprocess.check_output(["pdftotext", "-layout", str(pdf), "-"], text=True)
            text = re.sub(r"(?<=\w)-\s*\n\s*(?=\w)", "", text)
            pdf_text[pdf] = compact(text)
        heading = compact(result["kind"] + result["number"] + result["title"])
        if heading not in pdf_text[pdf]:
            raise ValueError(f"Numbered theorem heading absent from PDF: {result['label']}")
        for lean in result["lean"]:
            text = (ROOT / lean["path"]).read_text()
            name = lean["declaration"].rsplit(".", 1)[-1]
            if not re.search(r"(?m)^theorem\s+" + re.escape(name) + r"\b", text):
                raise ValueError(f"Formal declaration absent: {lean['declaration']}")
        for path in result["evidence"]:
            if path not in data["sha256"]:
                raise ValueError(f"Unbound experiment or analytic evidence: {path}")
    for row in data["rows"]:
        references = {result["label"] for result in data["theorems"]}
        if not set(row["theorems"]) <= references:
            raise ValueError(f"Unknown theorem in row {row['row']}")
        for path in row["documents"]:
            if path not in data["sha256"]:
                raise ValueError(f"Unbound row explanation: {path}")
    print(f"Verified {len(data['theorems'])} numbered results, {len(data['sha256'])} bound files, "
          f"and rows {', '.join(str(r['row']) for r in data['rows'])}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=DEFAULT)
    args = parser.parse_args()
    check(args.manifest)


if __name__ == "__main__":
    main()
