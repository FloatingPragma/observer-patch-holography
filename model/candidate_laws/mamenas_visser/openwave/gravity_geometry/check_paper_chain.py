"""Verify the cited gravity results against their original bindings and the screen formula against its executable."""

from decimal import Decimal
import json
from pathlib import Path
import re
import subprocess
import sys
import unicodedata

from common import HERE, RER, digest


def compact(text):
    return "".join(
        c.lower() for c in unicodedata.normalize("NFKC", text) if c.isalnum()
    )


def check_gravity():
    bindings = json.loads((HERE / "paper-theorems.json").read_text())
    files = bindings["sha256"]
    for relative, expected in files.items():
        if digest(RER / relative) != expected:
            raise ValueError(f"Published theorem source differs: {relative}")
    lean = RER / "Lean"
    for relative in files:
        path = RER / relative
        if path.suffix == ".lean" and path.is_relative_to(lean):
            for imports in re.findall(
                r"(?m)^\s*(?:(?:public|meta)\s+)*import\s+([^\n]+)", path.read_text()
            ):
                for module in imports.partition("--")[0].split():
                    local = lean.joinpath(*module.split(".")).with_suffix(".lean")
                    if (
                        local.is_file()
                        and local.relative_to(RER).as_posix() not in files
                    ):
                        raise ValueError(
                            f"Unbound local Lean import {module} in {relative}"
                        )
    results = bindings["theorems"]
    papers = {r["paper"] for r in results}
    if len(papers) != 1 or [r["number"] for r in results] != [
        "2.1",
        "2.2",
        "3.1",
        "3.2",
        "4.1",
        "5.1",
        "6.1",
    ]:
        raise ValueError("The seven gravity theorem bindings changed")
    paper = RER / papers.pop()
    pending, visited, labels = [paper], set(), set()
    while pending:
        path = pending.pop()
        if path in visited:
            continue
        visited.add(path)
        if path.relative_to(RER).as_posix() not in files:
            raise ValueError(f"Unbound TeX input {path}")
        body = re.sub(r"(?<!\\)%[^\n]*", "", path.read_text())
        labels.update(re.findall(r"\\label\{([^}]+)\}", body))
        for name in re.findall(r"\\(?:input|include)\{([^}]+)\}", body):
            inc = Path(name)
            inc = inc if inc.suffix else inc.with_suffix(".tex")
            for base in (paper.parent, path.parent, RER):
                if (base / inc).is_file():
                    pending.append((base / inc).resolve())
                    break
            else:
                raise ValueError(f"Missing TeX input {name!r} from {path}")
    pdf = paper.with_suffix(".pdf")
    if pdf.relative_to(RER).as_posix() not in files:
        raise ValueError("The compiled paper is unbound")
    text = subprocess.check_output(["pdftotext", "-layout", str(pdf), "-"], text=True)
    headings = compact(re.sub(r"(?<=\w)-\s*\n\s*(?=\w)", "", text))
    modules = set()
    for result in results:
        heading = result["kind"] + result["number"] + result["title"]
        if result["label"] not in labels or compact(heading) not in headings:
            raise ValueError(f"Unable to confirm numbered theorem {heading}")
        for entry in result["lean"]:
            name = entry["declaration"].rsplit(".", 1)[-1]
            if entry["path"] not in files or not re.search(
                r"(?m)^theorem\s+" + re.escape(name) + r"\b",
                (RER / entry["path"]).read_text(),
            ):
                raise ValueError(f"Unbound formal declaration {entry['declaration']}")
            source = Path(entry["path"]).relative_to("Lean").with_suffix("")
            modules.add(".".join(source.parts))
        if any(p not in files for p in result["published_examples"]):
            raise ValueError(f"Unbound published example for {heading}")
    build = subprocess.run(
        ["lake", "build", *sorted(modules)],
        cwd=lean,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    if build.returncode:
        raise RuntimeError(f"The paper's Lean modules failed to build.\n{build.stdout}")
    print(
        f"Verified seven numbered gravity statements and {len(files)} bound files on the published constructions. "
        f"Lake built the {len(modules)} cited modules and their dependencies."
    )


def check_screen():
    paper = json.loads(subprocess.check_output(
        [sys.executable, "-B", "-m", "model", "cosmology"], cwd=RER
    ))
    assert paper["level"] == 202
    assert paper["carrier"]["cells"] == 20 * 4**202
    vacuum = paper["conditional_vacuum"]
    measured = json.loads((HERE / "row28_level/results.json").read_text())["grid"][
        "grid"
    ]
    physical = next(r for r in measured if r["L"] == 202)
    for key, other in (
        ("entropy_nats", "nats"),
        ("Lambda_lP2", "Lambda_lP2"),
        ("Lambda_m_minus_2", "Lambda_m2"),
        ("H_Lambda_per_second", "H_Lambda_s1"),
    ):
        ratio = Decimal(vacuum[key]) / Decimal(physical[other])
        assert abs(ratio - 1) < Decimal("2e-16"), key
    print(
        "The flagship executable independently reproduced all four level-202 quantities."
    )


if __name__ == "__main__":
    check_gravity()
    check_screen()
