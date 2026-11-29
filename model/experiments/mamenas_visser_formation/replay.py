"""Rebuild the three kernels and reproduce the archived pilot bytes from their source."""

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

from .geometry import check_receipt, digest
from .tables import compile_tables
from .patterns import layout

FLAGS = ["-std=c++17", "-O3", "-ffp-contract=off", "-pthread"]
HERE = Path(__file__).resolve().parent


def pilot(folder, sim, compiler):
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        compile_tables(work, sim)
        layout(work)
        for name in ("tables.bin", "pattern_layout.bin"):
            if digest(work / name) != digest(folder / name):
                raise ValueError(f"Different compilation of {name}")
        tools = ("execute", "follow", "audit", "patterns")
        for tool in tools:
            subprocess.run(
                [compiler, *FLAGS, str(HERE / f"{tool}.cpp"), "-o", str(work / tool)],
                check=True,
            )
        results = {}
        for depth in ("0", "1", "2", "6"):
            shutil.copyfile(folder / f"L{depth}.gates", work / f"L{depth}.gates")
            parts = ("internal", "external", "internal2", "external2")
            for i, part in enumerate(parts):
                subprocess.run(
                    [
                        str(work / ("execute" if i < 2 else "follow")),
                        str(work),
                        depth,
                        part,
                        "2",
                    ],
                    check=True,
                )
            subprocess.run([str(work / "audit"), str(work), depth, "2"], check=True)
            subprocess.run(
                [str(work / "audit"), str(work), depth, "2", "follow"], check=True
            )
            subprocess.run([str(work / "patterns"), str(work), depth, "2"], check=True)
            checks = {}
            for kind in (*parts, "audit.json", "audit2.json", "patterns.bin"):
                name = f"L{depth}.{kind}"
                if digest(work / name) != digest(folder / name):
                    raise ValueError(f"Regenerated {name} differs")
                checks[name] = digest(work / name)
            results[depth] = checks
        return dict(
            levels=results,
            compiler=subprocess.check_output(
                [compiler, "--version"], text=True
            ).splitlines()[0],
            flags=FLAGS,
            byte_identical_files=sum(map(len, results.values())),
            six_dimensional_comparison="density_follow_reference.json",
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("--sim", type=Path, required=True)
    ap.add_argument("--compiler", default="c++")
    a = ap.parse_args()
    receipt = a.folder / "replay.json"
    result = pilot(a.folder, a.sim, a.compiler)
    if receipt.exists():
        result["compiler"] = json.loads(receipt.read_text())["compiler"]
    check_receipt(receipt, result)
    print("Reproduced", result["byte_identical_files"], "pilot files")
