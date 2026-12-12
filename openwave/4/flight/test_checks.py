"""Exercise the real failure paths after the input digests, with fresh in-memory copies."""

from pathlib import Path
import runpy
import subprocess
import sys

HERE = Path(__file__).resolve().parent
CHANGE = {
    "different launch": ('rows[0]["station"] = 17', "eligible launch"),
    "wrong delay": ('rows[0]["banks"].pop("150")', "waits"),
    "unregistered loss": ('rows[0]["half_loss"][0] = 0.', "loss"),
    "same outcome under shear": (
        'rows[0]["omitted_return"] = rows[0]["one"]',
        "changed first step",
    ),
    "vacuum after herald": (
        'rows[0]["banks"]["0"]["split"] = [rows[0]["banks"]["0"]["heralds"], 0, 0, 0]',
        "splitter counts",
    ),
    "wrong direction": (
        'rows[0]["banks"]["13"]["quadratures"].reverse()',
        "quadrature counts",
    ),
    "inflated bound": ('rows[0]["banks"]["13"]["joint_min"] = 1.', "joint lower bound"),
}


def mutation(tag):
    replay = runpy.run_path(str(HERE / "headline.py"))
    path, rows = replay["inputs"]()
    exec(CHANGE[tag][0], {"rows": rows})
    replay["verify"](path, rows)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        mutation(sys.argv[1])
    else:
        for label, (_, why) in CHANGE.items():
            run = subprocess.run(
                [sys.executable, "-I", "-B", str(Path(__file__).resolve()), label],
                text=True,
                capture_output=True,
            )
            if run.returncode == 0 or f"ValueError: {why}" not in run.stderr:
                raise RuntimeError(
                    f"{label}: unexpected exit {run.returncode} {run.stderr}"
                )
            print(label, "rejected, exit", run.returncode)
