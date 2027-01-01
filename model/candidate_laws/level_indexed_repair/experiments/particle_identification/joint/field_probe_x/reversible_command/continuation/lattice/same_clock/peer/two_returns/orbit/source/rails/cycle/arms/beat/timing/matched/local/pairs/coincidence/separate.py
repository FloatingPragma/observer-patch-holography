"""Change the last two issuers. Predict J = xy, K = (1-x)(1-y) on P's fourth receipt."""

from pathlib import Path
from runpy import run_path

SPLIT = {"J": (6, 7, 6, 6, 8), "K": (8, 9, 8, 8, 6)}


if __name__ == "__main__":
    probes = run_path(str(Path(__file__).resolve().with_name("probes.py")))
    probes["archive"](SPLIT, "separate.json.gz")
