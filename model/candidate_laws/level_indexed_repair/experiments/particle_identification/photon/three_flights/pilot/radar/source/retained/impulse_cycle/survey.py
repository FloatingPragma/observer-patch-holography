"""Use the existing finite work ruler at the two recoil contacts."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
ENERGY = next(p for p in HERE.parents if p.name == "particle_identification") / "energy"
survey = run_path(
    str(ENERGY / "recoil/equal_impulse/incoming/common_ruler/acquire.py")
)["survey"]


def acquire(width):
    result = {}
    for key, bank, loc, site, _ in LAB["openings"](width):
        ends = [site, *LAB["physics"]["chart"](site)]
        watched = set(ends) | {u for h in ends for u in LAB["physics"]["chart"](h)}
        rows = {}
        for buyer in (None, *ends):
            words = survey(bank, ends, sorted(watched), loc, buyer, 384)
            rows[str(buyer)] = {str(u): s for u, s in words.items() if s}
        result[key] = rows
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    rows = acquire(2)
    assert rows == acquire(3)
    data = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "survey.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(len(rows), "independent four-buyer surveys and blanks on each collar")
