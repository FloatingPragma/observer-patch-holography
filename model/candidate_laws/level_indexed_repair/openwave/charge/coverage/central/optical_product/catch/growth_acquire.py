"""Read three issued tickets and their three local receipts per working station."""

from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
OPT = (
    HERE.parents[5]
    / "experiments/particle_identification/photon/charged_target/converted_pair"
)
RIG = run_path(str(OPT / "opened_x.py"))
DEPTH = 5


def survey(width):
    start = RIG["X"]
    bank, ids = RIG["flight"](width, 1, "flight", start, assay=False)
    visited, frontier, records = {start}, {start}, {}
    for _ in range(DEPTH):
        following = set()
        for u in sorted(frontier):
            # Use a fresh copy of the same parked catch. Give the payer one
            # warming grant, then hold its three payees throughout each arm.
            samples = RIG["FLUX"]["batches"](
                bank, ids, [u], [], {"blank": [], "turn": [u] * 3}
            )
            records[str(u)] = samples
            following.update(map(int, samples["turn"]["exits"]))
        frontier = following - visited
        visited.update(frontier)
    return records


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    measured = survey(6)
    assert measured == survey(7)
    data = json.dumps(measured, sort_keys=True, separators=(",", ":")) + "\n"
    path = HERE / "growth_turns.json"
    if sys.argv[1:] and not path.exists():
        with path.open("x") as f:
            f.write(data)
    assert data == path.read_text()
    print(f"Both collars matched {len(measured)} three-grant turns and their blanks.")
