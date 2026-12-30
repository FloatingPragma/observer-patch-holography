"""Open additional dose, service and preparation controls after the first release forecast."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
R = A["R"]
N, W, P, Z = A["CREW"]


def campaign(width, sense):
    _, (cut,) = R["FORK"]["catch"](width, sense, P, True, stop_numbers=(7,))
    base, _ = R["commissioned"](cut, N)
    trials = {}
    for order in [(N, W, P, Z), (Z, P, W, N)]:
        seq = "ZPWN" if order[0] == Z else "NWPZ"
        trials[f"{seq}/commissioned/54/1"] = A["trial"](base, "batch", 54, order)
        trials[f"{seq}/commissioned/36/2"] = A["trial"](
            base, "batch", 36, order, stride=2
        )
    for name, at in [("W", W), ("P", P), ("Z", Z)]:
        flight, (cut,) = R["FORK"]["catch"](width, sense, at, True, stop_numbers=(6,))
        assert flight["tickets"][5][1] == W
        for state in ("intact", "withdrawn"):
            bank = R["copy"](cut)
            if state == "intact":
                for u in (W, N, at):
                    bank.command([bank.ids[u]])
            else:
                bank.park(W)
            for order in [(N, W, P, Z), (Z, P, W, N)]:
                seq = "ZPWN" if order[0] == Z else "NWPZ"
                for dose in (18, 36):
                    trials[f"{seq}/{name}-{state}/{dose}/1"] = A["trial"](
                        bank, "batch", dose, order
                    )
    return trials


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--record"])
    panels = {str(w): campaign(w, s) for w, s in [(5, 1), (6, -1)]}
    path = HERE / "held.json.gz"
    raw = json.dumps(panels, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with path.open("xb") as g:
            g.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("Verified", sum(map(len, panels.values())), "held native exposures.")
