"""Fund successive probes and sources on the same native four-station banks."""

from argparse import ArgumentParser
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))["BASE"]
WORDS = {
    "probe": (7,),
    "centre": (0, 7),
    "reverse": (7, 0),
    "leaf33": (33, 7),
    "leaf65": (65, 7),
    "batch": (0, 0, 7, 7),
    "reverse_batch": (7, 7, 0, 0),
}


def acquire():
    panel = json.loads(
        gzip.decompress((HERE.parents[3] / "books.json.gz").read_bytes())
    )["2026/1"]
    sites = panel["sites"]
    opening = BASE["make_opening"](2026, True, panel)
    hand = opening.a.hand.copy()
    hand[sites] = (0, 0, 0, 2)
    origin = BASE["LAB"]["Settlement"](replace(opening.a, hand=hand)).advance()
    assert origin.settled and not origin.credit.any() and not origin.debit.any()
    trials = {}
    for name, word in WORDS.items():
        current = origin
        steps = []
        for u in word * (36 // word.count(7)):
            current, shot = BASE["pay"](current, u, sites)
            assert shot["loss"] == 1 and all(current.stock[v] == 1 for v in sites)
            steps.append(shot)
        trials[name] = dict(
            steps=steps,
            funding=sorted(
                (u, version, *units)
                for (u, version), units in current.funding_log.items()
            ),
            final_probes=[BASE["pay"](current, u, sites)[1] for u in sites],
        )
    return trials


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Seven continuously funded arms reproduced through 36 probe marks each.")
