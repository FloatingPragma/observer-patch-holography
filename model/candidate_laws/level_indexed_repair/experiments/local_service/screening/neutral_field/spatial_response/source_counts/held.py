"""Collect a matched three-grant comparison with one source-door counter withheld."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
spatial = runpy.run_path(str(HERE.parent / "acquire.py"))
native = spatial["native"]


def collect():
    shots = {}
    for reverse in (False, True):
        opening = native["prepare"](0, seed=6273, placement=1, stock=4, reverse_priority=reverse)
        cold = native["Settlement"](opening).advance()
        assert cold.settled and (cold.stock[:38] == 1).all()
        doors = [[38 if v == opening.sink else int(v) for v in r] for r in cold.near[:38]]
        assert doors[2] == [7, 13, 1]
        case = []
        for grants in ({2: 3}, Counter(doors[2])):
            active, drive = native["funded"](cold, grants)
            assert active.settled and (active.stock[:38] == 1).all()
            case.append(dict(drive=drive, probes=spatial["train"](active)))
        shots["reversed" if reverse else "standard"] = dict(
            doors=doors, intake=cold.priority[:38].tolist(), arms=case
        )
    return shots


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = json.dumps(collect(), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "held.json.gz"
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("Three at 2 and one at each neighbour on opening 6273, both intake orders.")
