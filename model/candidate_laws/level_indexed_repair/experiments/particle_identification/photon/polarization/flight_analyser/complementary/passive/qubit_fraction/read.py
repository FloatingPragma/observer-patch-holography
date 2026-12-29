"""Exact common qubit weight for the six enrolled poles and all local outcomes."""
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "source_swap.py"))
MASKS = BASE["MASKS"]
AXES = BASE["PAIRS"][::2]
MAJ = BASE["READ"]["majority"]


def fraction(runs, catcher, witness):
    classes = defaultdict(list)
    for s, run in runs.items():
        view = [run["books"][str(catcher)], run["books"][str(witness)],
                run["pages"], run["arriving_pages"], run["clocks"], run["job"]]
        classes[json.dumps(view)].append(s)
    assert set(runs) == set(MASKS)
    capacity = Counter()
    for signals in classes.values():
        fixed = [(axis, MAJ(signals[0], axis)) for axis in AXES
                 if len({MAJ(s, axis) for s in signals}) == 1]
        assert fixed
        if len(fixed) >= 2:
            continue  # Two nonparallel zero-expectation states span the qubit.
        (axis, positive), = fixed
        assert axis == AXES[0]  # One-dimensional support only along Z± on this bench.
        bounds = []
        for probe in AXES:
            for pole in (False, True):
                overlap = (Fraction(positive == pole) if probe == axis else Fraction(1, 2))
                probability = Fraction(sum(MAJ(s, probe) == pole for s in signals), 4)
                if overlap:
                    bounds.append(probability / overlap)
        capacity[positive] += min(bounds)
    # Effects parallel to Z+ and Z- sum to f I iff their two totals each equal f.
    return min(capacity[True], capacity[False])


def load(name):
    return json.loads(gzip.decompress((HERE.parent / name).read_bytes()))


def main():
    layouts = json.loads((HERE.parent.parent / "layouts.json").read_text())
    native, swaps = load("books.json.gz"), load("source_swap.json.gz")
    for key, layout in layouts.items():
        catcher, witness = layout["routes"][0][1][-1], layout["witness"]
        area = int(key.split("/")[0])
        for ref in BASE["PAIRS"]:
            for a, b in [(0, 0), (1, 2), (2, 1)]:
                runs = {s: native[key]["arms"][f"{s}/{ref}/{a}/{b}/open"] for s in MASKS}
                f = fraction(runs, catcher, witness)
                assert f == (Fraction(1, 2) if a and area == 202 else 0)
        groups = defaultdict(dict)
        for inks, ref, s, tag in BASE["cases"]():
            groups[inks, ref][s] = swaps[key][tag]
        distribution = Counter()
        for (inks, ref), runs in groups.items():
            f = fraction(runs, catcher, witness)
            if inks == BASE["SWAP"]:
                assert f == 0
            if ref == 12:
                distribution[f] += 1
        assert distribution == ({0: 24} if area == 1 else {0: 16, Fraction(1, 2): 8})
        print(f"{key}: maximum common qubit fractions over 24 placements {dict(distribution)}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
