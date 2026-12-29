"""Three listeners with separate local clocks after a single optical clearance."""

import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "parity_acquire.py"))
EXP = OLD["EXP"]
LAB = EXP["LAB"]
D, X, B, N, R, T, Z = (
    32676894,
    32676889,
    32676891,
    32676893,
    32676866,
    32676884,
    32676882,
)
SITES = dict(D=D, X=X, B=B, N=N, T=T, R=R, Z=Z)
WORK = list(SITES.values())
PILOTS = {"X": 32670739, "B": 32676965, "N": 32674307}
TRAIN = [
    "T" * t + "Z" * z + "R" * r
    for t, z, r in product(range(6), repeat=3)
    if t + z + r <= 5
]
TEST = [
    "D",
    "DD",
    "DDD",
    "X",
    "B",
    "BB",
    "N",
    "NN",
    "DDDDD",
    "XBBDD",
    "XBBBB",
    "NNX",
    "BBX",
    "BBD",
    "DDDDNNBB",
    "BBBBBBBB",
    "XXXXXXXX",
    "NNNNNNNN",
    "XDB",
    "XDBN",
    "D" * 15,
    "XB",
    "XBB",
    "BBBBB",
]
SHARED = [""] + [s for s in TEST if "N" not in s]


def take(width, sense, *, resolution=False):
    menu = ["BBB", "DTT"] if resolution else TRAIN + TEST
    parked, ids = EXP["prepare"](width, sense, "flight")

    def prices(bank, sites):
        return {u: EXP["EXP"]["assay"](bank, ids, u) for u in sites}

    def pay(bank, letters):
        LAB["admit"](bank, [ids[SITES[c]] for c in letters], limit=0)
        EXP["RIG"]["FLUX"]["PHASE"]["clear"](bank, [ids[u] for u in WORK])

    def observe(drive):
        pilot = PILOTS[drive]
        watch = sorted({*WORK, pilot}.union(*(LAB["peers"](u) for u in [*WORK, pilot])))

        def where(bank):
            return {u: len(bank.words(ids[u])) for u in watch}

        def since(bank, at):
            return {u: bank.words(ids[u])[at[u] :].tobytes().hex() for u in watch}

        first = LAB["reserve"](parked, [ids[u] for u in (N, Z, D, D, D)])
        start = where(first)
        pay(first, "NZDDD")
        opening = prices(first, WORK + [pilot])

        def one(dose):
            funds = [ids[SITES[c]] for c in dose + drive * 80] + [ids[pilot]] * 240
            bank = LAB["reserve"](first, funds)
            at = where(bank)
            if dose:
                pay(bank, dose)
            setup = since(bank, at)
            at = where(bank)
            for _ in range(80):
                pay(bank, drive)
                LAB["admit"](bank, [ids[pilot]] * 3, limit=0)
                for _ in range(3):
                    assert LAB["ATTEMPT"](bank, ids[pilot])
            assert not bank.remaining
            return dict(
                setup=setup, tests=since(bank, at), final=prices(bank, WORK + [pilot])
            )

        return dict(
            before=prices(parked, WORK + [pilot]),
            warm=since(first, start),
            opening=opening,
            batches={dose: one(dose) for dose in menu},
        )

    groups = {ch: observe(ch) for ch in PILOTS}
    if resolution:
        return groups
    side = {
        mode: OLD["survey"](parked, ids, held=mode == "held", menu=SHARED)
        for mode in ("held", "working")
    }
    return dict(groups=groups, side=side)


if __name__ == "__main__":
    resolution = "--resolution" in sys.argv[1:]
    record = "--record" in sys.argv[1:]
    if not __debug__ or set(sys.argv[1:]) - {"--resolution", "--record"}:
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3, 1, resolution=resolution)
    for width, sense in ((4, -1), (3, -1), (4, 1)):
        print("Checking collar", width, "sense", sense, flush=True)
        assert data == take(width, sense, resolution=resolution)
    path = HERE / ("resolution.json.gz" if resolution else "books.json.gz")
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if record and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both physical widths and both circulations agree for " + path.name)
