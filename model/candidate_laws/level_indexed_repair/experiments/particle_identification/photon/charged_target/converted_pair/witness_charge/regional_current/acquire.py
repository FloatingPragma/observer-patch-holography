"""Read six fixed exterior counters with the original optical recipient released or held."""

from dataclasses import replace
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
OPT = run_path(str(HERE.parents[1] / "opened_x.py"))
LAB, EXP, DRIVE = (OPT[k] for k in ("LAB", "EXP", "DRIVE"))
X, D, L, R = (OPT[k] for k in ("X", "D", "L", "R"))
CORE = (X, D, L, R)
OUT = tuple(sorted({v for u in CORE for v in LAB["peers"](u)} - set(CORE)))
assert len(OUT) == 6
DOSES = {
    "zero": [],
    "X": [X],
    "D": [D],
    "L": [L],
    "R": [R],
    "threeX": [X] * 3,
    "leaves": [D, L, R],
}


def panel(cut, ids, extra):
    readings = {}
    watched = [ids[u] for u in (*CORE, *OUT)]
    starts = [len(cut.words(i)) for i in watched]
    for mount, workers, shape in (
        ("open", CORE, (18, 3, 1)),
        ("held", CORE[1:], (3, 3, 3)),
    ):
        actions = [ids[u] for u in workers]
        rows = []
        for left, right, central in product(*(range(n) for n in shape)):
            grants = (
                [*workers] * 4 + [L] * left + [R] * right + [D] * central + list(extra)
            )
            funds = [ids[u] for u in grants]
            bank = LAB["reserve"](cut, funds)
            LAB["admit"](bank, funds, limit=0)
            OPT["FLUX"]["PHASE"]["clear"](bank, actions)
            assert not bank.remaining
            rows.append(
                [
                    bank.words(i)[j:].tobytes().hex()
                    for i, j in zip(watched, starts, strict=True)
                ]
            )
        readings[mount] = rows
    return readings


def prices(bank, ids):
    return [EXP["assay"](bank, ids, u) for u in CORE]


def collect(width):
    refs, science = {}, {}
    for turn in (-1, 1):
        mesh, blankids, _ = DRIVE["mount"](width, turn, "blank", "V-first")
        for case, receiver in (
            ("flight", X),
            ("last", X),
            ("blank", X),
            ("divert", OPT["N"]),
        ):
            source = "flight" if case == "divert" else case
            cut, ids = OPT["flight"](width, turn, source, receiver, assay=False)
            history = LAB["book"](cut)
            start = 1940 if source == "flight" else OPT["B"]
            path = DRIVE["READ"]["path_of"](history, start) if history else []
            raw = EXP["RIG"]["serialize"](history, path)
            actual = prices(cut, ids)
            doors = tuple(int(cut.hand[ids[u]]) for u in CORE)
            tag = "".join(map(str, doors))
            if tag not in refs:
                hand = mesh.hand.copy()
                for u, j in zip(CORE, doors, strict=True):
                    hand[blankids[u]] = j
                base = LAB["SP"]["Settlement"](replace(mesh, hand=hand)).advance()
                assert base.settled and not LAB["book"](base)
                refs[tag] = {
                    "prices": prices(base, blankids),
                    "read": {
                        k: panel(base, blankids, grants) for k, grants in DOSES.items()
                    },
                }
            science[f"{turn}/{case}"] = {
                "ref": tag,
                "prices": actual,
                "prefix": sha256(bytes.fromhex(raw)).hexdigest(),
                "read": panel(cut, ids, []),
            }
    return {"watch": [*CORE, *OUT], "standards": refs, "science": science}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = collect(3)
    assert data == collect(4)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(dest.read_bytes())
    print("The two physical collars agree on every local ticket and reference price.")
