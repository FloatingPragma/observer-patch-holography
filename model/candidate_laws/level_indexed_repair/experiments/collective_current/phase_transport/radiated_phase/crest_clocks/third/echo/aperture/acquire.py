"""Buy narrow and broad work readings at the two funded replies on each window."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
EXP = next(p for p in HERE.parents if p.name == "experiments")
PI = EXP / "particle_identification"
E = run_path(str(HERE.parent / "acquire.py"))
C = run_path(
    str(PI / "photon/three_flights/pilot/radar/source/retained/common_clock/acquire.py")
)
S = run_path(str(PI / "energy/recoil/equal_impulse/incoming/common_ruler/acquire.py"))
PAIR = E["F"], E["R"]


def commission(bank, ids, active):
    names = {i: h for h, i in ids.items()}
    watched = set(active)
    for h in active:
        watched.update(names[i] for i in bank.near[ids[h]])
    chart = {}
    for h in sorted(watched):
        i = ids[h]
        chart[h] = [
            [names.get(j, -1) for j in lane[i]] for lane in (bank.near, bank.priority)
        ]
    return {
        "chart": chart,
        "proof": S["commission"](bank, sorted(active), sorted(watched), ids),
    }


def prices(bank):
    ids = {
        2 * int(h) + k: 2 * i + k for i, h in enumerate(bank.a.names) for k in (0, 1)
    }
    names = {i: u for u, i in ids.items()}
    inside = set(PAIR)
    for _ in range(3):
        inside |= {names[v] for u in inside for v in bank.near[ids[u]]}
    data = {"cut": {u: bank.words(ids[u]).tobytes().hex() for u in PAIR}}
    for aperture, active in (("narrow", PAIR), ("wide", sorted(inside))):
        panel = commission(bank, ids, active)
        rows = {}
        for q, u in [(0, None)] + [(q, u) for q in (96, 384) for u in PAIR]:
            rows[f"{q}/{u}"] = S["survey"](
                bank, active, sorted(panel["chart"]), ids, u, q
            )
        data[aperture] = dict(**panel, bids=rows)
    return data


def acquire():
    parent = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    out = {}
    for reverse in (False, True):
        plain = E["enrolled"](reverse, "three").advance(reverse=reverse)
        for wait in (1, 2):
            key = f"{int(reverse)}/three/{wait}/1"
            trials = {}

            def capture(bank, crest):
                assert crest not in trials
                trials[crest] = prices(bank)

            run = E["run"](
                E["enrolled"](reverse, "three"), plain, reverse, wait, True, capture
            )
            assert json.loads(json.dumps(run)) == parent[key] and set(trials) == {2, 3}
            out[key] = trials
    # Independently commission the spending contacts of the 1950 survey.
    # The windows share the same mounted aperture for every source setting.
    proofs = {}
    for width in (2, 3):
        for key, bank, loc, active, watched in C["openings"](width):
            proof = commission(bank, loc, active)
            assert proof == proofs.setdefault(key, proof)
    return {"echo": out, "loop": proofs}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Both paid waits on both windows and both collars of the return guide matched."
    )
