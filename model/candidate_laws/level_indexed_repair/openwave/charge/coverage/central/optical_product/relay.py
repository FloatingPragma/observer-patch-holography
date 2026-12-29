"""Compare the two groups of three pilot intervals at P on one copy."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE / "payout.py"))
LAB, DRIVE, OPT, EXP, D, T, N, Z, K, P, OLD, PREV = (
    Q[k]
    for k in ("LAB", "DRIVE", "OPT", "EXP", "D", "T", "N", "Z", "K", "P", "OLD", "PREV")
)
ARM = run_path(str(HERE / "payout_read.py"))["ARM"]
SURVEY = LAB["load"](OPT / "p_survey.json.gz")
FACES = LAB["load"](OPT / "incident_faces.json.gz")


def listen(cut, ids, limit, dose):
    first = [Z] * 4 + [K] * 18 + [N] + [D] * dose + [T] * (2 - dose)
    bank = LAB["reserve"](cut, [ids[u] for u in first + [Z, Z]])
    LAB["admit"](bank, [ids[u] for u in first], limit=0)
    trace = []

    def attempt(u):
        if not LAB["ATTEMPT"](bank, ids[u]):
            trace.append([u])
            return
        door = int(bank.words(ids[u])[-1])
        v = LAB["peers"](u)[door]
        trace.append([u, v, door, int(bank.words(ids[v])[-1])])

    for i in range(6):
        if i == 3:
            for _ in range(limit):
                attempt(D)
            attempt(N)
            attempt(N)
        if i > 3:
            LAB["admit"](bank, [ids[Z]], limit=0)
        attempt(Z)
        for _ in range(3):
            attempt(K)
    assert not bank.remaining
    return dict(trace=trace, book=bank.words(ids[P]).tobytes().hex())


def take(width):
    data = {}
    for sense in (-1, 1):
        for case in ("flight", "last"):
            mesh, ids, starts = DRIVE["mount"](width, sense, case, "V-first")
            for door, v in enumerate(LAB["peers"](D)):
                tag = f"{sense}/{case}/{D}/{v}"
                ref = PREV[tag]
                for setting in ("original", "low", "high"):
                    hand = mesh.hand.copy()
                    hand[ids[D]] = door
                    if setting != "original":
                        knobs = FACES["rows"][f"{sense}/{case}/{setting}/{door}"][
                            "knobs"
                        ]
                        for u, k in zip(FACES["knobs"], knobs, strict=True):
                            hand[ids[u]] = k
                    cold = LAB["SP"]["Settlement"](replace(mesh, hand=hand)).advance()
                    assert cold.settled and not LAB["book"](cold)
                    funds = [ids[u] for u in starts]
                    bank = LAB["reserve"](cold, funds)
                    LAB["admit"](
                        bank, funds, limit=len(ref["prefix"]) // 4 + starts[0] % 2
                    )
                    book = LAB["book"](bank)
                    route = DRIVE["READ"]["path_of"](book, starts[0])
                    assert EXP["RIG"]["serialize"](book, route) == ref["prefix"]
                    for phase in ("available", "after"):
                        key = f"{setting}/{tag}/{phase}"
                        if phase == "after":
                            assert OLD["one"](bank, ids, D, v) == ref["pay"]
                        for u, price in SURVEY[key]["prices"].items():
                            assert EXP["assay"](bank, ids, int(u)) == price
                        data[key] = dict(
                            extra={u: EXP["assay"](bank, ids, u) for u in (K, P)},
                            fixed=[
                                Q["ask"](bank, ids, i, g, 2)["book"] for i, g in ARM
                            ],
                            paired=[listen(bank, ids, i, g) for i, g in ARM],
                        )
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "relay.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("All 72 cuts and both sets of five inquiries matched on both collars.")
