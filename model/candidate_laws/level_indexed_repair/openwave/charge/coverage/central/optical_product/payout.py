"""Five questions at P with D's first page held fixed across the comparisons."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
ACQ = run_path(str(HERE / "acquire.py"))
OPT, LAB, DRIVE, EXP, T, D, B = (
    ACQ[k] for k in ("OPT", "LAB", "DRIVE", "EXP", "T", "D", "B")
)
OLD = run_path(str(OPT / "first_handoff.py"))
DATES = run_path(str(OPT / "dates.py"))
N, Z = DATES["N"], DATES["Z"]
K, P = 32674318, 32674317
PREV = LAB["load"](OPT / "first_handoff.json.gz")["rows"]


def ask(cut, ids, opportunities, dose, relay):
    grants = [D] * dose + [T] * (2 - dose) + [N] * relay + [Z] * (4 - relay) + [K] * 4
    grants = [ids[u] for u in grants]
    bank = LAB["reserve"](cut, grants)
    LAB["admit"](bank, grants, limit=0)
    trace = []
    for u, count in ((D, opportunities), (N, relay), (Z, 4 - relay), (K, 3)):
        for _ in range(count):
            if LAB["ATTEMPT"](bank, ids[u]):
                issue = int(bank.words(ids[u])[-1])
                v = LAB["peers"](u)[issue % 8]
                trace.append([u, v, issue, int(bank.words(ids[v])[-1])])
            else:
                trace.append([u])
    return dict(
        trace=trace,
        book=bank.words(ids[P]).tobytes().hex(),
        page=DATES["stamp"](bank, ids, D),
    )


def measure(width, sense, case, v, marked, relay):
    mesh, ids, starts = DRIVE["mount"](width, sense, case, "V-first")
    hand, mask = mesh.hand.copy(), mesh.mask.copy()
    hand[ids[D]] = LAB["peers"](D).index(v)
    if marked:
        mask[ids[starts[0]]] = 1
        mask[ids[D]] = 2
    cold = LAB["SP"]["Settlement"](replace(mesh, hand=hand, mask=mask)).advance()
    assert cold.settled and not LAB["book"](cold)
    key = f"{sense}/{case}/{D}/{v}"
    ref = PREV[key]
    funds = [ids[u] for u in starts]
    bank = LAB["reserve"](cold, funds)
    LAB["admit"](bank, funds, limit=len(ref["prefix"]) // 4 - 1 + starts[0] % 2)
    arrival = OLD["one"](bank, ids, B, D)
    tickets = LAB["book"](bank)
    low = {u: bytes(b % 8 for b in bytes.fromhex(w)).hex() for u, w in tickets.items()}
    path = DRIVE["READ"]["path_of"](low, starts[0])
    prefix = EXP["RIG"]["serialize"](tickets, path)
    assert bytes(b % 8 for b in bytes.fromhex(prefix)).hex() == ref["prefix"]

    def panel():
        return dict(
            page=DATES["stamp"](bank, ids, D),
            prices={u: DATES["price"](bank, ids, u) for u in (D, N, Z, K, P, v)},
            trials=[
                ask(bank, ids, n, a, relay)
                for n, a in ((0, 2), (1, 2), (2, 2), (2, 1), (1, 0))
                if relay == 2 or a
            ],
        )

    before = panel()
    pay = OLD["one"](bank, ids, D, v)
    return dict(prefix=prefix, arrival=arrival, pay=pay, before=before, after=panel())


def take(width, relay):
    return {
        f"{sense}/{case}/{D}/{v}/{marked}": measure(
            width, sense, case, v, marked, relay
        )
        for sense in (-1, 1)
        for case in ("flight", "last")
        for v in LAB["peers"](D)
        for marked in (0, 1)
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for relay, filename in ((2, "five.json.gz"), (3, "unresolved.json.gz")):
        data = take(3, relay)
        assert data == take(4, relay)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / filename
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(path.read_bytes())
    print("All 240 queries and 192 relay controls matched on both collars.")
