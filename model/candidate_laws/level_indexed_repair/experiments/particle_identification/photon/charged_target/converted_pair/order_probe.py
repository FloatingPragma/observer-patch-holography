"""Ask the retained optical target which neighbour issued the first command."""

from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
DATES = run_path(str(HERE / "dates.py"))
DRIVE, EXP, LAB = (DATES[k] for k in ("DRIVE", "EXP", "LAB"))
T, B, D, N, W, Z = (DATES[k] for k in ("T", "B", "D", "N", "W", "Z"))
X, P = 32676889, 32674317
SITES = (D, N, X, T, B, W, Z, P)
OPTICAL = LAB["load"](HERE / "paired_star.json.gz")
SETTINGS = ("source", "local", "no-source", "plain", "no-guard")


def prepare(width, sense, case, setting):
    mesh, ids, starts = DRIVE["mount"](width, sense, case, "V-first")
    labels = mesh.mask.copy()
    if setting != "plain":
        for u, mark in ((N, 2), (X, 4), (Z, 16), (P, 16)):
            labels[ids[u]] = mark
        labels[ids[W]] = 8 * int(setting != "no-guard")
        if setting == "local":
            labels[ids[D]] = 1
        if setting in ("source", "no-guard"):
            labels[ids[B if case == "last" else 1940]] = 1
    cold = LAB["SP"]["Settlement"](replace(mesh, mask=labels)).advance()
    assert cold.settled and not LAB["book"](cold)
    raw = OPTICAL["trials"][f"{sense}/{case}"]["prefixes"].get("at_D", "")
    funds = [ids[u] for u in starts]
    bank = LAB["reserve"](cold, funds)
    LAB["admit"](bank, funds, limit=len(raw) // 4 + (starts[0] % 2 if starts else 0))
    before = LAB["book"](bank)
    low = {u: bytes(w % 8 for w in bytes.fromhex(s)).hex() for u, s in before.items()}
    path = DRIVE["READ"]["path_of"](low, starts[0]) if starts else []
    prefix = EXP["RIG"]["serialize"](before, path)
    assert bytes(w % 8 for w in bytes.fromhex(prefix)).hex() == raw
    return bank, ids, prefix


def trial(cut, ids, order):
    first, second = order
    # Each donor operates once; the final N/Z turns deliver the retained pages.
    budget = Counter({N: 7, X: 4, W: 4, Z: 4, D: 4})
    bank = LAB["reserve"](cut, {ids[u]: n for u, n in budget.items()})
    start = len(bank.words(ids[P]))
    events = []

    def give(homes):
        LAB["admit"](bank, [ids[u] for u in homes], limit=0)

    def turn(u):
        for _ in range(3):
            assert LAB["ATTEMPT"](bank, ids[u])
            issue = int(bank.words(ids[u])[-1])
            v = LAB["peers"](u)[issue % 8]
            events.append([u, v, issue, int(bank.words(ids[v])[-1])])

    def prices():
        return {u: DATES["price"](bank, ids, u) for u in SITES}

    give((N, X, W, Z))
    row = {"initial": prices(), "after": [], "events": events}
    for donor in (first, second):
        give((donor, donor, donor, D, D))
        turn(donor)
        if donor == first:
            give((W, W, W))
            turn(W)
        turn(D)
        row["after"].append(prices())
    for u in (N, Z):
        give((u, u, u))
        turn(u)
    assert not bank.remaining
    row["P"] = bank.words(ids[P])[start:].tobytes().hex()
    row["pages"] = {u: [DATES["stamp"](bank, ids, u, k) for k in (0, 1)] for u in SITES}
    return row


def take(width):
    data = {"prefixes": {}, "trials": {}}
    for sense in (1, -1):
        for case in ("flight", "last", "blank", "capture"):
            for setting in SETTINGS:
                bank, ids, prefix = prepare(width, sense, case, setting)
                key = f"{sense}/{case}/{setting}"
                data["prefixes"][key] = prefix
                for name, order in (("NX", (N, X)), ("XN", (X, N))):
                    data["trials"][f"{key}/{name}"] = trial(bank, ids, order)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "order_probe.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("All 80 paired command preparations matched on both collars.")
