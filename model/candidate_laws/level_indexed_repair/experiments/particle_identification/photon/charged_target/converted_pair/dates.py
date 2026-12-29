"""Send both outputs' first-pair dates to the same receiver at fixed task prices."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
DRIVE = run_path(str(HERE / "drive.py"))
LAB, EXP, READ, JOINT = (DRIVE[k] for k in ("LAB", "EXP", "READ", "JOINT"))
T, B, D, N, W, A, Y, Z, M, V, C = (
    DRIVE[k] for k in ("T", "B", "D", "N", "W", "A", "Y", "Z", "M", "V", "C")
)
stamp = run_path(str(HERE / "location.py"))["stamp"]
SETTINGS = (
    "late",
    "early-Y",
    "early-Z",
    "both",
    "no-V",
    "no-C",
    "no-W",
    "no-source",
    "plain",
)


def price(bank, ids, u):
    child = LAB["reserve"](bank, [ids[u]] * 2)
    paid = []
    for cost in range(3):
        if cost:
            LAB["admit"](child, [ids[u]], limit=0)
        while LAB["ATTEMPT"](child, ids[u]):
            a = int(child.words(ids[u])[-1])
            v = LAB["peers"](u)[a % 8]
            paid.append([cost, a, int(child.words(ids[v])[-1])])
            if cost:
                return paid
    raise AssertionError("Two grants did not buy an issue.")


def trial(width, turn, case, mode, setting):
    mesh, ids, starts = DRIVE["mount"](width, turn, case, mode)
    h, labels = mesh.hand.copy(), mesh.mask.copy()
    h[ids[W]] = LAB["peers"](W).index(N)
    if setting != "plain":
        labels[ids[B if case == "last" else 1940]] = int(setting != "no-source")
        labels[ids[A]] = int(setting in ("early-Y", "both"))
        labels[ids[N]] = 8 * int(setting in ("early-Z", "both"))
        labels[ids[W]] = 8 * int(setting != "no-W")
        labels[ids[Y]] = 2
        labels[ids[V]] = 16 * int(setting != "no-V")
        labels[ids[C]] = 16 * int(setting != "no-C")
    bank = LAB["SP"]["Settlement"](replace(mesh, hand=h, mask=labels)).advance()
    assert bank.settled and not bank.credit.any()
    funds = [ids[u] for u in starts]
    pump = [ids[A]] * 3 + [ids[N]] * 4 + [ids[W]]
    bank = LAB["reserve"](bank, funds + pump)
    LAB["admit"](bank, funds)
    before = LAB["book"](bank)
    assert bank.settled
    low = {
        u: bytes(x % 8 for x in bytes.fromhex(raw)).hex() for u, raw in before.items()
    }
    path = READ["path_of"](low, starts[0]) if starts else []
    prefix = EXP["RIG"]["serialize"](before, path)
    samples = {u: [price(bank, ids, u)] for u in (Y, Z)}
    observations = []
    LAB["admit"](bank, pump, limit=0)
    while not bank.settled:
        bank.advance(limit=1)
        for u in (Y, Z):
            if bank.credit[ids[u]] == len(samples[u]) <= 2:
                assert not bank.debit[ids[u]]
                samples[u].append(price(bank, ids, u))
        if not observations and bank.credit[ids[M]] >= 2:
            assert bank.credit[ids[M]] == 2 and not bank.debit[ids[M]]
            observations = [stamp(bank, ids, M, k) for k in (0, 2)]
    pages = {u: [stamp(bank, ids, u, k) for k in (0, 2)] for u in (Y, Z, V, C, M)}
    return prefix, [
        JOINT["words_since"](bank, ids, before),
        samples,
        observations,
        pages,
    ]


def take(width):
    data = {"flights": {}, "trials": {}}
    for turn in (1, -1):
        for case in ("flight", "last", "blank", "miss"):
            for mode in ("V-first", "C-first"):
                for setting in SETTINGS if case == "flight" else ("late",):
                    prefix, row = trial(width, turn, case, mode, setting)
                    tag = f"{turn}/{case}/{int(setting not in ('no-source', 'plain'))}"
                    assert data["flights"].setdefault(tag, prefix) == prefix
                    data["trials"][f"{turn}/{case}/{mode}/{setting}"] = row
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "dates.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        len(data["trials"]),
        "two-output date and pricing trials matched on both collars.",
    )
