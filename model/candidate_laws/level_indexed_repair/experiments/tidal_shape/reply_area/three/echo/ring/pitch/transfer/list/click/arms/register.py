"""Register 40 and 19. Buy identical lists on copies without touching the primary run."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
N, P = A["N"], A["P"]
C = run_path(str(HERE / "check.py"))
SWAP = run_path(str(HERE.parent / "passive/acquire.py"))["SWAP"]
WORK = run_path(str(HERE.parent / "scan/work/acquire.py"))
OUT = HERE / "registered.json.gz"
PAIR = (21, 10)
CUTS = (141, 142, 143)


def take(a, pr, plan, expected, gates, reverse):
    stock = a.stock.copy()
    for u in plan:
        stock[u] += 1
    reg, idx = SWAP(replace(a, stock=stock), 40, 19)
    ids = idx[list(P["IDS"])].tolist()
    assert reg.bea == idx[19] and idx[40] == 0
    assert all(reg.address(idx[u]) == a.address(u) for u in P["IDS"])
    bank = N["reserve"](
        N["Settlement"](reg), {int(idx[u]): n for u, n in P["costs"](PAIR).items()}
    )
    grant = dict(gates)
    cuts = {}
    k = 0
    for pos, x in enumerate(expected[7]):
        if x >= 3:
            k += 1
            if k in CUTS:
                assert (pos - k + 1) % 3 == 0
                cuts[2 * ((pos - k + 1) // 3)] = k
    assert tuple(cuts.values()) == CUTS
    shopping = []
    for t in sorted(set(grant) | set(cuts) | {2 * P["TURNS"]}):
        bank.advance(limit=t - int(bank.progress[0]), reverse=reverse)
        assert bank.progress[0] == t
        if t in cuts:
            assert bank.credit[0] == cuts[t] and t not in grant
            # Registration maps original 40 to 0. Freeze the main book for each purchase.
            shopping.append(WORK["price"](bank, ids, 1500, buyer=0))
        if t in grant:
            N["advance_reserved"](
                bank, [int(idx[u]) for u in grant[t]], limit=0, reverse=reverse
            )
    assert not bank.settled and not bank.remaining
    names = dict(zip(ids, P["IDS"], strict=True))
    log = sorted(
        [names[int(u)], int(n)]
        for (u, n), pay in bank.funding_log.items()
        for x in pay
        if x == 1
    )
    words = tuple(bank.words(u).tobytes() for u in ids)
    assert words == expected and P["triggers"](words, pr, PAIR) == log
    reports = [
        bank.front[i, : int(bank.credit[idx[u]])].tolist()
        for i, u in enumerate((40, 19))
    ]
    return [pr, plan, log, [w.hex() for w in words], reports, shopping]


def enroll():
    for pr in (False, True):
        a = A["apparatus"](pr)
        for plan in combinations_with_replacement(P["IDS"][1:7], 8):
            x, y = C["label"]((2, 6), plan)
            if x % 2 or y not in (0, 6):
                continue
            args = (a, pr, plan, *P["simulate"](plan, PAIR, pr))
            result = take(*args, False)
            assert take(*args, True) == result
            yield result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = list(enroll())
    assert len(rows) == 282
    data = json.dumps(rows, separators=(",", ":")).encode()
    print(len(data), sha256(data).hexdigest())
    if "--record" in sys.argv:
        OUT.write_bytes(compress(data, mtime=0))
    assert data == decompress(OUT.read_bytes())
