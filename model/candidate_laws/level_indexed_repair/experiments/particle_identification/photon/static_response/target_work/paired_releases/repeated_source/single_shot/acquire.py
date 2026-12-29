"""Pay each early job outward, then complete the full turn of work on the same bank."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "acquire.py"))
F = run_path(str(HERE / "forecast.py"))
RING, RIM, S, mounted = (M[k] for k in ("RING", "RIM", "S", "mounted"))
EXT = tuple(v for u, t in zip(RING, RIM, strict=True) for v in S.chart(t) if v != u)
SITES = (*RING, *RIM, *EXT)
assert len(set(SITES)) == 24


def rim_opening():
    return tuple(next(i for i, v in enumerate(S.chart(u)) if v in EXT) for u in RIM)


def take_shot(bank, ids, pair, intervention="early"):
    """Use the caller's commissioned and funded bank. Each catcher completes three jobs."""
    assert intervention in ("early", "lateMeter", "lateSource")
    js = [ids[u] for u in SITES]
    snaps = [bank.debit + bank.credit]

    def admit():
        S.advance_reserved(bank, [js[s] for s in pair], limit=0)

    def offer(pos):
        status = int(mounted(bank, [js[pos]]))
        assert status in (0, 8)
        return status

    def clear():
        while True:
            statuses = [offer(pos) for pos in range(6)]
            if all(st == 8 for st in statuses):
                return

    if intervention != "lateSource":
        admit()
    for pos in F["OFFERS"]:
        offer(pos)
    if intervention == "lateMeter":
        clear()
    snaps.append(bank.debit + bank.credit)
    early = [offer(pos) for pos in range(6, 12)]
    snaps.append(bank.debit + bank.credit)
    if intervention == "lateSource":
        admit()
    clear()
    snaps.append(bank.debit + bank.credit)
    turns = []
    for pos, status in enumerate(early, 6):
        left = 3 - int(status == 0)
        statuses = []
        while left:
            st = offer(pos)
            statuses.append(st)
            if st == 0:
                left -= 1
            else:
                S.advance_reserved(bank, [js[pos]], limit=0)
        turns.append(statuses)
    snaps.append(bank.debit + bank.credit)
    windows = []
    for old, new in zip(snaps[:-1], snaps[1:], strict=True):
        assert int(new.sum() - old.sum()) == sum(int(new[j] - old[j]) for j in js)
        windows.append(
            {
                str(i): bank.words(j)[old[j] : new[j]].tobytes().hex()
                for i, j in enumerate(js)
                if old[j] != new[j]
            }
        )
    return {"early": early, "late": turns, "windows": windows}


def acquire(width):
    mesh, ids, _ = M["prior"]["LAB"]["apparatus"](width)
    chart = M["F"]["HANDS"][F["TARGET"]]
    cases = []
    standard = ((p, "early") for p in [(), *((i,) for i in range(6)), *F["PAIRS"]])
    challenges = ((p, mode) for p in F["PAIRS"] for mode in ("lateSource", "lateMeter"))
    for p, mode in (*standard, *challenges):
        bank, meter = M["make_meter"](mesh, ids, F["TARGET"], 3, rim_opening())
        commission = meter(range(6))
        assert all(
            int(bank.hand[ids[u]]) == d for u, d in zip(RING, chart, strict=True)
        )
        shot = take_shot(bank, ids, p, mode)
        cases.append({"release": p, "protocol": mode, "shot": shot})
    changed, meter = M["make_meter"](mesh, ids, 26, 3, rim_opening())
    other = meter(range(6))
    return {
        "commission": commission,
        "cases": cases,
        "other": {"commission": other, "shot": take_shot(changed, ids, (0, 0))},
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")

    def pack(width):
        return json.dumps(
            acquire(width), sort_keys=True, separators=(",", ":")
        ).encode()

    raw = pack(4)
    assert raw == pack(6)
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("All 71 single-shot preparations match on collars four and six.")
