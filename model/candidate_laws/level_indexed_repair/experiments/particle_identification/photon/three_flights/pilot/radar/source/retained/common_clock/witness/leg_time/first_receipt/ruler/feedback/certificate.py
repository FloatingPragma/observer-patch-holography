"""Verify a repeatable source cycle of the native service with the full line active."""

import json
from pathlib import Path
from runpy import run_path
import sys
import gzip
import numpy as np

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE.parent / "repeat.py"))
F, R, P = RIG["F"], RIG["R"], RIG["P"]
PILOT, GUIDE = 1945, 1950
START = 190


def acquire(n, width, reverse, reply=False):
    cuts = {}
    budget = []
    prefix_floor = []
    final = START + 370 if n > 256 else START + 2
    targets = {START, START + 1, START + 2, final}
    phase = RIG["chart"](F).index(R)

    def observe(bank, loc, pending, accepted, reports, delay):
        cycle = int(bank.sent[loc[F], phase])
        assert bank.stock[loc[PILOT]] + bank.debit[loc[PILOT]] == 1 + 3 * (214 + 2 * n)
        if not budget:
            budget.append(int(bank.a.stock.sum()))
        if cycle == START and cycle not in cuts:
            prefix_floor.append(int(bank.stock[loc[PILOT]]))
        if cycle not in targets or cycle in cuts:
            return
        active = {
            u: int(bank.debit[i] + bank.credit[i])
            for u, i in loc.items()
            if bank.debit[i] + bank.credit[i]
        }
        words = {u: bank.words(loc[u]).tobytes() for u in active}
        assert (
            delay is None
            and bank.stock[loc[GUIDE]] == 1
            and bank.debit[loc[GUIDE]] == (4 if reply else 1)
        )
        assert bank.mask.max() == 0
        assert bank.debit[loc[PILOT]] > 6
        cuts[cycle] = dict(
            words=words,
            stock=bank.stock.copy(),
            hand=bank.hand.copy(),
            remaining=dict(bank.remaining),
            pending=dict(pending),
            accepted=dict(accepted),
            reports=dict(reports),
            progress=tuple(int(x) for x in bank.progress),
        )

    raw = RIG["trial"](
        n, width, reverse, checkpoint=observe, reply_mark=370 if reply else 0
    )
    if n == 256 and not reply:
        old = json.loads(
            gzip.decompress((HERE.parent / "reports.json.gz").read_bytes())
        )[f"{n}/1/0/4/1603"]
        assert raw == old
    assert cuts.keys() == targets
    left, middle, right = [cuts[k] for k in (START, START + 1, START + 2)]
    arm = json.loads((HERE.parent / "line.json").read_text())
    settings, _, base, loc = RIG["opening"](width)
    expected_accepted = set(RIG["wings"]) | set(RIG["helpers"]) | {63201}
    assert expected_accepted == left["accepted"].keys()
    assert set(arm) == left["reports"].keys()
    normalized = None
    delta = {}
    for a, b in ((left, middle), (middle, right)):
        assert a["pending"] == b["pending"]
        assert (
            a["progress"][1] == b["progress"][1] == 0
            and b["progress"][0] - a["progress"][0] == 4
        )
        assert np.array_equal(a["hand"], b["hand"])
        ds = b["stock"] - a["stock"]
        assert ds[loc[PILOT]] == -6 and set(np.flatnonzero(ds)) == {
            loc[PILOT],
            base.a.sink,
        }
        assert b["stock"][loc[PILOT]] > 10
        for key in ("accepted", "reports"):
            assert b[key].keys() == a[key].keys() and all(
                b[key][u] == a[key][u] + 1 for u in b[key]
            )
        assert a["words"].keys() == b["words"].keys()
        after = {u: bb[len(a["words"][u]) :] for u, bb in b["words"].items()}
        assert all(b["words"][u].startswith(a["words"][u]) for u in a["words"])
        short = {str(u): z.hex() for u, z in after.items() if z}
        if normalized is None:
            normalized = short
        else:
            assert normalized == short
        wanted = {loc[u]: 1 for u in RIG["wings"]} | {
            loc[u]: 2 for u in set(RIG["helpers"]) | set(arm)
        }
        rr = {
            i: a["remaining"].get(i, 0) - b["remaining"].get(i, 0)
            for i in a["remaining"] | b["remaining"]
        }
        assert {i: q for i, q in rr.items() if q} == wanted
        assert ds[base.a.sink] == sum(wanted.values()) + 6
        delta["collector"] = int(ds[base.a.sink])
        delta["grants"] = sum(wanted.values())
    print(n, width, int(reverse), len(normalized), "books,", delta, flush=True)
    if final > START + 2:
        b = cuts[final]
        assert b["words"].keys() == left["words"].keys()
        for u, history in left["words"].items():
            assert b["words"][u] == history + bytes.fromhex(
                normalized.get(str(u), "")
            ) * (final - START)
        assert b["stock"][loc[PILOT]] == left["stock"][loc[PILOT]] - 6 * (final - START)
        assert b["stock"][base.a.sink] == left["stock"][base.a.sink] + 749 * (
            final - START
        )
        print(final - START, "consecutive copies checked byte-for-byte")
    # Every cutoff checked by the controller is monotone. All guards are
    # open throughout the two measured cycles. Lifting n by K raises the
    # corresponding program thresholds by K and the initial stocks in kind.
    for c in cuts.values():
        assert (
            max(c["accepted"].values()) < n + 3 and max(c["reports"].values()) < n + 2
        )
    assert prefix_floor and min(prefix_floor) >= 4
    K = 2**21 + 366 + 1
    larger = budget[0] + 749 * K
    assert larger < 2**31
    for box in (left, middle, right):
        assert max(box["reports"].values()) <= START + 2
        assert max(box["accepted"].values()) <= START + 2
    print("Extended reserved stock", larger, "from", budget[0], flush=True)
    # Keep the four local books through cut 190. They directly locate
    # the reply and the first pilot issue/receipt of the repeating tail.
    prefix = {str(u): left["words"][u].hex() for u in (1945, 1950, 1947, 1949)}
    return normalized, prefix


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions; --record for first acquisition.")
    result, plain = acquire(256, 2, False)
    assert (result, plain) == acquire(256, 3, True)
    standard, control = acquire(640, 2, False)
    assert result == standard and plain == control
    comparison, answer = acquire(640, 2, False, True)
    assert result == comparison
    assert (comparison, answer) == acquire(640, 3, True, True)
    receipt = json.dumps(
        {"normal": plain, "answer": answer}, sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "early.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(receipt, mtime=0))
    assert gzip.decompress(path.read_bytes()) == receipt
    data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "period.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
