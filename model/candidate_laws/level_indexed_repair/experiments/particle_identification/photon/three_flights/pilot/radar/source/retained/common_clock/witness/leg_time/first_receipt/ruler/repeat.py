"""Acquire repeated direct passages and reports timed at observers 1945 and 1950."""

from collections import Counter
from dataclasses import replace
import json
import gzip
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "apparatus.py"))
F, R, B, P, chart, wings, helpers, opening = (
    lab[k] for k in ("F", "R", "B", "P", "chart", "wings", "helpers", "opening")
)


def trial(
    n,
    width=2,
    rev=False,
    late=False,
    *,
    dense=True,
    inspect=None,
    checkpoint=None,
    reply_mark=0,
    pairs=False,
    sector=4,
    target=1603,
    extra_drives=None,
    report_selection=None,
    inlet_orders=None,
):
    settings, arm, base, loc = opening(width, sector, target)
    net = set(arm) | {63201}
    selected = (1, 2, n + 1, n + 2) if pairs else (1, n + 1)
    assert not (pairs and dense)
    if report_selection is not None:
        assert not (dense or pairs or late)
        selected = tuple(report_selection)
        assert selected and tuple(sorted(set(selected))) == selected
        assert selected[0] >= 1 and selected[-1] <= n+2
    if inlet_orders:
        assert not base.credit.any() and not base.debit.any()
        priority = base.a.priority.copy()
        for u, order in inlet_orders.items():
            assert sorted(order) == [0, 1, 2] and min(priority[loc[u]]) >= 0
            priority[loc[u]] = priority[loc[u], list(order)]
        base = type(base)(replace(base.a, priority=priority)).advance()
        assert not base.credit.any() and not base.debit.any()
    names = {i: k for k, i in loc.items()}
    next_hop = {63201: arm[0], **dict(zip(arm, (*arm[1:], 1945), strict=True))}
    previous = {63201: P, **dict(zip(arm, (63201, *arm[:-1]), strict=True))}
    # The paid conditions and collections all use local entry ordinals.
    guide = lab["GUIDE"]
    durations = {1945: 207 + 2 * n + 7, 1930: 36, 422: 36}
    for u, count in (extra_drives or {}).items():
        # An independently driven receiver collects every outgoing deposit.
        assert u not in durations and u not in settings and u not in net and u != 1950
        assert isinstance(count, int) and count > 0
        durations[u] = count
    grants = {u: 1 + 3 * q - int(base.stock[loc[u]]) for u, q in durations.items()}
    init = {u: q - 1 for u, (q, _) in settings.items() if q > 1}
    install = grants | init | {1950: 1}
    budget = Counter(install)
    marks = (
        (reply_mark,)
        if isinstance(reply_mark, int) and reply_mark
        else tuple(reply_mark or ())
    )
    assert len(set(marks)) == len(marks)
    budget[1950] += 1 + 3 * len(marks)
    for u in wings:
        budget[u] += n + 3
    for u in helpers:
        budget[u] += 2 * (n + 3)
    for u in net:
        budget[u] += 2 * (n + 4) if dense or u == 63201 else 2 * len(selected) + 2
    bk = guide["reserve"](base, {loc[u]: v for u, v in budget.items()})
    pending = {loc[u]: v for u, v in install.items()}
    step = guide["advance"]
    gate = arm[-1] if pairs else arm[180]
    accepted = Counter()
    reports = Counter()

    def retire(u):
        i = loc[u]
        assert bk.stock[i] > 0
        bk.stock[i] -= 1
        bk.stock[bk.a.sink] += 1

    def aid(u, num):
        if accepted[u] < n + 3:
            accepted[u] += 1
            pending[loc[u]] = num

    delay = None
    pilot_receipts = 0
    reply_count = 0
    admitted = 0
    if target == 189:
        for u in init:
            del pending[loc[u]]
        admitted += sum(pending.values())
        step(bk, pending, limit=1, reverse=rev)
        assert bk.debit[loc[1945]] == 3
        for h in chart(1945):
            retire(h)
        pending = {loc[u]: v for u, v in init.items()}
    while pending or not bk.settled:
        origin = loc[1950]
        parked = max(0, int(bk.stock[origin]) - 1) if bk.debit[loc[1945]] < 6 else 0
        bk.stock[origin] -= parked
        bk.stock[bk.a.sink] += parked
        prev = bk.debit.copy()
        old = bk.hand.copy()
        admitted += sum(pending.values())
        step(bk, pending, limit=1, reverse=rev)
        pending = {}
        bk.stock[origin] += parked
        bk.stock[bk.a.sink] -= parked
        release_on_pilot = pairs and delay is not None
        if delay is not None and not pairs:
            delay -= 1
            if delay == 0:
                bk.stock[bk.a.sink] -= 1
                bk.stock[loc[gate]] += 1
                pending[loc[gate]] = 2
                delay = None
        for i in np.flatnonzero(bk.debit != prev):
            u = names[i]
            count = int(bk.debit[i] - prev[i])
            for j in range(count):
                v = chart(u)[(int(old[i]) + j) % 3]
                keep = True
                if (u, v) == (1945, 1950):
                    pilot_receipts += 1
                    if pilot_receipts in marks:
                        assert (
                            bk.debit[origin] == 1 + 3 * reply_count
                            and bk.stock[origin] == 2
                        )
                        pending[origin] = 3
                if u == 1950 and marks and pilot_receipts >= min(marks):
                    assert count == 3
                    reply_count += int(j == 0)
                    keep = False
                elif u in durations:
                    # The native drain already booked this deposit.
                    if extra_drives and u in extra_drives and not bk.a.active[loc[v]]:
                        assert bk.a.near[i, chart(u).index(v)] == bk.a.sink
                        continue
                    keep = False
                elif u in helpers:
                    keep = v == helpers[u]
                elif u in wings:
                    keep = v in wings[u]
                elif u == 63201:
                    keep = v == P or (v == arm[0] and (dense or reports[u] in selected))
                elif u in net:
                    keep = v == next_hop[u] and v != 1945
                if not keep:
                    retire(v)
                    if release_on_pilot and (u, v) == (1945, gate):
                        bk.stock[bk.a.sink] -= 1
                        bk.stock[loc[gate]] += 1
                        pending[loc[gate]] = 2
                        delay = None
                elif v in wings and u == wings[v][0]:
                    aid(v, 1)
                elif v in helpers and u == helpers[v]:
                    aid(v, 2)
                elif v in net and u == previous[v]:
                    reports[v] += 1
                    if reports[v] > n + 2 and v != 63201:
                        retire(v)
                        continue
                    if (
                        v == gate
                        and late
                        and reports[v] == (n + 1 if dense else len(selected))
                    ):
                        retire(v)
                        delay = 2
                    elif v == 63201:
                        aid(v, 2)
                    else:
                        pending[loc[v]] = 2
        if bk.debit[origin] and bk.stock[origin] == 2:
            retire(1950)
        if checkpoint is not None:
            checkpoint(bk, loc, pending, accepted, reports, delay)
    assert reply_count == len(marks)
    assert delay is None and bk.settled and not pending
    assert np.all(bk.stock >= 0) and np.all(bk.stock[:-1] <= 1)
    assert int(bk.stock.sum()) == int(base.stock.sum()) + admitted
    assert all(
        bk.debit[loc[u]] - base.debit[loc[u]] == 3 * t for u, t in durations.items()
    )
    if inspect is not None:
        inspect(base, bk, loc)
    raw = lab["TURN"]["increments"](guide["pages"](base, loc), guide["pages"](bk, loc))
    return raw


def keys():
    for n in (128, 256):
        for dense, late in ((True, False), (False, False), (False, True)):
            yield n, dense, late, 4, 1603
    for sector, target in ((2, 1603), (2, 189), (4, 189)):
        yield 256, False, False, sector, target


def acquire():
    result = {}
    for n, dense, late, sector, target in keys():
        key = f"{n}/{int(dense)}/{int(late)}/{sector}/{target}"
        original = trial(n, 2, False, late, dense=dense, sector=sector, target=target)
        for width, reverse in ((2, True), (3, False), (3, True)):
            assert original == trial(
                n, width, reverse, late, dense=dense, sector=sector, target=target
            )
        result[key] = original
        print(key, flush=True)
    return result


if __name__ == "__main__":
    long = "--long" in sys.argv
    if long:
        sys.argv.remove("--long")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. --long selects the 2048-interval pair of reports."
        )
    if long:
        result = {}
        for late in (False, True):
            opts = dict(n=2048, dense=False, pairs=True, late=late)
            row = trial(**opts)
            for width, rev in ((2, True), (3, False), (3, True)):
                assert trial(width=width, rev=rev, **opts) == row
            result[str(int(late))] = row
            print("2048", int(late), flush=True)
        path = HERE / "long.json.gz"
    else:
        result = acquire()
        path = HERE / "reports.json.gz"
    data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert data == gzip.decompress(path.read_bytes())
