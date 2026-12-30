"""Buy a complete reporting turn on the two enrolled contacts and retain all signed books."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
KEYS = ("-1/4/1/1603", "-1/4/2/189")
A, B = 417, 160


def report(service, base, loc, pilots, sender, call_mark, reply_mark, mode, live):
    rig = service["A"]
    chart = service["chart"]
    advance = service["advance"]
    receiver = B if sender == A else A
    motors = set(pilots.values())
    start = loc[1950]
    cost = {loc[u]: 1 + 3 * rig["PERIODS"] - int(base.stock[loc[u]]) for u in motors}
    budget = cost | {start: 2, loc[sender]: 3, loc[receiver]: 3}
    cp = rig["reserve"](base, budget)
    advance(cp, cost | {start: int(live)}, limit=0)
    ticks = dict.fromkeys(motors, 0)
    funded = set()
    sent = set()
    added = defaultdict(list)
    active = {}
    prefix = {u: int(base.credit[i] + base.debit[i]) for u, i in loc.items()}
    while not cp.settled:
        ready = []
        if (
            mode != "blank"
            and sender not in funded
            and ticks[pilots[sender]] >= call_mark
        ):
            ready.append(sender)
        if (
            mode in ("reply", "independent")
            and (mode == "independent" or sender in sent)
            and receiver not in funded
            and ticks[pilots[receiver]] >= reply_mark
        ):
            ready.append(receiver)
        for u in ready:
            # If a science unit is waiting it keeps the first three-door-cycle
            # position. Three added grants restore the original final ready door.
            active[str(u)] = [ticks[pilots[u]], int(cp.stock[loc[u]])]
            assert cp.stock[loc[u]] in (1, 2)
            advance(cp, {loc[u]: 3}, limit=0)
            funded.add(u)
        park = (
            max(0, int(cp.stock[start]) - 1)
            if ticks[1945] < 2 or cp.debit[start] > base.debit[start]
            else 0
        )
        cp.stock[start] -= park
        cp.stock[cp.a.sink] += park
        before = cp.debit.copy()
        prev = (cp.credit + cp.debit).copy()
        advance(cp, limit=1)
        cp.stock[start] += park
        cp.stock[cp.a.sink] -= park
        for u in (*motors, *(funded - sent)):
            ix = loc[u]
            n = int(cp.debit[ix] - before[ix])
            if not n:
                continue
            if u in motors:
                assert n == 3
                ticks[u] += 1
            else:
                assert n in (3, 4)
                sent.add(u)
                issue = [j for j, x in enumerate(cp.words(ix)[prev[ix] :]) if x % 8 < 3]
                assert len(issue) == n
                # The last three outputs traverse each distinct door once.
                numbered = issue[-3:]
                turn = [chart(u)[int(cp.words(ix)[prev[ix] + j]) % 8] for j in numbered]
                assert set(turn) == set(chart(u))
                added[str(u)].extend(int(prev[ix]) + j - prefix[u] for j in numbered)
            for v in chart(u):
                vi = loc[v]
                if u in funded:
                    slot = list(cp.priority[vi]).index(ix)
                    incoming = [
                        j
                        for j, x in enumerate(cp.words(vi)[prev[vi] :])
                        if x % 8 == 3 + slot
                    ]
                    assert incoming
                    added[str(v)].append(int(prev[vi]) + incoming[-1] - prefix[v])
                cp.stock[vi] -= 1
                cp.stock[cp.a.sink] += 1
        assert cp.stock.min() >= 0
    assert (
        sent == ({"one": {sender}, "reply": {sender, receiver}, "independent": {sender, receiver}, "blank": set()}[mode])
    )
    assert set(ticks.values()) == {36}
    raw = rig["TURN"]["increments"](rig["pages"](base, loc), rig["pages"](cp, loc))
    return {
        "raw": raw,
        "added": {u: sorted(v) for u, v in added.items()},
        "started": active,
    }


def run(width, first):
    m = run_path(str(first / "acquire.py"))
    s = m["S"]
    rig = m["A"]
    phase = s["S"]["read"]["load"](first.parents[1] / "phase.json.gz")
    old = s["S"]["read"]["load"](first / "labels.json.gz")
    cases = {}
    for key, bank, loc, *rest in rig["openings"](width, -1):
        name = "-1/" + key
        if name not in KEYS:
            continue
        path = s["S"]["read"]["free_path"](phase[name]["bare"], 1950)
        rows = {}
        for ink in (0, 3):
            base, pilots = s["arrange"](bank, loc, path, "normal", ink)
            for live in (True, False):
                for c, r in ((14, 14), (12, 16), (20, 20)):
                    for u in (A, B):
                        for mode in ("blank", "one", "reply"):
                            row = report(s, base, loc, pilots, u, c, r, mode, live)
                            if mode == "blank" and (live or ink == 3):
                                expected = old[name][str(ink) if live else "quiet"]
                                assert row["raw"] == expected
                            rows[f"{ink}/{int(live)}/{c}/{r}/{u}/{mode}"] = row
        cases[name] = rows
    assert set(cases) == set(KEYS)
    return cases


if __name__ == "__main__":
    args = sys.argv[1:]
    record = "--record" in args
    args = [x for x in args if x != "--record"]
    if not __debug__ or len(args) > 1:
        raise SystemExit("Use assertions and optionally the first_receipt directory.")
    first = Path(args[0]).resolve() if args else HERE.parent
    data = run(3, first)
    assert data == run(4, first)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "mark_reports.json.gz"
    if record:
        with path.open("xb") as fh:
            fh.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("144 exposures reproduce at both collars (288 physical runs).")
