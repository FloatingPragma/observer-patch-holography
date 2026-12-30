"""Commission repeated reciprocal coupons on one pair of locally driven clocks."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE.parents[1] / "acquire.py"))
M, SOURCE, PAY = RIG["M"], RIG["SOURCE"], RIG["PAY"]
STARTS = tuple(range(3, 304, 15))
DEFAULT = {
    name + ("/active" if active else "/idle"): dict(
        base=base, switches=sw, active=active
    )
    for name, base, sw in (
        ("vacant", "blank", {}),
        ("sham", "blank", {2: (0, 1)}),
        ("late", "blank", {2: (1, 0)}),
        ("early", "direct", {}),
    )
    for active in (False, True)
}


def capture(width, programs, *, requests=STARTS, end_mark=313):
    import numpy as np
    from continuation import reserve, advance_reserved

    if (
        not requests
        or any(b - a <= 9 for a, b in zip(requests, requests[1:]))
        or requests[-1] + 8 > end_mark
    ):
        raise ValueError("Separate complete episodes and retain a closing mark.")
    reference = RIG["P"]["GATES"][str(width)]
    b, c = reference["sources"]
    sample = reference["trials"]["blank"]["opening_bids"][1][-1]
    _, e = M["flight"](c, sample, reference["roster"])
    arms = iter(RIG["P"]["ARMS"])
    start_to_episode = {
        k: (j, first)
        for j, t in enumerate(requests)
        for k, first in ((t, True), (t + 6, False))
    }

    def mount(opening, pairs, loc, register, words, clock, bids):
        arm = next(arms)
        cases = {n: x for n, x in programs.items() if x["base"] == arm}
        if not cases:
            return {}

        def driver(h, other):
            return min(
                s
                for s in register(h)["doors"]
                if s not in (None, other, b)
                and not {b, None, other}.intersection(register(s)["doors"])
            )

        de, dc = driver(e, c), driver(c, e)
        assert de not in register(dc)["doors"]
        taps = set(register(de)["doors"]) | set(register(dc)["doors"])
        zone = {c, e}
        for _ in range(4):
            zone |= {v for h in zone for v in register(h)["doors"] if v is not None}
        sham = min(
            h for h in zone - taps - {b, c, e, de, dc} if opening.stock[loc(h)] == 0
        )
        extra = [] if opening.stock[loc(e)] else [loc(e)]
        quiet = reserve(opening, extra)
        advance_reserved(quiet, extra)
        assert quiet.settled and not words(opening, quiet)
        initial = bids(quiet)
        result = {}
        for name, program in cases.items():
            active = program["active"]
            operations = program["switches"]
            assert all(
                0 < k < end_mark and all(not (t <= k <= t + 7) for t in requests)
                for k in operations
            )
            grants = {
                loc(h): 3 * (end_mark + 3) + 1 - int(quiet.stock[loc(h)])
                for h in (de, dc)
            }
            budget = Counter(grants)
            budget.update(
                {loc(e): 6 * len(requests) + 2, loc(c): 3 * len(requests) + 2}
            )
            for ds, df in operations.values():
                budget[loc(c)] += max(0, ds)
                budget[loc(sham)] += max(0, df)
            bank = reserve(quiet, budget)
            advance_reserved(bank, grants, limit=0)
            turns = Counter()
            science = []
            retired = []
            episodes = []
            switches = []
            episode = None

            def address(slot):
                return 2 * bank.a.names[slot // 2] + slot % 2

            def take(h):
                assert bank.stock[loc(h)] >= 1
                bank.stock[loc(h)] -= 1
                bank.stock[bank.a.sink] += 1

            def sensor(h):
                for n in range(3):
                    pool = [loc(h)] * n
                    copy = reserve(bank, pool)
                    advance_reserved(copy, pool, limit=0)
                    if PAY(copy, loc(h)) is not None:
                        return n
                raise AssertionError("Unfunded source readout")

            def snap():
                return dict(
                    C_version=sum(clock(bank, c)),
                    E_version=sum(clock(bank, e)),
                    bids=bids(bank),
                    sham_bid=sensor(sham),
                )

            def put_turn(h, n, phase):
                advance_reserved(bank, {loc(h): 3}, limit=0)
                for _ in range(n):
                    k = loc(h)
                    assert PAY(bank, k) is not None
                    v = register(h)["doors"][int(bank.words(k)[-1]) % 8]
                    t = [h, v, sum(clock(bank, h)), sum(clock(bank, v))]
                    if h == e and v == c:
                        episode[phase] = t
                        science.append([f"{phase}/{episode['index']}", *t])
                    else:
                        retired.append([f"{phase}/{episode['index']}", *t])
                        take(v)

            while turns[de] < end_mark:
                before = bank.credit + bank.debit
                bank.advance(limit=1)
                after = bank.credit + bank.debit
                issues = []
                receipts = {}
                for slot in np.flatnonzero(before != after):
                    k = int(slot)
                    if k == bank.a.sink:
                        continue
                    h = address(k)
                    for ver, raw in enumerate(
                        bank.words(k)[before[k] :], int(before[k]) + 1
                    ):
                        op = int(raw) % 8
                        if op < 3:
                            issues.append((h, register(h)["doors"][op], ver))
                        else:
                            receipts[register(h)["incoming"][op - 3], h] = ver
                tick = set()
                for p, q, i in issues:
                    ticket = [p, q, i, receipts[p, q]]
                    if p in (de, dc):
                        retired.append(["clock", *ticket])
                        take(q)
                        tick.add(p)
                    else:
                        assert (
                            (p, q) == (c, e)
                            and episode is not None
                            and "reply" not in episode
                        )
                        episode["reply"] = ticket
                        science.append([f"reply/{episode['index']}", *ticket])
                        take(e)
                turns.update(tick)
                k = turns[de]
                if de in tick and k in operations:
                    assert episode is None or "reset" in episode
                    dC, dS = operations[k]
                    assert dC in (-1, 0, 1) and dS in (-1, 0, 1)
                    change = {"mark": k, "deltas": [dC, dS], "before": snap()}
                    for h, d in ((c, dC), (sham, dS)):
                        if d > 0:
                            assert bank.stock[loc(h)] == 0
                            advance_reserved(bank, {loc(h): 1}, limit=0)
                        elif d < 0:
                            assert bank.stock[loc(h)] == 1
                            take(h)
                    change["after"] = snap()
                    switches.append(change)
                if active and de in tick and k in start_to_episode:
                    index, first = start_to_episode[k]
                    if first:
                        assert episode is None or "reset" in episode
                        episode = {
                            "index": index,
                            "start": k,
                            "stock": int(bank.stock[loc(c)]),
                            "before": snap(),
                        }
                        episodes.append(episode)
                        bank.mask[loc(e)] |= 8
                    put_turn(e, 3, "request" if first else "second")
                    if first:
                        bank.mask[loc(c)] |= 16
                if (
                    episode is not None
                    and "reply" in episode
                    and "second" in episode
                    and "reset" not in episode
                ):
                    take(c)
                    episode["withdraw_version"] = sum(clock(bank, c))
                    put_turn(c, 2, "reset")
                    take(c)
                    assert bank.stock[loc(c)] == episode["stock"]
                    episode["reset"] = snap()
            assert len(episodes) == (len(requests) if active else 0) and all(
                "reset" in ep for ep in episodes
            )
            fresh = words(quiet, bank)
            result[name] = dict(
                homes=[b, c, e, de, dc, sham],
                turns=[turns[de], turns[dc]],
                switches=switches,
                original_bids=initial,
                final_bids=bids(bank),
                episodes=episodes,
                science=science,
                retired=retired,
                words=fresh,
                prior={h: bytes(quiet.words(loc(int(h)))).hex() for h in fresh},
            )
        return result

    return SOURCE["MOUNT"](width, continuation=mount, pending_at_20=False)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    payload = json.dumps(
        {str(w): capture(w, DEFAULT) for w in (14, 18)},
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(gzip.compress(payload, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == payload
    print("All periodically probed and silent clock books reproduced.")
