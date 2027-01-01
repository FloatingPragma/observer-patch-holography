"""Predict both senders' books without either of their target records."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "read.py"))
P, T, S = F["P"], F["T"], F["S"]
ARMS = S["A"], S["B"]


def forward(device, grants):
    """Continue a calibrated opening. No target words, active list or ending."""
    roster, start, sink = device
    opening = {v: x[2:] for v, x in start.items()}
    books, _, _ = S["continue_opening"](roster, sink, opening, grants)
    return {u: S["answer"](u, b, roster) for u, b in books.items()}


def unpack(device, record):
    return {
        int(v): S["answer"](int(v), bytes.fromhex(w), device[0])
        for v, w in record["words"].items()
    }


def calibrate(row, high):
    roster = {int(v): x for v, x in row["roster"].items()}
    start = row["start"].copy()
    for v, (a, b, x) in high["extra"].items():
        roster[int(v)] = [a, b]
        start[v] = x
    device = (roster, start, row["sink"])
    assert len(roster) == 295 and set(high["words"]) == set(start)
    assert forward(device, {int(v): 12 for v in row["collar"]["grants"]}) == unpack(
        device, high
    )
    return device


def infer(readers):
    """Verify that just the named prefixes suffice for the first certificate."""
    prefix = {}
    grants = {}
    for s, watch in F["WATCH"].items():
        tapes = {v: readers[v] for v in watch}
        certs = F["weigh"](s, tapes, 35)
        if not certs:
            return None
        g, m, proof = certs[0]
        cut = {}
        for v in watch:
            end = 1 + max(i for h, i in proof if h == v)
            word, marks = tapes[v]
            prefix[v] = word[:end]
            cut[v] = prefix[v], marks[: sum(a for a, _ in prefix[v])]
        assert F["weigh"](s, cut)[0] == (g, m, proof)
        grants[s] = g
    return grants, prefix


def predict(devices, base, readers):
    hidden = infer(readers)
    if hidden is None:
        return None
    grants, prefix = hidden
    valid = {}
    for key, d in devices.items():
        w = forward(d, base | grants)
        if all(w[v][: len(z)] == z for v, z in prefix.items()):
            valid[key] = w
    return grants, prefix, valid


def meeting(w, start):
    a, b = (P["log"](w, start, u) for u in (31, 46))
    i = P["locate"](a, 1, 46, 37)
    if i is None:
        return ()
    for j, inc, v, n in a[i + 1 :]:
        if not inc and v == 46:
            t = P["locate"](b, 1, 31, n)
            return (a[i][0], j, n, b[t][0])
    return (a[i][0],)


def through(word, n):
    for i, (inc, u) in enumerate(word):
        if inc and u == 31:
            n -= 1
            if not n:
                return word[: i + 1]
    raise ValueError("missing prefix")


def full_turns(device, base):
    """Saturate 31 for 35 services. Find the least grant that permits this."""
    roster, start, sink = device
    hand = {int(v): x[3] for v, x in start.items()}
    available = {int(v): x[2] - 1 + base.get(int(v), 0) for v, x in start.items()}
    assert 31 not in base and available[31] == 0
    out = {14: [], 46: []}
    need = 0
    for lane in range(69):
        arrivals = {}
        for v in available:
            if v % 2 == lane % 2:
                continue
            if v == 31:
                need = max(need, 3 * (lane // 2 + 1) - available[31])
            for _ in range(3 if v == 31 else min(3, available[v])):
                u = roster[v][0][hand[v]]
                hand[v] = (hand[v] + 1) % 3
                if v in out:
                    out[v].append((0, u))
                if v != 31:
                    available[v] -= 1
                if u != sink:
                    arrivals.setdefault(u, []).append(v)
        for v, t in arrivals.items():
            available[v] += len(t)
            if v in out:
                out[v].extend((1, u) for u in sorted(t, key=roster[v][1].index))
    return need, {v: through(tuple(w), 35) for v, w in out.items()}


def fallback(devices, base, readers):
    """If two stamps did not separate, bound every possible nonnegative grant."""
    value, _, proof = F["weigh"](50, {v: readers[v] for v in (73, 77)}, 35)[0]
    prefix = {v: through(readers[v][0], 35) for v in (14, 46)}
    for v in (73, 77):
        prefix[v] = readers[v][0][: 1 + max(i for h, i in proof if v == h)]
    lo = max(
        m - x
        for v in (14, 46)
        for m, (x, _) in F["direct"](31, v, *readers[v], 35).items()
    )
    fits = []
    for arm, device in devices.items():
        need, unlimited = full_turns(device, base | {50: value})
        assert any(unlimited[v] != prefix[v] for v in (14, 46))
        for g in range(lo, need):
            w = forward(device, base | {31: g, 50: value})
            if all(w[v][: len(z)] == z for v, z in prefix.items()):
                fits.append((arm, g, w))
    ((key, n, books),) = fits
    return {31: n, 50: value}, prefix, {key: books}


def evaluate(transfer=False):
    data = T["read"](HERE / "orders.json.gz")
    old = T["read"](HERE.parent / "fresh.json.gz")[S["A"]]
    past_marks = T["read"](HERE / "earlier.json.gz")
    source = T["read"](HERE.parents[4] / "source.json.gz")
    assert set(data) == set(ARMS)
    devices = {arm: calibrate(source[arm], data[arm].pop("high")) for arm in ARMS}
    assert all(devices[S["A"]][0][v] == devices[S["B"]][0][v] for v in (14, 46, 73, 77))
    if transfer:
        data = T["read"](HERE / "transfer.json.gz")
        assert set(data) == set(ARMS)
    assert {d[1]["5"][0] for d in devices.values()} == {151, 152}
    base = {
        int(v): 7 for v in source[S["A"]]["collar"]["grants"] if int(v) not in (31, 50)
    }
    assert set(past_marks) == {"10-6", "10-7"}
    older = {}
    for label, front in past_marks.items():
        older[label] = dict(old[label], front=front | old[label]["front"])
    stats = Counter()
    misses = []
    outcomes = {}
    for arm, series in data.items() if transfer else [(S["A"], older), *data.items()]:
        fresh = series is not older
        if fresh:
            assert set(series) == {
                f"{x}-{y}" for x, y in product(range(3, 12), repeat=2)
            }
        supplied = base | ({14: 6, 46: 8} if fresh else {})
        if transfer:
            supplied.update({0: 6, 25: 8})
        control = forward(devices[arm], supplied | {31: 7, 50: 7})
        roster, start, _ = devices[arm]
        for label, record in series.items():
            front = {int(v): z for v, z in record["front"].items()}
            readers = {
                u: (
                    S["answer"](
                        u, bytes.fromhex(record["words"][str(u)]), devices[S["A"]][0]
                    ),
                    front[u],
                )
                for u in front
            }
            result = predict(devices, supplied, readers)
            if not result:
                misses.append((arm, label))
                result = fallback(devices, supplied, readers)
            grants, prefix, valid = result
            predictions = {a: meeting(w, devices[a][1]) for a, w in valid.items()}
            # Separate follow-up. Read up to entry 129 at 14 if still ambiguous.
            extended = dict(prefix)
            if len(valid) > 1 and len(prefix[14]) < 129:
                extended[14] = readers[14][0][:129]
                assert (
                    len(extended[14]) == 129
                    and sum(inc for inc, v in extended[14] if v == 31) <= 35
                )
            refined = {
                k: w
                for k, w in valid.items()
                if w[14][: len(extended[14])] == extended[14]
            }
            # Unblind the inputs and the target books only for scoring.
            assert tuple(map(int, label.split("-"))) == (grants[31], grants[50])
            obs = unpack(devices[arm], record)
            assert valid[arm] == obs
            assert record["loss"] + sum(1 - start[str(v)][2] for v in obs) == sum(
                (supplied | grants).values()
            )
            actual = meeting(obs, start)
            assert predictions[arm] == actual
            past = F["check_marks"](obs, source[arm], front)
            if not fresh:
                outcomes[label] = actual
                continue
            assert arm in refined
            credit = start["5"][0]
            assert [
                w for k, w in refined.items() if devices[k][1]["5"][0] == credit
            ] == [obs]
            if len(refined) > 1:
                stats["two at end", len(actual)] += 1
            if len(valid) > 1:
                stats["two before", len(actual)] += 1
            stats["refined books"] += len(refined) == 1
            stats["refined tuple"] += len({predictions[k] for k in refined}) == 1
            extra = (arm, label) in misses
            stats["certified"] += not extra
            stats["openings", len(valid)] += 1
            stats["same return"] += len(set(predictions.values())) == 1
            stats["same books"] += all(w == obs for w in valid.values())
            stats["control"] += meeting(control, start) == actual
            stats["control books"] += control == obs
            stats["books"] += len(obs)
            stats["entries"] += sum(map(len, obs.values()))
            stats["length", len(actual)] += 1
            if len(actual) == 4:
                stats["wait", actual[1] - actual[0]] += 1
            if actual:
                logs = {v: P["log"](obs, start, v) for v in prefix}
                when = logs[46][P["locate"](logs[46], 0, 31, 37)][0]
                events = [(v, len(z) - 1) for v, z in prefix.items()]
                assert all(z[-1][0] for z in prefix.values())
                stats["prior", extra, F["prior"](events, logs, past, when)] += 1
                if prefix != extended:
                    # If entry 129 is outgoing, require the next incoming event too.
                    nxt = next(i for i in range(128, len(logs[14])) if logs[14][i][1])
                    stats[
                        "extension prior", F["prior"]([(14, nxt)], logs, past, when)
                    ] += 1
            if not extra:
                stats["original tuple"] += len(set(predictions.values())) == 1
                stats["original books"] += len(valid) == 1
            if not transfer and len(set(predictions.values())) > 1:
                assert label == "4-11" and predictions == {
                    S["A"]: (204, 206, 37, 190),
                    S["B"]: (204, 206, 37, 189),
                }
                assert valid[S["A"]][14][:128] == valid[S["B"]][14][:128]
                assert valid[S["A"]][14][128] != valid[S["B"]][14][128]
    print("missing", len(misses), misses[:4], "old", outcomes, "new", stats)
    return stats, outcomes, misses


def check():
    for transfer in (False, True):
        stats, old, missing = evaluate(transfer)
        assert old == (
            {}
            if transfer
            else {"10-6": (202, 203, 38, 189), "10-7": (202, 204, 38, 189)}
        )
        assert stats["certified"] == 157 and len(missing) == 5
        assert stats["original tuple"] == (157 if transfer else 155)
        assert stats["original books"] == (103 if transfer else 91)
        assert stats["refined tuple"] == 162
        assert stats["refined books"] == (150 if transfer else 160)
        assert (
            stats["control"] == (4 if transfer else 5) and stats["control books"] == 2
        )
        assert (stats["books"], stats["entries"]) == (
            (39014, 1599164) if transfer else (39010, 1598820)
        )
        assert tuple(stats["length", i] for i in (0, 1, 4)) == (
            (54, 13, 95) if transfer else (54, 14, 94)
        )
        assert tuple(stats["wait", i] for i in range(4)) == (
            (20, 29, 45, 1) if transfer else (12, 31, 50, 1)
        )
        assert (stats["prior", False, True], stats["prior", True, True]) == (103, 5)
        assert stats["extension prior", False] == 0
        assert stats["extension prior", True] == (8 if transfer else 16)
        assert tuple(stats["two before", i] for i in (0, 1, 4)) == (
            (46, 4, 4) if transfer else (50, 8, 8)
        )
        assert stats["two at end", 0] == (12 if transfer else 2)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
