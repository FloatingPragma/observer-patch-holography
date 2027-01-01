"""Bounded 1486. When can a grant distinguish two preparations?"""

from collections import Counter
from dataclasses import replace
from gzip import decompress, compress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json
import sys


HERE = Path(__file__).resolve().parent
BASE = HERE
R = run_path(str(BASE / "fresh.py"))
P = R["P"]
U = tuple(P["IDS"])
FILES = HERE / "after.json.gz"
N = 24
PROBES = ("start8", "start23", "receipt8", "receipt23")
EXAMPLE = (40, 14)
SECOND = (40, 15)
QUIET = "none"


def cases():
    menu, rows = R["read"]("fresh")
    groups = {}
    for first, j, mode, opts in menu:
        groups.setdefault((first, j), {})[mode] = [
            (first, tuple(h), tuple(b)) for h, b in opts
        ]
    pairs = {
        k: (opts["door"], opts["unit"]) for k, opts in groups.items() if "unit" in opts
    }
    study = sorted({q for options in pairs.values() for side in options for q in side})
    quiet = {}
    for pr, first, j, mode, tests in rows:
        if (first, j) not in pairs:
            continue
        for q, trial in zip(groups[first, j][mode], tests, strict=True):
            assert quiet.setdefault((pr, q), trial[0]) == trial[0]
    assert len(pairs) == 26 and len(study) == 83 and len(quiet) == 166
    return pairs, study, quiet


def take(A, app, idx, pr, q, policy, rev):
    first, h, bits = q
    stock, hand = app.stock.copy(), app.hand.copy()
    ids = [int(idx[u]) for u in U]
    stock[ids] = (1, *bits, 1)
    hand[ids] = h
    native = A["N"]
    blank = native["Settlement"](replace(app, stock=stock, hand=hand))
    blank.advance(reverse=rev)
    assert blank.settled and not blank.debit.any() and not blank.credit.any()
    x, y = map(int, (idx[first], idx[59 - first]))
    extra = {
        "start8": {8: 3},
        "start23": {23: 4},
        "receipt8": {8: 3},
        "receipt23": {23: 4},
        "four": {21: 1, 8: 1},
        "five": {8: 2},
    }[policy]
    bank = native["reserve"](
        blank, {x: 600, y: 600, **{int(idx[u]): n for u, n in extra.items()}}
    )
    # Skip an empty lane before admitting the optional first grant.
    offset = (first - int(bank.progress[0])) % 2
    A["FUND"](bank, {x: 600}, limit=offset, reverse=rev)
    assert not bank.credit.any() and not bank.debit.any()
    todo = dict(extra)
    for step in range(N):
        pay = {y: 600} if step == 1 else {}
        for u, n in list(todo.items()):
            i = int(idx[u])
            if policy == "four":
                due = (
                    bank.debit[i] >= 1
                    if u == 21
                    else (3 + P["slots"](pr)[8].index(21)) in bank.words(i)
                )
            elif policy == "five":
                due = bank.credit[i] >= 5
            else:
                due = policy.startswith("start") or bank.credit[i] >= 1
            if due:
                pay[i] = n
                del todo[u]
        if pay:
            A["FUND"](bank, pay, limit=1, reverse=rev)
        else:
            bank.advance(limit=1, reverse=rev)
    assert not bank.remaining and not todo
    raw = [bank.words(i).tobytes().hex() for i in ids]
    reports = [
        bank.front[k, : int(bank.credit[idx[u]])].tolist()
        for k, u in enumerate((40, 19))
    ]
    log = sorted(
        [u, int(cut), g]
        for u in extra
        for (i, cut), gs in bank.funding_log.items()
        if idx[u] == i
        for g in gs
    )
    return [log, raw, reports]


def acquire(pairs, study):
    A = run_path(str(BASE / "acquire.py"))["A"]
    extra = {side[0] for side in pairs[EXAMPLE]}
    later = extra | {side[0] for side in pairs[SECOND]}
    for pr in (False, True):
        app, idx = A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19)
        for q in study:
            for policy in (
                PROBES
                + (("four",) if q in extra else ())
                + (("five",) if q in later else ())
            ):
                args = (A, app, idx, pr, q, policy)
                row = take(*args, False)
                assert row == take(*args, True)
                yield [pr, *q, policy, *row]


def native(record):
    data = json.dumps(list(acquire(*cases()[:2])), separators=(",", ":")).encode()
    print("Native archive", sha256(data).hexdigest(), flush=True)
    if record:
        with FILES.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert decompress(FILES.read_bytes()) == data


SHA = "3bf4d6d4da35054634ac87cbe19e9883a2b355bff5b5ee3fd2afd7182a67c84d"
# Each element is (next door, available units, marks from 19 and 40).
# The two sponsors' own counters are also their own marks.
PORTS = {u: row for u, row in zip(U, P["NEAR"], strict=True)}
SLOTS = {pr: P["slots"](pr) for pr in (False, True)}
INDEX = {u: i for i, u in enumerate(U)}


def step(state, lane, pr, pay):
    work = list(map(list, state))
    for u, n in pay.items():
        work[INDEX[u]][1] += n
    sent = {}
    events = [[] for u in U]
    for i, u in enumerate(U):
        if u % 2 != lane:
            continue
        r = work[i]
        for _ in range(min(3, r[1] - 1)):
            d = r[0]
            events[i].append((d, *r[2:]))
            r[0] = (d + 1) % 3
            r[1] -= 1
            sent[u, PORTS[u][d]] = tuple(r[2:])
    for i, u in enumerate(U):
        r = work[i]
        for j, v in enumerate(SLOTS[pr][u]):
            if (v, u) not in sent:
                continue
            marks = sent[v, u]
            events[i].append((3 + j, *marks))
            r[1] += 1
            r[2:] = map(max, r[2:], marks)
            if u in (19, 40):
                r[2 + int(u == 40)] += 1
    return tuple(map(tuple, work)), events


def replay(pr, q, probe, log, raw, front):
    first, h, bits = q
    # Both sponsors may be credited here: the second is inactive on the first half.
    state = tuple((door, n, 0, 0) for door, n in zip(h, (601, *bits, 601), strict=True))
    history = [state]
    words = [bytearray() for u in U]
    reports = {40: [], 19: []}
    packets = []
    schedule = {
        "none": {},
        "start8": {0: {8: 3}},
        "start23": {0: {23: 4}},
        "receipt8": {1 + int(first == 40): {8: 3}},
        "receipt23": {1 + int(first == 19): {23: 4}},
        "four": {8: {21: 1}, 10: {8: 1}},
        "five": {10: {8: 2}},
    }[probe]
    cuts = []
    for t in range(N):
        grants = schedule.get(t, {})
        cuts.extend([u, len(words[INDEX[u]]), n] for u, n in grants.items())
        state, events = step(state, (first + t) % 2, pr, grants)
        history.append(state)
        packets.append(events)
        for i, seq in enumerate(events):
            words[i].extend(e[0] for e in seq)
            if U[i] in reports and seq and seq[0][0] >= 3:
                assert len(seq) == 1
                reports[U[i]].append(state[i][2 + int(U[i] == 19)])
    assert sorted(cuts) == log
    for expected, entry in zip(words, raw, strict=True):
        assert bytes.fromhex(entry)[: len(expected)] == expected
        if probe != QUIET:
            assert len(entry) == 2 * len(expected)
    for u, actual in zip((40, 19), front, strict=True):
        assert actual[: len(reports[u])] == reports[u]
    return history, packets


def alphabet(pr, raw, n):
    # Use a named local door and payment direction. No priority bit in the key.
    def word(u):
        assert len(raw[INDEX[u]]) >= 2 * n
        return tuple(
            c if c < 3 else 3 + PORTS[u].index(SLOTS[pr][u][c - 3])
            for c in bytes.fromhex(raw[INDEX[u]])[:n]
        )

    return word(8), word(23)


def collect():
    pairs, study, quiet = cases()
    data = decompress(FILES.read_bytes())
    assert sha256(data).hexdigest() == SHA
    test = {}
    for pr, f, h, b, probe, log, raw, front in json.loads(data):
        q = f, tuple(h), tuple(b)
        assert (pr, q) in quiet
        k = pr, q, probe
        assert k not in test
        history, packets = replay(pr, q, probe, log, raw, front)
        test[k] = raw, front, history, packets
    assert len(test) == 676
    return pairs, quiet, test


def arm(door):
    a, b = door
    changed = [u for u, x, y in zip(U, a[1], b[1], strict=True) if x != y]
    assert len(changed) == 1
    return (10, 3) if changed[0] in (10, 3) else (21, 38)


def options(units):
    # Only the number of issues affects the visit. Extra reserve above
    # three issues can be offered later, with no smaller choice excluded.
    return [0] + [k + 1 - units for k in (1, 2, 3) if k + 1 > units]


def certify(pr, first, inner, a, b, start, deadline, frames):
    # Enumerate common grant choices until the two service conditions agree.
    outside = [i for i, u in enumerate(U) if u not in inner]
    todo = {(a, b)} if a != b else set()
    equal_frames = True
    for t in range(start, deadline):
        lane = (first + t) % 2
        buyers = [i for i in outside if U[i] % 2 == lane and U[i] not in (19, 40)]
        seen = set()
        for x, y in todo:
            assert all(x[i] == y[i] for i in outside)
            assert min(x[i][1] for i in (0, 7)) >= 4
            for gifts in product(*(options(x[i][1]) for i in buyers)):
                pay = {U[i]: n for i, n in zip(buyers, gifts, strict=True)}
                z, ev = step(x, lane, pr, pay)
                w, fx = step(y, lane, pr, pay)
                for i in outside:
                    assert z[i] == w[i]
                    assert [r[0] for r in ev[i]] == [r[0] for r in fx[i]]
                    if ev[i] != fx[i]:
                        equal_frames = False
                if z != w:
                    seen.add((z, w))
        todo = seen
    assert not todo
    if frames:
        assert equal_frames
    return equal_frames


def signature(test, pr, q, kind, n):
    return tuple(alphabet(pr, test[pr, q, kind + str(u)][0], n) for u in (8, 23))


def check():
    pairs, quiet, test = collect()
    histories = {}
    for (pr, q), (log, raw, front, _) in quiet.items():
        histories[pr, q] = replay(pr, q, QUIET, log, raw, front)
    times = Counter()
    for pr in (False, True):
        for (f, j), (door, unit) in pairs.items():
            inner = arm(door)
            for index, (q, p) in enumerate(zip(door, unit, strict=True)):
                (x, ev), (y, fx) = [histories[pr, k] for k in (q, p)]
                for i, u in enumerate(U):
                    if u in inner:
                        continue
                    assert x[0][i] == y[0][i]
                    assert all(e[i] == h[i] for e, h in zip(ev, fx, strict=True))
                t = next(i for i, s in enumerate(x) if s == y[i])
                times[t] += 1
                assert (q == p) == (t == 0) and x[13] == y[13]
                if t == 3:
                    certify(pr, f, inner, x[1], y[1], 1, 3, True)
                same = certify(pr, f, inner, x[10], y[10], 10, 13, False)
                assert (not same) == ((f, j) in (EXAMPLE, SECOND) and index == 0)
                certify(pr, f, inner, x[11], y[11], 11, 13, True)
                for kind, matched in (("start", t == 0), ("receipt", t in (0, 3))):
                    assert (
                        signature(test, pr, q, kind, 11)
                        == signature(test, pr, p, kind, 11)
                    ) == matched
    assert times == {0: 42, 3: 14, 4: 12, 5: 12, 6: 8, 11: 4, 12: 4, 13: 8}
    for kind, n, target in (
        ("start", 10, 164),
        ("start", 11, 166),
        ("receipt", 11, 152),
    ):
        assert len({signature(test, pr, q, kind, n) for pr, q in quiet}) == target
    # An existing pulse attains the remaining upper bound.
    menu, rows = R["read"]("fresh")
    for k, size in ((0, 52), (1, 104), (2, 104)):
        assert (
            len(
                {
                    alphabet(pr, trial[k][1], 210)
                    for pr, f, j, mode, tests in rows
                    if (f, j) in pairs
                    for trial in tests
                }
            )
            == size
        )
    # Only after the pulse comparison identifies a class, use the two-unit
    # control on its matched copies to expose a pre-merge mark at 8.
    combined = set()
    selected = {}
    for pr, f, j, mode, tests in rows:
        if (f, j) not in pairs:
            continue
        for side, trial in enumerate(tests):
            label = alphabet(pr, trial[1][1], 210)
            extra = None
            use = (f, j) in (EXAMPLE, SECOND) and side == 0
            assert selected.setdefault(label, use) == use
            if use:
                q = pairs[f, j][int(mode == "unit")][side]
                ev = test[pr, q, "five"][3]
                assert sum(c >= 3 for step in ev[:10] for c, _, _ in step[1]) == 5
                code = 3 + SLOTS[pr][8].index(3)
                extra = next(m for c, _, m in ev[11][1] if c == code)
            combined.add((label, extra))
    assert len(combined) == 108
    for pr in (False, True):
        door, unit = pairs[EXAMPLE]
        a, b = [test[pr, z[0], "four"] for z in (door, unit)]
        assert all(a[0][i] == b[0][i] for i in (0, 1, 2, 3, 4, 7))
        assert a[1][1][2] == 0 and b[1][1][2] == 2
        for raw, _, _, _ in (a, b):
            w = bytes.fromhex(raw[0])
            pos = [j for j, c in enumerate(w) if c >= 3][2]
            assert (pos - 2) // 3 == 6
        for key, delta in ((EXAMPLE, 2), (SECOND, 1)):
            a, b = [test[pr, z[0], "five"] for z in pairs[key]]
            assert a[1] == b[1] and all(a[0][i] == b[0][i] for i in (0, 1, 2, 3, 4, 7))
            code = 3 + SLOTS[pr][8].index(3)
            for val, row in zip((0, delta), (a, b), strict=True):
                assert (code, 1, val) in row[3][11][1]
    print(
        "Two launch probes separate 166 openings. After the first service 152 remain, after five turns 104. Quiet comparison: 52."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if "--record" in sys.argv or "--native" in sys.argv:
        native("--record" in sys.argv)
    check()
