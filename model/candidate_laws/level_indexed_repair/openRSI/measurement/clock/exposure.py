"""Clock contrasts from distinct receipts. Run beside reciprocity.py."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "reciprocity.py"))
SRC = R["SRC"]


def omissions(bits):
    missed = [j for j in bits if not bits[j]]
    return [(a, b) for a, b in zip(missed, missed[1:]) if b - a != 4]


def step(state):
    # F's cyclic doors are Y,V,U. Y's last door returns to F.
    q, t, i, k = state
    count = min(3, t)
    funds = q + 2 + int(k + count >= 3)
    paid = [(i + j) % 3 for j in range(min(3, funds))]
    new = (
        funds - len(paid),
        t - count + int(0 in paid),
        (i + len(paid)) % 3,
        (k + count) % 3,
    )
    return new, tuple(int(j in paid) for j in (2, 1, 0))


def structural():
    states = set(product([0], range(2), range(3), range(3)))
    for n in (10, 8):
        states = {step(s)[0] for s in states}
        assert len(states) == n
    assert {step(s)[0] for s in states} == states
    counts = Counter()
    for start, (cash, leaf) in product(states, ((1, 0), (0, 1), (2, 0), (0, 2))):
        s = start
        history = []
        for date in range(-11, 17):
            if date == 1:
                assert s == start
                q, t, i, k = s
                s = (q + cash, t + leaf, i, k)
            s, report = step(s)
            history.append(report)
            if date == 4:
                assert s in states
        u, v, y = [
            dict(zip(range(-11, 17), col, strict=True))
            for col in zip(*history, strict=True)
        ]

        def gap(x):
            rows = omissions(x)
            if not rows:
                return 4
            ((a, b),) = rows
            return b - a

        widths = tuple(map(gap, (u, v, y)))
        if cash == 1:
            lag = 3 - interval(u, v, -8)
            assert widths == (7 - lag, 4 + lag, 7 - lag)
            assert interval(u, v, 5) == lag
            check_gap(u, v, lag)
            check_leaf(u, v, y, lag)
        else:
            assert 6 not in widths
        counts[cash, leaf, widths] += 1
    assert counts[1, 0, (5, 6, 5)] == counts[1, 0, (6, 5, 6)] == 4
    return counts


def interval(u, v, start):
    def miss(bits):
        (j,) = (j for j in range(start, start + 4) if not bits[j])
        return j

    return (miss(v) - miss(u)) % 4


def check_gap(u, v, lag):
    # Either payee can be the one with the long gap. It needs only its own
    # identity and gap endpoints. Predict the other payee's book.
    hits = [
        (idx, a, b)
        for idx, row in enumerate((u, v))
        for a, b in omissions(row)
        if b - a == 6
    ]
    ((idx, a, b),) = hits
    predicted = 1 + idx
    assert predicted == lag
    other = (v, u)[idx]
    for j in range(1, 9):
        assert other[b + j] == int(j % 4 != predicted)
    # Keeping the pre-intervention offset predicts a payment there.
    assert other[a + predicted - 4] and not other[b + predicted]
    return idx


def check_leaf(u, v, y, lag):
    # The calibrated Y marks identify this gap without reading U,V or F.
    a, b = next((a, b) for a, b in reversed(omissions(y)) if b - a in (5, 6))
    predicted = 7 - (b - a)
    assert lag == predicted
    for j in range(1, 9):
        assert u[b + j] == int(j % 4 != 1)
        assert v[b + j] == int(j % 4 != 1 + predicted)


def records(u, v):
    # Every complete repeat in the two books, including all overlapping repeats.
    lag = None
    first = {}
    longer = set()
    for t in range(1, 98):

        def repeat(bits):
            return sum(bits[j] for j in range(t, t + 4)) == 3 and all(
                bits[j] == bits[j + 4] for j in range(t, t + 4)
            )

        if not (repeat(u) and repeat(v)):
            continue
        gap = interval(u, v, t)
        assert gap in (1, 2)
        if lag is None:
            lag = 3 - gap

        def pair(j):
            return u[j], v[j + lag]

        for j in range(t + 2, t + 6):
            code = sum(
                (u[k] == v[k + lag]) << n for n, k in enumerate((j, j - 2, j - 1))
            )
            first.setdefault((code, *pair(j)), j)
            longer.add((code, *pair(j), u[j - 1]))
    return lag, first, sorted(v for v, *_ in longer)


def live_test():
    """One joint report on dates accepted as F receives its payments."""
    reader = run_path(str(SRC["HERE"] / "live" / "read.py"))
    counts = Counter()
    challenge = {}
    for f, key, pairs, pulse in reader["source_words"]():
        dates = list(reader["dates"](pairs))
        page = {j: (v, b) for _, j, v, b in dates}
        samples = [list(reader["keep"](dates, i)) for i in range(3)]
        if pulse is None:
            assert all(len(row) < 8 for row in samples)
            counts[None] += 1
            continue
        lag = dates[0][0] - dates[0][1]
        zero, signed, late, both = [], [], [], []
        residual = Counter()
        for i, row in enumerate(samples):
            assert len(row) == 8
            joint = Counter((int(page[j][1]), int(pairs[j+3][0])) for _, j, _ in row)
            both.append(tuple(joint[a, b] for a, b in ((0, 0), (0, 1), (1, 0), (1, 1))))
            zero.append(sum(not page[j][1] for _, j, _ in row))
            signed.append(sum(R["sign"](i & v) for _, j, v in row if not page[j][1]))
            late.append(sum((R["sign"](i & v) == 1) == bool(pairs[j + 3][0])
                            for _, j, v in row))
            for t, j, v in row:
                assert t == j + lag and t < j + 4 <= 104 and page[j][0] == v
                path = tuple(page[j + k][0] for k in range(5))
                assert path[1:] == tuple(R["TURN"][a] for a in path[:-1])
                residual[path, int(page[j][1])] += R["sign"](i & v)
        stopped = (7,) * 5
        diff = {k: x for k, x in residual.items() if x}
        sign = 1 if zero == [2, 1, 2] else -1
        assert zero == ([2, 1, 2] if sign == 1 else [2, 2, 3])
        assert signed == ([2, 1, -2] if sign == 1 else [2, 0, -3])
        assert sum(late) == 11
        assert diff == {(stopped, 0): sign, (stopped, 1): -sign}
        assert tuple(both) == {
            (1, 1): ((2, 0, 0, 6), (1, 0, 0, 7), (2, 0, 0, 6)),
            (2, 1): ((0, 2, 2, 4), (0, 1, 1, 6), (0, 2, 2, 4)),
            (2, -1): ((0, 2, 2, 4), (0, 2, 1, 5), (0, 3, 2, 3)),
        }[lag, sign]
        counts[lag, sign] += 1
        if f == 663005 and key in ("01leaf", "07four"):
            assert lag == 2 and key not in challenge
            challenge[key] = sign
    print("Online dates by lag and residual sign", dict(counts), challenge)
    assert counts == {None: 32, (1, 1): 128, (2, 1): 80, (2, -1): 48}
    assert challenge == {"01leaf": 1, "07four": -1}


def pending_test(signature, effects):
    # Verify signed mixture identities even before aggregating by bit and code.
    codes = [v for v, _, _, _ in signature]
    bits = [b for _, _, _, b in signature]
    assert codes == [1, 2, 5, 6, 7, 7]
    assert bits[:4] == [1, 1, 1, 0]
    assert sum(bits[4:]) in (1, 2)
    weights = []
    signed = []
    for i in range(3):
        s = [effects["S" + str(i)][v] for v in codes]
        mass = [Q(1, 4) if x == effects["S3"][v] else Q(1, 8)
                for x, v in zip(s, codes, strict=True)]
        assert sum(mass) == 1
        weights.append(sum(m for b, m in zip(bits, mass, strict=True) if b == 0))
        row = [x*m for x, m in zip(s, mass, strict=True)]
        for j in range(3):
            score = sum(x*effects["S" + str(j)][v] for x, v in zip(row, codes, strict=True))
            assert score == (1 if i == j else -Q(1, 2))
        signed.append(row)
    assert all(sum(col) == 0 for col in zip(*signed, strict=True))
    eighths = tuple(x*8 for x in weights)
    assert eighths == ((3, 2, 3) if sum(bits) == 4 else (1, 1, 2))
    return tuple(map(int, eighths))


def contrast(codes, panel):
    def signal(name):
        return [panel[name][v] * panel["S3"][v] for v in codes]

    def covariance(x, y):
        return len(x) * sum(a * b for a, b in zip(x, y, strict=True)) - sum(x) * sum(y)

    for i in R["SHARP"]:
        x = signal("S" + str(i))
        assert x.count(1) == 2
        ends = R["endpoint"](codes, i, panel)
        for name in panel:
            slope = Q(covariance(x, signal(name)), covariance(x, x))
            assert Q(1 + slope, 2) == R["reading"](ends, i, name, panel)
    assert R["detector"](codes, panel) == [14, 8, 2, 8, 2]
    for m in (1, 3):
        altered = [1, 2, 5, 6] + [7] * m
        ends = R["endpoint"](altered, 1, panel)
        assert R["reading"](ends, 1, "S0", panel) == Q(1, 2 + m)


def home(run, h, p, chart):
    index = 3 + chart[h][1].index(p)
    ordinal = [0]
    word = bytes.fromhex(run["words"][str(h)])
    for j, op in enumerate(word):
        if op >= 3:
            ordinal.append(ordinal[-1] + int(op == index))
        if ordinal[-1] == 104:
            break
    assert ordinal[-1] == 104
    return ordinal, (word[: j + 1], run["marks"][1][: len(ordinal) - 1])


def leaf(stamps, cal):
    dates = [cal[n] + 1 for n in stamps if n < len(cal) and cal[n] < 104]
    assert dates == sorted(set(dates))
    return {j: int(j in dates) for j in range(1, 105)}


def replay():
    base, register, controls = Counter(), Counter(), Counter()
    signatures = set()
    flagged = Counter()
    for label, digest in SRC["DIGESTS"].items():
        for lab in SRC["archive"](SRC["HERE"] / (label + ".json.gz"), digest):
            p, h, d, _, _, f, y = sites = lab["sites"]
            chart = {int(k): v for k, v in lab["chart"].items()}
            doors = chart[f][0]
            first = (doors.index(y) + 1) % 3
            assert sorted(chart[y][0]) == [-1, -1, f]
            if label == "books":
                cal, _ = home(lab["runs"]["00free"], h, p, chart)
            for key, run in lab["runs"].items():
                pay = SRC["ORBIT"]["payees"](run["words"], chart, sites)
                local = bytes.fromhex(run["words"][str(f)])
                assert pay == SRC["ORBIT"]["read_f"](local, chart[f], p, d, y)[1]
                u, v = (
                    {j: int(row[k]) for j, row in enumerate(pay, 1)}
                    for k in ((p, d).index(doors[(first + i) % 3]) for i in (1, 0))
                )
                lag, rows, longer = records(u, v)
                _, old, _, code, raw = SRC["M"]["read"](local, doors, y)
                assert lag == old and all(code(j) == w for (w, _, _), j in rows.items())
                counts = sorted(w for w, _, _ in rows)
                if key[2:] == "free":
                    assert counts == [1, 2, 5, 6] and all(
                        b - a != 6 for z in (u, v) for a, b in omissions(z)
                    )
                    base[f, None] += 1
                else:
                    assert counts == [1, 2, 5, 6, 7, 7] and longer == [
                        1,
                        2,
                        5,
                        6,
                        7,
                        7,
                        7,
                    ]
                    assert (7, 0, 0) in rows and (7, 1, 1) in rows
                    base[f, check_gap(u, v, lag)] += 1
                    signatures.add(tuple(sorted(rows)))
                    marked = tuple(sorted((*k, u[j + lag - 1]) for k, j in rows.items()))
                    flagged[lag, marked] += 1
                if label != "books":
                    continue
                current, hrecord = home(run, h, p, chart)
                assert cal == current
                recovered = leaf(run["marks"][0], cal)
                assert all(
                    recovered[j] == int(doors.index(y) in raw[j - 1]) for j in recovered
                )
                if key[2:] != "free":
                    check_leaf(u, v, recovered, lag)
                    register[f, lag] += 1
                else:
                    assert not any(b - a in (5, 6) for a, b in omissions(recovered))
                if key[2:] in ("home", "zero"):
                    _, blank = home(lab["runs"][key[:2] + "free"], h, p, chart)
                    assert (hrecord == blank) == (lag == 2)
                    controls[lag, hrecord == blank] += 1
    assert base == {
        (f, k): n for f in (663005, 1727667) for k, n in ((0, 64), (1, 64), (None, 16))
    }
    assert register == {(f, k): 56 for f in (663005, 1727667) for k in (1, 2)}
    assert controls == {(1, False): 32, (2, True): 32}
    assert len(signatures) == 2
    for panel in R["observed"]():
        for sig in signatures:
            contrast([v for v, _, _ in sig], panel)
        observed = Counter()
        for (lag, sample), n in flagged.items():
            observed[lag, pending_test(sample, panel)] += n
        assert observed == {(1, (3, 2, 3)): 128, (2, (3, 2, 3)): 48, (2, (1, 1, 2)): 80}
    print("Lag and zero-bit counts per eight on Z,L,R", dict(observed))
    print("Six-group omissions and blanks by F", dict(base))
    print("Y forecasts by F and lag", dict(register))
    print("H identical to free by lag", dict(controls))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print("Balanced pair, grant and gap counts", dict(structural()))
    replay()
    live_test()
