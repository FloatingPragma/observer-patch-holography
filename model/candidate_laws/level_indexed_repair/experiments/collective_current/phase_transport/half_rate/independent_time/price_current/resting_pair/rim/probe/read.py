"""Score stopped detectors against later receipts on the untouched copy."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import groupby
from json import loads
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
F = A["Q"]
J = run_path(str(HERE.parents[2] / "relative/check.py"))
R = J["R"]
U, C, X, H, V, Y, D = J["RING"]
P, S = F["P"], F["S"]
TESTS = {
    3: (
        "requests.json.gz",
        "e98f1a04407d8569699def8deff52628c06d4da0db803bd6dc4f1ebfaee64059",
    ),
    6: (
        "six_tests.json.gz",
        "72f96f05b4526c47db32b63e74c8b499f7dd6ac6b14ce4134521908a4c9a2e52",
    ),
    9: (
        "nine_tests.json.gz",
        "3261837cdc55bed04ab754d5b73dd76c8cf8418c8497c8c2c7658e0f9699e321",
    ),
}
FREE = {
    6: (
        HERE.parent / "relay/six.json.gz",
        "b643319776fe002030fa2cc877009918d967196c13375a0010fc7249a22515c6",
    ),
    9: (
        HERE / "nine.json.gz",
        "c9f648fea8e8c46733a13154f29194ef32a4cf5fff9bfd63e8f666fec5f2c82f",
    ),
}


def histories(extra):
    if extra == 3:
        for arm, books in enumerate(F["controls"]()):
            yield None, arm, books
        yield from F["trials"]()
    else:
        path, digest = FREE[extra]
        assert sha256(decompress(path.read_bytes())).hexdigest() == digest
        yield from A["other_histories"](path)


def intakes(chart, page):
    for income, words in groupby(page, lambda t: t >= 3):
        if income:
            yield tuple(chart[U][1][op - 3] for op in words)


def recover(chart, keys, start, site, extra, arm, books, lengths):
    pre = {w: books[w][:j] for w, j in zip(keys, lengths, strict=True)}
    assert list(map(len, pre.values())) == lengths
    F["PARENT"]["tickets"](chart, pre)
    status = {}
    for w, (n, d) in zip(keys, start, strict=True):
        n += (
            (w == site) * extra
            - (w == A["A"] and arm in (0, 2))
            + (w == A["B"] and arm in (2, 3))
        )
        issued = pre[w].translate(None, b"\x03\x04\x05")
        assert not issued or issued[0] == d
        spare = n - 1 + len(pre[w]) - 2 * len(issued)
        assert spare >= 0
        status[w] = (spare, (d + len(issued)) % 3)
    return pre, status


def request(chart, pre, amounts, samples):
    members = sorted(
        set(R["WHO"].values()) | {v for w in R["WHO"].values() for v in chart[w][0]}
    )
    routes = []
    for plan, (jobs, edits) in zip(R["PLANS"], samples, strict=True):
        assert set(edits) <= set(map(str, members))
        routes.append(
            J["check_probe"](
                chart,
                members,
                pre,
                amounts,
                plan,
                (jobs, [edits.get(str(w), "") for w in members]),
            )
        )
    return tuple(routes)


def predict(chart, state):
    """The three return thresholds at the current local cuts."""

    def need(w, v):
        return 1 + (chart[w][0].index(v) - state[w][1]) % 3

    results = []
    for v in chart[U][1]:
        gap = need(v, U) - state[v][0]
        for w in chart[v][1]:
            if (w, v) != (D, C):
                gap -= int(need(w, v) <= state[w][0])
        if v == C:
            shortfall = gap
            direct = need(D, C) <= state[D][0]
            gap -= int(direct)
        if gap <= 0:
            results.append(v)
    return tuple(results), shortfall, direct


def after_missed_mark(chart, pre, status):
    """Allow two return opportunities. Derive the inputs solely from local pages."""
    fronts = [{U}]
    for _ in range(4):
        fronts.append({w for v in fronts[-1] for w in chart[v][1]})
    state = {}
    for w in fronts[4] | fronts[3]:
        page = pre[w]
        end = page.rstrip(bytes((3, 4, 5)))
        assert end
        state[w] = (len(page) - len(end), (end[-1] + 1) % 3)
        assert state[w] == status[w]

    def offer(w, v):
        spare, door = state[w]
        return (chart[w][0].index(v) - door) % 3 < spare

    def incoming(v):
        return tuple(w for w in chart[v][1] if offer(w, v))

    # Work in payment order, with no duration assigned to an opportunity.
    assert len(fronts[4] | fronts[3]) > 0
    returns = []
    for depth in (3, 2, 1, 0):
        for v in fronts[depth]:
            credits = incoming(v)
            if v == U:
                returns.append(credits)
            n, d = state[v]
            state[v] = (n + len(credits), d)
        for w in fronts[depth + 1]:
            n, d = state[w]
            m = min(n, 3)
            state[w] = (n - m, (d + m) % 3)
    return returns


def compare(extra):
    chart, rim, _ = F["layout"]()
    book = J["B"]
    amounts = book["load"](R["LAB"] / "aliases.json.gz", book["OPENINGS"])[54][0]
    name, digest = TESTS[extra]
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    keys, start, rows = loads(raw)
    assert keys == sorted(chart) and len(keys) == 166
    assert len(rows) == 4 * (len(rim) + (extra == 3))
    assert [start[keys.index(w)][0] - 1 for w in (U, X, V, D)] == amounts
    counts = Counter()
    equiv = defaultdict(Counter)
    gaps = Counter()
    cuts = {}
    wrong = Counter()
    missed_s = []
    for (site, i, stops), (owner, arm, books) in zip(
        rows, histories(extra), strict=True
    ):
        assert (site, i) == (owner, arm)
        last = [0] * len(keys)
        for k, (lengths, samples) in zip(range(5, 11), stops, strict=True):
            assert all(a <= b for a, b in zip(last, lengths, strict=True))
            last = lengths
            pre, status = recover(chart, keys, start, site, extra, i, books, lengths)
            past = list(intakes(chart, pre[U]))
            assert P in past[-1] and sum(P in group for group in past) == k
            assert pre[U][-1] >= 3
            _, dd, joint, swap = tests = request(chart, pre, amounts, samples)
            assert J["release"]((X, C, D), amounts, pre) == tuple(
                status[w] for w in (X, C, D)
            )
            if extra == 3 and (site, i) == (63134, 1) and k >= 9:
                cuts[k] = (status, tests)
            payers, gap, direct = predict(chart, status)
            returns = after_missed_mark(chart, pre, status)
            assert returns[0] == payers
            signal = C in dd
            clock = S not in past[-1]
            expected = (C if k % 2 else Y) if i in (1, 2) else None
            bill = i == 3 or (i in (1, 2) and k % 2 == 0)
            repeat = C if i in (1, 2) else None

            # Only now reveal later intakes from the unstopped copy.
            later = books[U][len(pre[U]) :]
            assert later[0] < 3
            stream = list(intakes(chart, later))
            actual = stream[0]
            p = next((g for g in stream if P in g), None)
            s = next((g for g in stream if S in g), None)
            assert p and s and actual
            assert len(set(actual)) == len(actual)
            target = C in s
            if not payers or S not in payers:
                missed_s.append((site, i, k, returns))
            assert tuple(q for q in returns if q) == tuple(
                stream[: sum(bool(q) for q in returns)]
            )
            assert next((q for q in returns if S in q), None) == s
            equiv[i, k, pre[U]][target, signal] += 1
            before = C in past[-1]
            transition = None if before == (C in p) else Y if before else C
            answers = dict(
                rigid=joint[-1] == expected,
                repeat=joint[-1] == repeat,
                swap=swap[-1] is None,
                first=(dd[0] == C) == target,
                second=(dd[1] == C) == target,
                bill=bill == target,
                follow=joint[-1] == transition,
                companion=signal == target,
                intake=signal == (C in actual),
                clock=clock == (S in actual),
                together=(signal, clock) == (C in actual, S in actual),
                full=bool(payers) and payers == actual,
                yes=target,
            )
            counts.update(answers)
            counts["n"] += 1
            gaps[gap, signal, direct] += 1
            for label in ("companion", "intake", "clock", "full", "rigid"):
                if not answers[label]:
                    wrong[label, site, i] += 1
            if extra == 3:
                assert joint[-1] is None or joint[-1] == expected
                assert swap[-1] is None
                if not site:
                    assert answers["rigid"]
            if extra == 6 and not answers["companion"]:
                assert (
                    (site, i, k) == (65244, 3, 10)
                    and set(past[-1]) == {S, P}
                    and actual == (C,)
                    and set(s) == {P, S}
                )

    if extra == 3:
        a, x = cuts[9]
        b, y = cuts[10]
        assert x == y and [route[-1] for route in x] == [None, C, None, None]
        assert {w for w in keys if a[w] != b[w]} == {
            62083,
            62104,
            63108,
            65227,
            65230,
            65242,
        }
        assert all(a[w] == b[w] for w in J["RING"])
    pairs = sum((v[0, 0] + v[0, 1]) * (v[1, 0] + v[1, 1]) for v in equiv.values())
    detected = sum(v[0, 0] * v[1, 1] + v[0, 1] * v[1, 0] for v in equiv.values())
    print(extra, counts, "unequal pairs", pairs, "separated", detected, flush=True)
    print("shortfalls", gaps, "misses", wrong, flush=True)
    expected = {
        3: (
            744,
            722,
            548,
            744,
            388,
            718,
            734,
            740,
            744,
            744,
            744,
            744,
            744,
            382,
            222,
            222,
            0,
        ),
        6: (
            720,
            679,
            523,
            720,
            402,
            663,
            700,
            708,
            719,
            720,
            720,
            720,
            720,
            374,
            361,
            361,
            1,
        ),
        9: (
            720,
            664,
            516,
            720,
            400,
            656,
            686,
            702,
            714,
            719,
            719,
            719,
            719,
            378,
            490,
            487,
            7,
        ),
    }
    names = "n rigid repeat swap first second bill follow companion intake clock together full yes".split()
    assert (
        tuple(counts[t] for t in names) + (pairs, detected, len(missed_s))
        == expected[extra]
    )
    assert all(
        g in (1, 3) and signal == paid and (g == 1 or not paid)
        for g, signal, paid in gaps
    )
    if extra == 9:
        assert missed_s[0] == (64164, 0, 10, [(), (C, S, P)])
        assert wrong["full", 64164, 0] == 1
    print("Delayed S", missed_s)
    return counts, pairs, detected


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for extra in TESTS:
        compare(extra)
