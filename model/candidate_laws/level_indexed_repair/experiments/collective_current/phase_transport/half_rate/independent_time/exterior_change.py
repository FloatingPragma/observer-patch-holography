"""Compare the two exterior clocks using their own issued and received payments."""

from collections import Counter
from dataclasses import replace
from functools import cache
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "caught_signal.py"))
P = C["P"]
CLK = P["CLOCK"]
FILE = HERE / "exterior_change.json.gz"
MOUNTS = ((202, False), (202, True), (5, False))
SETTINGS = ("base", "turn", "back", "less")
OFFSET = [
    [65157, 65180, 0],
    [64130, 65157, 0],
    [65157, 65158, 0],
    [65158, 65157, 0],
    [65157, 64130, 0],
    [64130, 64153, 1],
    [64153, 64130, 1],
    [64158, 64153, 1],
    [64155, 64158, 0],
    [64138, 64155, 0],
    [64143, 64138, 0],
    [64136, 64143, 0],
    [65169, 64136, -1],
    [64136, 65169, 0],
    [65169, 65174, 0],
    [65174, 65171, 0],
    [65171, 65180, 0],
]
PERIOD = OFFSET[:5] + [[64130, 65157, 1], [65157, 65180, 1]]
SECOND = [
    [65171, 65180, 0],
    [65174, 65171, 0],
    [65171, 65174, 0],
    [65174, 65169, 1],
    [65169, 65174, 1],
    [65174, 65171, 1],
    [65171, 65180, 1],
]


@cache
def panel(level, priority):
    chart, local = C["panel"](level, priority)
    ref = C["address"](202, False)[1]
    at = C["address"](level, priority)[1]
    names = {j: at[i] for i, j in ref.items()}
    assert tuple(names[u] for u in C["panel"](202, priority)[1]) == local
    roster = set(C["panel"](202, priority)[1])
    for path in [PERIOD, OFFSET, SECOND]:
        roster.update(a for a, b, n in path)
    roster.add(65153)
    return chart, names, sorted(roster)


def blind(bank, w, targets, rev, pay):
    """Advance untreated copies to four local cuts. No address enters the trigger."""
    from copy import deepcopy

    seen = 0
    scans = []
    previous = 0
    while seen < 12:
        assert not bank.settled
        bank.advance(limit=1, reverse=rev)
        word = bank.words(w)
        if len(word) == previous:
            continue
        if int(word[-1]) >= 3 and (not previous or word[previous - 1] < 3):
            seen += 1
            if seen >= 9:
                probe = deepcopy(bank)
                entries = []
                for _ in range(2):
                    a = pay(probe, w)
                    entries.append(None if a is None else list(map(int, a)))
                scans.append(
                    [
                        seen,
                        word.tobytes().hex(),
                        entries,
                        [probe.words(peer).tobytes().hex() for peer in targets],
                    ]
                )
        previous = len(word)
    return scans


HELD = (1, 2, 3, 14, 54)
EDITS = [(v, step) for v in (64786, 65161, 65173) for step in (-1, 1)]


def acquire(offers=False, held=False, *, tester=blind, choices=()):
    run = run_path(str(HERE / "passive_run.py"))
    from continuation import reserve, advance_reserved
    import numpy as np

    out = []
    mounts = MOUNTS[:2] if choices else MOUNTS
    for lev, rev in MOUNTS[:1] if held else mounts:
        base, nodes, units, shifts, _ = run["prepare"](lev, rev)
        for pr in (0,) if held or choices else (0, 1):
            chart, names, roster = panel(lev, pr)
            idx = {w: nodes[names[w]] for w in roster}
            y, g, j, k, t, b = (
                idx[w] for w in (65163, 65252, 65255, 65277, 65153, 65158)
            )

            def books(bank):
                return [bank.words(idx[w]).tobytes().hex() for w in roster]

            for case in HELD if held else (choices or (1, 2, 3)):
                amounts, doors = run["openings"]()[case]
                hot = run["FULL"]["launch"](
                    base,
                    nodes,
                    units,
                    amounts,
                    [(d + h) % 3 for d, h in zip(doors, shifts, strict=True)],
                )
                a = hot.a
                cold = np.minimum(a.stock, 1)
                cold[[y, j, k]] = 0
                assert a.hand[g] == 1 and a.stock[b] == 3
                common = {i: int(q - 1) for i, q in enumerate(a.stock) if q > 1}
                changes = [
                    (t, 0, ("base", "less")),
                    (t, 1, ("turn",)),
                    (t, -1, ("back",)),
                ]
                if choices:
                    changes = [(t, 0, ("base",))]
                if held:
                    changes = [
                        (nodes[names[v]], step, (n,))
                        for n, (v, step) in enumerate(EDITS)
                    ]
                for target, offset, settings in changes:
                    hand = a.hand.copy()
                    hand[target] = (int(hand[target]) + offset) % 3
                    priority = a.priority[:, ::-1].copy() if pr else a.priority.copy()
                    init = type(hot)(
                        replace(
                            a,
                            stock=cold,
                            mask=a.mask * 0,
                            sources=[],
                            priority=priority,
                            hand=hand,
                        )
                    )
                    for occ in (0, 1):
                        prep = {g: 3} if occ else {j: 1, k: 1}
                        bank = reserve(init, prep)
                        advance_reserved(bank, prep, reverse=rev)
                        assert bank.settled and not bank.remaining
                        want = np.minimum(a.stock, 1)
                        want[y] = occ
                        assert np.array_equal(bank.stock, want) and np.array_equal(
                            bank.hand, hand
                        )
                        assert bank.debit.sum() == bank.credit.sum() == 3 * occ
                        before = books(bank)
                        # The same untouched release and a work measurement on a copy.
                        probe = reserve(bank, {y: 2})
                        for price in (1, 2):
                            advance_reserved(probe, {y: 1}, limit=0)
                            while not probe.settled and not probe.debit[y]:
                                probe.advance(limit=1, reverse=rev)
                            if probe.debit[y]:
                                break
                        assert (
                            price == 2 - occ
                            and probe.debit.sum() == bank.debit.sum() + 1
                        )
                        test = books(probe)
                        for setting in settings:
                            grants = common.copy()
                            if setting == "less":
                                grants[b] -= 1
                            trial = reserve(bank, grants)
                            if offers:
                                advance_reserved(trial, grants, limit=0)
                                peers = [nodes[w] for w in chart[names[U]][0]]
                                samples = tester(
                                    trial,
                                    idx[U],
                                    peers,
                                    rev,
                                    run["LAB"]["PAY"],
                                    *([nodes] if choices else []),
                                )
                                if not choices:
                                    out.append(
                                        [lev, rev, pr, case, setting, occ, samples]
                                    )
                                    continue
                            advance_reserved(
                                trial, {} if choices else grants, limit=56, reverse=rev
                            )
                            assert not trial.remaining and not trial.settled
                            out.append(
                                [
                                    lev,
                                    rev,
                                    pr,
                                    case,
                                    setting,
                                    occ,
                                    before,
                                    price,
                                    test,
                                    books(trial),
                                    *([samples] if choices else []),
                                ]
                            )
                print(lev, rev, pr, case, len(out), flush=True)
    return json.dumps(out, separators=(",", ":")).encode()


DIGEST = "99f722114d65998cccd87c6804a65b19abf0091175595b78e9287139830dec75"
PATHS = (PERIOD, OFFSET, SECOND)
U, PAY, S, CMP = 65180, 65157, 65171, 65183


def load(held=False):
    file = HERE / "exterior_held.json.gz" if held else FILE
    raw = decompress(file.read_bytes())
    assert sha256(raw).hexdigest() == (HELD_DIGEST if held else DIGEST)
    if "--repeat" in sys.argv:
        assert acquire(held=held) == raw
    runs = {}
    proofs = {}
    for lev, rev, pr, case, setting, occ, start, price, test, final in json.loads(raw):
        chart, names, roster = panel(lev, pr)
        sites = [names[x] for x in roster]
        g, y = names[65252], names[65163]
        before = C["pages"](sites, start)
        assert before[g] == bytes([1, 2, 0]) * occ
        assert before[y] == bytes([C["arrivals"](chart, g, y)]) * occ
        assert sum(map(len, before.values())) == 6 * occ
        work = C["after"](sites, before, test)
        assert len(work[y]) == C["issues"](work[y]) == 1 and price == 2 - occ
        assert sum(map(len, work.values())) == 2
        key = lev, rev, pr, case
        assert proofs.setdefault(key, work) == work
        q = C["after"](sites, before, final)
        for part in (before, work, q):
            C["check_books"](chart, part)
        assert (*key, setting, occ) not in runs
        runs[*key, setting, occ] = q
    if held:
        assert set(runs) == {
            (202, False, 0, c, i, o)
            for c in HELD
            for i in range(len(EDITS))
            for o in (0, 1)
        }
    else:
        assert set(runs) == {
            (lev, rev, pr, c, d, o)
            for lev, rev in MOUNTS
            for pr in (0, 1)
            for c in (1, 2, 3)
            for d in SETTINGS
            for o in (0, 1)
        }
    return runs


def paths(lev, pr, q):
    chart, names, _ = panel(lev, pr)
    result = []
    events = {}
    for path in PATHS:
        steps = [(names[u], names[v], j) for u, v, j in path]
        for u, v, j in steps:
            if u not in events:
                events[u] = CLK["passages"](u, chart, q[u], 14)
        all_events = {pair: value for t in events.values() for pair, value in t.items()}
        table = {}
        for i in range(2, 13):
            try:
                table[i] = CLK["walk"](all_events, steps, i)
            except KeyError:
                pass
        result.append(table)
    return result


def intakes(lev, pr, q):
    chart, m, _ = panel(lev, pr)
    code = {m[PAY]: "P", m[S]: "S", m[CMP]: "C"}
    return [
        "".join(sorted(code[chart[m[U]][1][z - 3]] for z in group))
        for inc, group in groupby(q[m[U]], lambda a: a >= 3)
        if inc
    ]


def dates(lev, pr, table, stop, shift):
    chart, m, _ = panel(lev, pr)
    fixed = {}
    for i, path in enumerate(PATHS):
        for k in range(5, stop + int(i == 1)):
            # Anchor S from the signed comparison. The two endpoint corrections
            # use registered slot order, with a common extra shift on S to U.
            t = 48 * k + 24 * int(i == 2)
            for j, (a, b, n) in enumerate(path):
                if j:
                    t += 12 * table[i][k][j - 1][0]
                when = t + chart[m[b]][1].index(m[a]) + shift * int((a, b) == (S, U))
                assert fixed.setdefault((m[a], m[b], k + n), when) == when
            assert t == 48 * k + (48, 24, 72)[i]
    return fixed


HELD_DIGEST = "ef01dc254658e483b7401e475960395d1a9ce7fcce27f2690dafb8c075886add"
OFFER_DIGEST = "5c1c88037a0e06772fea37a6f1d23122db2f457d8de49c9402e11cf4aed6193c"


def word(lev, pr, q):
    chart, m, _ = panel(lev, pr)
    ops = q[m[U]]
    readings = []
    intake = None
    for inc, group in groupby(ops, lambda w: w >= 3):
        n = len(list(group))
        if inc:
            intake = n
        elif intake is not None:
            assert intake == n
            readings.append(str(int(n >= 2)))
    return "".join(readings)


def aligned(groups):
    paid = [g.replace("C", "") for g in groups]
    return all(
        [i for i, c in enumerate(paid) if name in c][4:8] == list(range(8 + j, 16, 2))
        for j, name in enumerate("PS")
    )


def agrees(table, ref):
    return all(
        k in table[j] and CLK["key"](table[j][k], 2) == CLK["key"](ref[j][k], 2)
        for j in range(3)
        for k in range(5, 8 + (j == 1))
    )


def graded(occ, seq):
    assert len(seq) >= 16
    initial, reserved = seq[8:12], seq[12:16]
    allowed = {"1010", "0101"}
    if occ:
        allowed.update(("1100", "1001", "0011", "0110"))
    return (
        "outside"
        if initial not in allowed
        else "hit"
        if initial == reserved
        else "miss"
    )


def score(held, ref):
    records = {}
    for key, q in held.items():
        lev, rev, pr, case, setting, occ = key
        seq = word(lev, pr, q)
        score = graded(occ, seq)
        aligned_dates = aligned(intakes(lev, pr, q))
        match = agrees(paths(lev, pr, q), ref)
        records[case, setting, occ] = (score, aligned_dates, match, seq[8:16])
    return records


def lifts(lev, pr, table, q, stop):
    """Check consistency of four relative dates. This supplies no measured rate."""
    chart, m, _ = panel(lev, pr)
    priority = chart[m[U]][1]
    adjust = priority.index(m[PAY]) - priority.index(m[S])
    schedules = [
        dates(lev, pr, table, stop, adjust + t) for t in (-8, Fraction(-24, 5), 0, 8)
    ]
    for ix, d in enumerate(schedules):
        for k in range(5, stop + 1):
            assert (
                d[m[S], m[U], k] - d[m[PAY], m[U], k]
                == (16, Fraction(96, 5), 24, 32)[ix]
            )
    C["OUTER"]["check_dates"](chart, q, schedules)


def verify_path(lev, pr, table, ref, q, stop):
    """Use T and S−P from exterior responses only, then cross-check the S return."""
    chart, m, _ = panel(lev, pr)
    for i, route in enumerate(PATHS):
        for k in range(5, stop + int(i == 1)):
            row = table[i][k]
            assert row == ref[i][k]
            assert CLK["key"](row, 2) == CLK["key"](ref[i][5], 2)
            assert [a[0] for a in row] == (
                [-1] + [1] * 5 if i != 1 else [-1] + [1] * 5 + [-1] * 6 + [1] * 4
            )
            for (a, b, n), (e, f, shift), (sign, info, history) in zip(
                route[:-1], route[1:], row, strict=True
            ):
                # A passage joins two receipts through one responder. No
                # circuit station supplies a transit time, even at the ends.
                w = b if sign == 1 else f
                assert info[0] == m[w] and w not in C["panel"](202, 0)[1][:7]
                assert len(history) >= 2
        if i == 1:
            assert table[i][5][:4] == table[0][5][:4]
    lifts(lev, pr, table, q, stop)


def trials(runs):
    """All previously archived occupied starts. Check actual follow-ups too."""
    raw = P["load"]()
    for lev, rev in MOUNTS:
        for pr in (0, 1):
            chart, m, roster = panel(lev, pr)
            ref = paths(lev, pr, runs[lev, rev, pr, 1, "base", 1])
            n = 11 if lev == 202 else 7
            for ix, named in enumerate(P["trials"](raw[f"{lev}/{int(rev)}/{pr}"])):
                q = {m[w]: named[m[w]].translate(P["STRIP"]) for w in roster}
                if ix in (1, 2, 3):
                    old = runs[lev, rev, pr, ix, "base", 1]
                    assert all(q[w].startswith(old[w]) for w in q)
                table = paths(lev, pr, q)
                verify_path(lev, pr, table, ref, q, n)
                if lev == 5 and ix == 1:
                    assert 8 not in table[1] or CLK["key"](table[1][8], 2) != CLK[
                        "key"
                    ](ref[1][5], 2)
            print("Occupied exterior comparison", lev, rev, pr, ix + 1, n, flush=True)


def offers(runs):
    raw = decompress((HERE / "blind_jobs.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == OFFER_DIGEST
    if "--repeat" in sys.argv:
        assert acquire(offers=True) == raw
    answers = {}
    for lev, rev, pr, case, setting, occ, samples in json.loads(raw):
        key = lev, rev, pr, case, setting, occ
        assert key not in answers
        q = runs[key]
        chart, m, _ = panel(lev, pr)
        u = m[U]
        slots = chart[u][0]
        assert [x[0] for x in samples] == [9, 10, 11, 12]
        result = ""
        for cut, pre, tickets, ends in samples:
            word0 = bytes.fromhex(pre)
            assert q[u].startswith(word0) and word0[-1] >= 3 and q[u][len(word0)] < 3
            assert sum(a for a, _ in groupby(word0, lambda op: op >= 3)) == cut
            assert len(tickets) == 2 and tickets[0]
            pages = dict(zip(slots, map(bytes.fromhex, ends), strict=True))
            for j, ticket in enumerate(tickets):
                if ticket is None:
                    assert q[u][len(word0) + j] >= 3
                    continue
                a, b, d, rc, n, r = ticket
                assert a == u and b == slots[d] and rc == C["arrivals"](chart, a, b)
                assert n == C["issues"](word0) + j + 1 and d == q[u][len(word0) + j]
                assert pages[b][-1] == rc and sum(w >= 3 for w in pages[b]) == r
                assert pages[b].count(rc) == word0.count(d) + 1
            result += str(int(tickets[1] is not None))
        assert word(lev, pr, q)[8:12] == result
        answers[key] = result
    assert answers.keys() == runs.keys()
    return answers


def test(runs, answers):
    for lev, rev in MOUNTS:
        for pr in (0, 1):
            chart, m, _ = panel(lev, pr)
            ref = paths(lev, pr, runs[lev, rev, pr, 1, "base", 1])
            clock = C["clock"](
                chart, C["panel"](lev, pr)[1], runs[lev, rev, pr, 1, "base", 1], 7
            )
            for c in (1, 2, 3):
                for occ in (0, 1):
                    for d in SETTINGS:
                        key = lev, rev, pr, c, d, occ
                        q = runs[key]
                        table = paths(lev, pr, q)
                        if d == "base":
                            stop = 10 if lev == 202 else 7
                            verify_path(lev, pr, table, ref, q, stop)
                        if d in ("base", "turn"):
                            assert (
                                C["clock"](chart, C["panel"](lev, pr)[1], q, 7) == clock
                            )
                            assert all(table[2][k] == ref[2][k] for k in (5, 6))
                        groups = intakes(lev, pr, q)
                        local = answers[key]
                        signature = "".join(str(int("C" in t)) for t in groups[8:12])
                        if d == "less":
                            assert not aligned(groups)
                            continue
                        assert [t.replace("C", "") for t in groups[8:12]] == list(
                            "PSPS"
                        )
                        assert local == signature
                        target = (
                            ("1100", "0101", "1010")
                            if d != "turn"
                            else ("0101", "0101", "1101")
                        )
                        assert local == (target[c - 1] if occ else "1010")
                        if lev == 202 and not pr:
                            # C has priority. The answer is already available
                            # at the exact payer receipt, before any assay.
                            book = q[m[U]]
                            slots = [C["arrivals"](chart, m[w], m[U]) for w in (PAY, S)]
                            cuts = [j for j, z in enumerate(book) if z in slots][8:12]
                            assert (
                                "".join(str(int(book[j - 1] >= 3)) for j in cuts)
                                == local
                            )


def forecasts(held, ref):
    records = score(held, ref)
    counts = Counter()
    for key, q in held.items():
        lev, rev, pr, case, setting, occ = key
        result, grid, timing, seq = records[case, setting, occ]
        counts[occ, result, grid, timing] += 1
        if timing and grid:
            t = paths(lev, pr, q)
            lifts(lev, pr, t, q, 8)
            groups = intakes(lev, pr, q)
            assert seq == "".join(str(int("C" in w)) for w in groups[8:16])
            assert all(
                group.count("P") + group.count("S") == 1 for group in groups[8:16]
            )
        if result != "hit":
            print("Exception", case, EDITS[setting], occ, seq)
    assert counts == {
        (0, "hit", True, True): 20,
        (1, "hit", True, True): 15,
        (1, "hit", True, False): 9,
        (0, "hit", False, False): 5,
        (0, "hit", True, False): 5,
        (1, "hit", False, False): 4,
        (1, "outside", False, False): 1,
        (1, "miss", False, False): 1,
    }
    assert records[2, 5, 1] == ("outside", False, False, "11010101")
    assert records[3, 4, 1] == ("miss", False, False, "01010001")
    for i, sig in [(2, "0101"), (3, "0011")]:
        assert records[3, i, 1] == ("hit", True, True, sig * 2)
        assert records[3, i, 0] == ("hit", True, True, "1010" * 2)
    return records


def compare(runs):
    pilot = offers(runs)
    test(runs, pilot)
    for key, q in runs.items():
        lev, rev, pr, case, setting, occ = key
        if setting == "base":
            first = pilot[key]
            groups = intakes(lev, pr, q)[8:14]
            assert [x.replace("C", "") for x in groups] == list("PSPSPS")
            follow = word(lev, pr, q)[12:14]
            assert follow == (
                first[:2] if lev == 202 or not occ else ("10", "00", "10")[case - 1]
            )
        elif setting == "less" and case == 1 and occ:
            groups = intakes(lev, pr, q)
            assert groups[8:12] == ["C", "PS", "C", "P"]
            assert pilot[key] == "0100"
            assert [i + 1 for i, x in enumerate(groups) if "P" in x][4:6] == [10, 12]
            assert [i + 1 for i, x in enumerate(groups) if "S" in x][4:6] == [10, 13]
    print(len(pilot) * 4, "blind work probes matched")
    return pilot


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--repeat"]):
        raise SystemExit("Run with assertions. Use --repeat for native acquisition.")
    sample = load()
    compare(sample)
    result = forecasts(load(True), paths(202, 0, sample[202, False, 0, 1, "base", 1]))
    print("Held outcomes", Counter(r[0] for r in result.values()))
    trials(sample)
