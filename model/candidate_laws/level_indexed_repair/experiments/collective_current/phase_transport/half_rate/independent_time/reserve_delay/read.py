"""What the first three payers can establish from their registered responses."""

from collections import Counter, defaultdict, deque
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DOORS = run_path(str(HERE.parent / "doors.py"))
LAB = DOORS["M"]["LAB"]
A, D, C, Q, U = 1937, 2032, 2039, 1993, 2034
CUT = 24
EXTENDED = 40
DIGEST = '351ffd146288f93ca0395b0859ed37d57943eb6d182b0fe222d0ae560c6fd8a4'


def records(raw, mount, flip, resident, turn, *, paired=False):
    chart, at = LAB["layout"](int(mount.split("/")[0]), flip)
    if paired:
        priority = tuple(at[u] for u in (A, C, Q))
        chart = chart.copy()
        chart[at[D]] = chart[at[D]][0], priority[::-1] if flip else priority
    data = raw[f"{mount}/{flip}/{resident}/{turn}"]
    books = {int(u): bytes.fromhex(w) for u, w in data.items()}
    names = {at[u]: u for u in at if at[u] in books}
    assert set(names) == set(books) and len(books) == 166
    if mount.startswith("202"):
        assert [at[u] for u in (A, D, C, Q, U)] == [65173, 65178, 65183, 65163, 65180]
    panel = set(DOORS["LOW"])
    for _ in range(2):
        panel.update({names[v] for u in panel for v in chart[at[u]][0] if v in names})
    assert len(panel) == 41

    sent, heard, payers, groups = {}, {}, {}, {}
    for u in sorted(panel):
        count = Counter()
        i = 0
        for inc, g in groupby(books[at[u]], lambda x: x % 8 >= 3):
            ops = list(g)
            i += inc
            slots = [x % 8 - 3 * inc for x in ops]
            assert len(set(slots)) == len(ops) and set(slots) <= {0, 1, 2}
            peers = [chart[at[u]][int(inc)][s] for s in slots]
            assert min(peers) >= 0
            others = tuple(names.get(v, -1 - v) for v in peers)
            if inc:
                payers[u, i] = others
            elif i:
                short = int(u == D and i == 1 and not resident)
                assert len(ops) == len(payers[u, i]) - short
            groups[u, i, inc] = others
            for x, v in zip(ops, others, strict=True):
                count[x % 8] += 1
                if v not in panel:
                    continue
                if inc:
                    heard[v, u, count[x % 8]] = i, x // 8
                else:
                    sent[u, v, count[x % 8]] = i, x // 8
        assert i >= EXTENDED and (u, EXTENDED, False) in groups
    assert sent.keys() == heard.keys()
    edges = {}
    for k, (i, mark) in sent.items():
        j, value = heard[k]
        assert value == mark
        if max(i, j) <= EXTENDED:
            edges[k] = (i, j)
    return books[at[D]], groups, edges, {k: tuple(sorted(g)) for k, g in payers.items()}


def date(run, u, i):
    return (1, run, u, i)


def reading(run, row, edge, mode):
    (u, v, _), (i, j) = edge
    kind = () if mode == "link" else row[3][v, j]
    if mode in ("every", "receiver") or (mode == "first" and (u, v) == (A, D)):
        kind += (i == 1,)
    if mode == "receiver":
        kind += (j == 1,)
    return {date(run, v, j): 1, date(run, u, i): -1, (0, u, v, kind): -1}


def basis(rows, runs, mode, cut, initial, *, paired=False):
    pivots = {}
    for run in runs:
        row = rows[run]
        for edge in sorted(row[2].items(), key=lambda item: max(item[1])):
            (u, v, _), (i, j) = edge
            if (not i and not initial) or max(i, j) > cut:
                continue
            if v == D and j == 1 and run[0] == 0:
                if not paired or (run[1] == 0 and u == A):
                    continue
            residual = DOORS["reduce"](reading(run, row, edge, mode), pivots)
            if residual:
                pivots[max(residual)] = residual
    return pivots


def span(run, u, i=1):
    return Counter({date(run, u, i + 1): 1, date(run, u, i): -1})


def forced(diff, pivots):
    return not DOORS["reduce"]({q: v for q, v in diff.items() if v}, pivots)


def tests(row, run, mode, pivots):
    """A one means the predicted equality follows, in payer order A, C, Q."""
    result = {}
    for edge in row[2].items():
        (u, v, _), (i, j) = edge
        if v != D or j != 1:
            continue
        assert i == (1 + run[1] if u == A else 2)
        diff = Counter(reading(run, row, edge, mode))
        if u == A and not run[1]:
            diff.subtract(span(run, U))
        result[u] = forced(diff, pivots)
    return "".join(str(int(result[x])) for x in (A, C, Q))


def fixed_length(row, run):
    # Exhibit a positive assignment on every retained contact. Delay the
    # original payment from A into empty D by two passage lengths.
    adj = defaultdict(list)
    for (u, v, _), (i, j) in row[2].items():
        held = run == (0, 0) and (u, v, j) == (A, D, 1)
        cost = 192 if held else 64
        adj[u, i].append(((v, j), cost))
        adj[v, j].append(((u, i), -cost))
    for u, i in row[3]:
        if i <= EXTENDED:
            adj[u, i - 1].append(((u, i), 32))
    times = Counter()
    todo = deque(adj)
    while todo:
        x = todo.popleft()
        for y, cost in adj[x]:
            if times[y] < times[x] + cost:
                times[y] = times[x] + cost
                assert times[y] <= 192 * (2 * len(adj))
                todo.append(y)
    assert times[U, 2] - times[U, 1] == 128
    return times


def compare_priorities(rows, flipped, mount):
    """Check all paired runs, including the failed ordered prediction."""
    small = mount == "5/0"
    for run, row in rows.items():
        resident, turn = run
        _, groups, edges, sets = row
        _, alt, other_edges, other_sets = flipped[run]
        assert edges == other_edges and sets == other_sets
        assert groups.keys() == alt.keys()
        for key, group in groups.items():
            reverse = group[::-1] if key[2] else group
            if run == (0, 0) and key == (D, 1, True):
                reverse = (A, Q, C)
            assert alt[key] == reverse
        first = (C, Q, A) if small else (C, A, Q)
        if not turn:
            first = (A,) if resident else (A, C, Q)
        assert groups[D, 1, True] == first
        assert groups[D, 1, False] == (A, C, Q)[:len(first) - (1 - resident)]
        if resident and not turn:
            assert groups[D, 2, True] == (C, Q)
    x, y = (flipped[0, turn][0][:5] for turn in (0, 1))
    assert (x == y) == small
    assert tuple(x) == ((35, 4, 5, 32, 33) if small else (36, 3, 5, 32, 33))
    if not small:
        assert tuple(y) == (3, 36, 5, 32, 33)
    print(mount, "reversed prefix", tuple(x), tuple(y))


def certificate(row, run, terms):
    """Verify a bound using rational combinations of the retained equations."""
    available = {}
    for edge in row[2].items():
        (u, v, _), (i, j) = edge
        if max(i, j) <= CUT:
            assert (u, i, v, j) not in available
            available[u, i, v, j] = reading(run, row, edge, "link")
    residual = Counter(available[A, 1 + run[1], D, 1])
    if not run[1]:
        residual.subtract(span(run, U))
    norm = 0
    for u, i, v, j, a, b in terms:
        assert (v, j) != (D, 1)
        weight = Fraction(a, b)
        norm += abs(weight)
        for key, value in available[u, i, v, j].items():
            residual[key] -= weight * value
    assert not any(residual.values()) and norm <= 56
    return norm


def compare_gaps(run, pivots):
    # Check the first two intervals at A independently of the omitted links.
    for i in (1, 2):
        diff = span(run, A, i)
        for key, value in span(run, U).items():
            diff[key] -= (2 - run[1]) * value
        assert forced(diff, pivots)


def local_unit(row, run, mount, pairs):
    """Two sums with disjoint supports locate the only possible single exception."""
    assert row[2][A, D, 1] == (1, 1) and row[2][A, D, 2] == (2, 2)
    target = Counter(reading(run, row, ((A, D, 1), (1, 1)), "link"))
    target.subtract(span(run, D))
    for initial in (False, True):
        for cut in (13, 14):
            pivots = basis({run: row}, [run], "link", cut, initial)
            assert forced(target, pivots) == (cut == 14)
    used = set()
    edges = {(u, i, v, j) for (u, v, _), (i, j) in row[2].items() if max(i, j) <= CUT}
    for terms, bound in zip(pairs[mount.split("/")[0]], (39, 67), strict=True):
        diff = target.copy()
        norm = 0
        for u, i, v, j, a, b in terms:
            match = u, i, v, j
            assert match in edges and match not in used
            assert (u, v, j) != (A, D, 1)
            if bound == 39:
                assert i and (v, j) != (D, 1)
            used.add(match)
            w = Fraction(a, b)
            norm += abs(w)
            diff[date(run, v, j)] -= w
            diff[date(run, u, i)] += w
            diff[0, u, v, ()] += w
        assert norm == bound and not any(diff.values())


def check(raw, certificates, pairs, mount):
    runs = [(r, t) for r in range(2) for t in range(2)]
    rows, flipped = ({x: records(raw, mount, f, *x) for x in runs} for f in (0, 1))
    compare_priorities(rows, flipped, mount)
    local_unit(rows[0, 0], (0, 0), mount, pairs)
    for flip, panel in enumerate((rows, flipped)):
        slots = tuple(b % 8 - 3 for b in panel[0, 0][0][:3])
        if mount == "5/0":
            assert slots == ((0, 1, 2) if flip else (2, 0, 1))
        else:
            assert slots == (1, 0, 2)
    for run, row in rows.items():
        fixed_length(row, run)
        # A first response and the full D payer set single out precisely the
        # delayed edge. The positive assignment therefore also fits a model
        # with just one extra sender bit and no separate hold.
        for (u, v, _), (i, j) in row[2].items():
            if (u, v) == (A, D) and max(i, j) <= EXTENDED:
                special = i == 1 and row[3][v, j] == tuple(sorted((A, C, Q)))
                assert special == (run == (0, 0) and j == 1)
        if run[0]:
            continue
        turn = run[1]
        links = basis(rows, [run], "link", CUT, True)
        assert tests(row, run, "link", links) == "111"
        compare_gaps(run, links)
        norm = certificate(row, run, certificates[f"{mount}/{turn}"])
        assert norm == (14 if turn else (54 if mount == "5/0" else Fraction(887, 16)))
        later = basis(rows, [run], "link", CUT, False)
        assert tests(row, run, "link", later) == ("111" if turn else "011")
        single = basis(rows, [run], "group", CUT, True)
        assert tests(row, run, "group", single) == ("101" if turn else "000")
        if not turn:
            assert all(len(row[3][D, i]) < 3 for i in range(2, CUT + 1))
        print(mount, "turn", turn, "certificate norm", norm)
    for cut in (CUT, EXTENDED):
        shared = basis(rows, runs, "group", cut, False)
        target = "011" if cut == CUT and mount != "5/0" else "111"
        for run in runs:
            diff = span(run, U)
            diff.subtract(span((0, 0), U))
            assert forced(diff, shared)
            if not run[0]:
                assert tests(rows[run], run, "group", shared) == ("111" if run[1] else target)
                if cut == EXTENDED:
                    compare_gaps(run, shared)
        print(mount, "pooled", cut, "unturned A,C,Q", target, "turned 111")


def matched_rows(raw, mount):
    rows = {}
    chart, at = LAB["layout"](int(mount.split("/")[0]), 0)
    for aimed in (0, 1):
        row, other = (records(raw, mount, f, 0, aimed, paired=True) for f in (0, 1))
        rows[0, aimed] = row
        assert row[2:] == other[2:]
        assert row[1].keys() == other[1].keys()
        for key, group in row[1].items():
            reverse = group[::-1] if key[2] else group
            if not aimed and key == (D, 1, True):
                reverse = (A, Q, C)
            assert other[1][key] == reverse
        assert tuple(row[0][:5]) == (35, 4, 5, 32, 33)
        assert row[1][D, 1, True] == (A, C, Q)
        assert row[1][D, 1, False] == (A, C)
        assert row[1][A, 1, False] == (D, 1576)
        for u in (A, C, Q):
            assert row[2][u, D, 1] == (1 if u == A or aimed else 2, 1)
    first, second = (bytes.fromhex(raw[f"{mount}/0/0/{t}"][str(at[A])]) for t in (0, 1))
    assert first[:4] == second[:4]
    assert [x % 8 >= 3 for x in first[:5]] == [True, True, False, False, True]
    assert second[4] % 8 >= 3
    assert chart[at[A]][0][first[2] % 8] == at[D]
    return rows


def contrast_witness(rows, mount, proofs):
    """Check the two contrasts directly, without using the eliminated system."""
    level = mount.split("/")[0]
    cut = CUT if level == "5" else EXTENDED
    norms = (140, Fraction(1606, 13)) if level == "5" else (Fraction(7543, 94), Fraction(24988, 303))
    matches = {}
    for run, row in rows.items():
        for (u, v, _), (i, j) in row[2].items():
            if not i or max(i, j) > cut:
                continue
            if run == (0, 0) and (u, v, j) == (A, D, 1):
                continue
            matches[run[1], u, i, v, j] = row[3][v, j]
    for gap, expected in enumerate(norms, 1):
        times, lengths = Counter(), Counter()
        norm = 0
        for arm, u, i, v, j, a, b in proofs[f"{level}/{gap}"]:
            payers = matches[arm, u, i, v, j]
            w = Fraction(a, b)
            norm += abs(w)
            times[arm, v, j] += w
            times[arm, u, i] -= w
            lengths[u, v, payers, i == 1] -= w
        assert norm == expected and not any(lengths.values())
        assert times == Counter({
            (0, A, gap + 1): 1, (0, A, gap): -1,
            (1, A, gap + 1): -1, (1, A, gap): 1,
            (0, D, 2): -1, (0, D, 1): 1,
        })


def short_path(rows, mount):
    """Two signed paths to the same X response, with six shared durations."""
    x, p, q = 1576, 1641, 1646
    if mount.startswith("202"):
        at = LAB["layout"](202, False)[1]
        assert [at[u] for u in (x, p, q)] == [65266, 65277, 65278]
    difference = Counter()
    for arm in (0, 1):
        run = (0, arm)
        row = rows[run]
        paths = (
            (A, x, 1, 1, 1), (x, p, 1, 1, 2), (p, q, 1, 2, 2),
            (q, p, 2, 2, 3), (p, x, 2, 3, 3), (A, x, 2, 2 + arm, 3),
        )
        for n, (u, v, k, i, j) in enumerate(paths):
            assert row[2][u, v, k] == (i, j)
            eq = reading(run, row, ((u, v, k), (i, j)), "receiver")
            for key, value in eq.items():
                difference[key] += value * (-1 if arm else 1) * (-1 if n == 5 else 1)
    difference.subtract(span((0, 0), A))
    difference.update(span((0, 1), A))
    difference.update(span((0, 1), A, 2))
    assert not any(difference.values())


def receiver_dates(rows, mount, witness):
    """A positive fit of every interior match, even the omitted one."""
    durations = {}
    for run, row in rows.items():
        dates = witness[f"{mount.split('/')[0]}/{run[1]}"]
        assert len(dates) == 41
        for seq in dates.values():
            assert len(seq) == EXTENDED and all(isinstance(t, int) for t in seq)
            assert all(a < b for a, b in zip(seq, seq[1:]))
        assert dates[str(A)][:3] == ([2, 7, 11] if run[1] else [2, 11, 19])
        assert dates[str(D)][:3] == [6, 12, 16]
        for (u, v, _), (i, j) in row[2].items():
            if not i:
                continue
            kind = (u, v, row[3][v, j], i == 1, j == 1)
            duration = dates[str(v)][j - 1] - dates[str(u)][i - 1]
            assert duration > 0 and durations.setdefault(kind, duration) == duration


def later_gap(rows):
    """No measurement involving the first D response enters either arm."""
    limited = {}
    for run, row in rows.items():
        edges = {k: (i, j) for k, (i, j) in row[2].items()
                 if (k[0], i) != (D, 1) and (k[1], j) != (D, 1)}
        limited[run] = row[:2] + (edges, row[3])
    pivots = basis(limited, limited, "receiver", CUT, False, paired=True)
    for i in (1, 2):
        contrast = span((0, 0), A, i)
        contrast.subtract(span((0, 1), A, i))
        contrast.subtract(span((0, 0), D, 2))
        assert forced(contrast, pivots)


def matched_check(raw, mount, proofs, witness):
    rows = matched_rows(raw, mount)
    short_path(rows, mount)
    receiver_dates(rows, mount, witness)
    later_gap(rows)
    contrast_witness(rows, mount, proofs)
    old, aimed = (0, 0), (0, 1)
    for run, row in rows.items():
        fixed_length(row, run)
    # The second A payment to D in the original arm enters a singleton
    # intake. The first D payment to A in the aimed arm also does so.
    assert rows[old][2][A, D, 2] == (2, 2) and rows[old][3][D, 2] == (A,)
    assert rows[aimed][2][D, A, 1] == (1, 2) and rows[aimed][3][A, 2] == (D,)
    for cut in (CUT, EXTENDED):
        for mode in ("first", "every"):
            pivots = basis(rows, rows, mode, cut, False, paired=True)
            test = ((A, D, 1), (1, 1))
            missed = Counter(reading(old, rows[old], test, mode))
            missed.subtract(span(old, U))
            equal = span(old, U)
            equal.subtract(span(aimed, U))
            assert forced(equal, pivots)
            in_units = mode == "first" and (cut == EXTENDED or mount == "5/0")
            assert forced(missed, pivots) == in_units
            for i in (1, 2):
                for run, factor in ((old, 2), (aimed, 1)):
                    gap = span(run, A, i)
                    for key, value in span(run, U).items():
                        gap[key] -= factor * value
                    assert forced(gap, pivots) == in_units
                contrast = span(old, A, i)
                contrast.subtract(span(aimed, A, i))
                contrast.subtract(span(old, D))
                follows = cut == EXTENDED or mount == "5/0" or mode == "first"
                assert forced(contrast, pivots) == follows
            print(mount, cut, mode, "fixed in U intervals", in_units)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    payload = gzip.decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(payload).hexdigest() == DIGEST
    archive = json.loads(payload)
    proofs = json.loads((HERE / "certificates.json").read_bytes())
    pairs = json.loads(gzip.decompress((HERE / "disjoint.json.gz").read_bytes()))
    assert len(archive) == 24 and len(proofs) == 6
    for place in ("5/0", "202/0", "202/1"):
        check(archive, proofs, pairs, place)
    paired_data = gzip.decompress((HERE / "matched.json.gz").read_bytes())
    assert sha256(paired_data).hexdigest() == "1bdfbce995d04ce2c5b28b1e44a8c30ae6ebdc8c35a52b1c908769d795227334"
    paired_archive = json.loads(paired_data)
    contrasts = json.loads(gzip.decompress((HERE / "contrast.json.gz").read_bytes()))
    witness = json.loads(gzip.decompress((HERE / "receiver.json.gz").read_bytes()))
    assert len(paired_archive) == 12 and len(contrasts) == len(witness) == 4
    for place in ("5/0", "202/0", "202/1"):
        matched_check(paired_archive, place, contrasts, witness)
