"""Verify predictions from prefixes only, then compare the actual numbered payments."""

from bisect import bisect_left
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "chart.py"))
REPLAY = C["parent"]
ROWS = [REPLAY["setup"](pr) for pr in (0, 1)]
SHA = "a6c53289d482d2a3baa26e31c3218bbd8ec22fd68e8e33b65aed89d4916f223e"


def load():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    return json.loads(raw)


def marks(book, row):
    """Pair each of 8's intakes with its subsequent issues."""
    groups = iter(groupby(bytes.fromhex(book), lambda b: b >= 3))
    channels = []
    paid = []
    for t, (inc, items) in enumerate(groups):
        sources = [row["incoming"][1][x - 3] for x in items]
        assert inc and sources.count(19) == 1 and len(set(sources)) == len(sources)
        channels.append((int(21 in sources), int(3 in sources)))
        outgoing, items = next(groups)
        jobs = [row["doors"][1][x] for x in items]
        assert not outgoing and len(jobs) == len(sources)
        paid.extend([t] * jobs.count(21))
    return tuple(channels), paid


def scans(code):
    """On the original books, forecast each first scan from the preceding intakes."""
    path = HERE.parent / "scan"
    raw = decompress((path / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == run_path(str(path / "check.py"))["SHA"]
    matches = Counter()
    for _, pr, warm, words in json.loads(raw):
        channels, _ = marks(words[1], ROWS[pr])
        group, d = code[channels[warm - 40 : warm]]
        bits = C["check"]["clicks"](words[1], ROWS[pr], len(channels))
        hits = bits[warm + 1 : warm + 80 : 2]
        assert group == 0 and sum(hits) == 1 and d == (-19 * hits.index(1)) % 40
        matches[d] += 1
    assert len(matches) == 40 and sum(matches.values()) == 162
    return matches


def local(row, words, reports):
    seq = {}
    for v, report in zip((5, 2), reports, strict=True):
        senders = (
            row["sites"].index(row["incoming"][v][x - 3])
            for x in bytes.fromhex(words[v])
            if x >= 3
        )
        seq[v] = list(zip(senders, report, strict=True))
        assert sorted(report) == report
    return seq


def measured(paid, seq):
    """Associate events by directed payment ordinal and latest delivered reports."""
    out = iter(paid)
    stamps = [k for _, k in seq[5]]
    events = []
    for ell, (u, k) in enumerate(seq[2], 1):
        if u != 1:
            continue
        t = next(out)
        if not k or (ell > 1 and k == seq[2][ell - 2][1]):
            continue
        i = stamps[k - 1]
        r = 1 + bisect_left(stamps, ell)
        assert i < ell and k < r
        events.append((t, i, ell, k, r))
    assert next(out, None) is None
    return events


def pool(code, tables):
    """Follow-up. Pool both layouts. Use physical slot numbers at all three stations."""
    at8 = {}
    near = {2: {}, 5: {}}
    for pr, row in enumerate(ROWS):
        assert row["incoming"][1] == ([21, 19, 3] if pr else [3, 19, 21])
        for history, coordinate in code.items():
            raw = history if pr else tuple((b, a) for a, b in history)
            assert raw not in at8
            at8[raw] = (pr, coordinate)
        for v in near:
            for window, answer in tables[pr][1][v].items():
                raw = tuple(
                    (row["incoming"][v].index(row["sites"][u]), d) for u, d in window
                )
                assert raw not in near[v]
                near[v][raw] = (pr, answer)
    for v, n in [(2, 3), (5, 1)]:
        a, b = [x[1][v] for x in tables]
        assert sum(a[k] != b[k] for k in a.keys() & b.keys()) == n
    return at8, near


def blind(words, reports, pooled, tables):
    """No layout input, addresses, opening, current receipt, or access to a peer's book."""
    at8, near = pooled
    channels = []
    for inc, items in groupby(bytes.fromhex(words[1]), lambda b: b >= 3):
        if inc:
            slots = tuple(items)
            assert slots.count(4) == 1
            channels.append((int(3 in slots), int(5 in slots)))
    channels = tuple(channels)
    forecast = {1: {}}
    for t in range(190, 350):
        layout, coordinate = at8[channels[t - 40 : t]]
        forecast[1][t] = (layout, tables[layout][0].get(coordinate))
    for v, index, w in ((2, 1, 15), (5, 0, 9)):
        seq = list(
            zip(
                (x - 3 for x in bytes.fromhex(words[v]) if x >= 3),
                reports[index],
                strict=True,
            )
        )
        forecast[v] = {
            j: near[v].get(C["key"](seq[j - w : j])) for j in range(w, len(seq))
        }
    return forecast


def test(trial, code, tables, pooled):
    pr, hand, extra, words, reports = trial
    blind_predictions = blind(words, reports, pooled, tables)
    central, near = tables[pr]
    row = ROWS[pr]
    channels, paid = marks(words[1], row)
    assert len(channels) == 360
    seq = local(row, words, reports)
    # Read the tables before consulting the event matcher.
    dial = {t: code[channels[t - 40 : t]] for t in range(190, 350)}
    predict = {1: {t: central.get(x) for t, x in dial.items()}}
    for v, peer, w in C["listeners"]:
        predict[v] = {
            j: near[v].get(C["key"](seq[v][j - w : j]), "outside")
            for j in range(w, len(seq[v]))
        }
    for v in predict:
        for j, answer in predict[v].items():
            if v == 1 or j >= len(seq[v]) - 4 * C["periods"][v]:
                assert blind_predictions[v][j] == (pr, answer) and answer != "outside"
    # External audit only. Check every inferred phase against the initial
    # doors and known drive. Neither is used by a forecast.
    start = (
        tuple((x - y) % 3 for x, y in zip(hand[1:], C["offsets"][1:], strict=True))
        + (0,) * 3
    )
    origin = C["phase"](start)
    assert all(
        value == (C["cls"](start), (origin + 29 * t + int(0 < extra < t)) % 40)
        for t, value in dial.items()
    )
    assert seq[2][-1][1] > len(seq[5]) - 9
    # Compare by local numbers, never by a common elapsed time.
    actual = {1: {}, 2: {}, 5: {}}
    observations = []
    direct = list(
        zip(paid, [j + 1 for j, x in enumerate(seq[2]) if x[0] == 1], strict=True)
    )
    for t, i, ell, k, r in measured(paid, seq):
        if t not in dial:
            for v, j in [(2, ell - 1), (5, k - 1)]:
                n = C["periods"][v]
                assert not len(seq[v]) - 3 * n <= j < len(seq[v]) - n
            continue
        assert r <= len(seq[5])
        pulse = (dial[t][1], ell - i, r - k)
        for v, j in [(1, t), (2, ell - 1), (5, k - 1)]:
            assert j not in actual[v]
            actual[v][j] = pulse
        if 200 <= t < 320:
            assert r <= len(seq[5])
            assert predict[1][t] == predict[2][ell - 1] == predict[5][k - 1] == pulse, (
                hand,
                pr,
                extra,
                t,
                pulse,
                predict[1][t],
                predict[2][ell - 1],
                predict[5][k - 1],
            )
            if t >= 240:
                # Stronger follow-up. Apply the pooled forecasts one local cycle
                # earlier. Each prefix is a strict causal predecessor of k.
                assert ell - 1 - 21 < i and any(
                    t - 40 <= m and j <= i for m, j in direct
                )
                for v, j in [(1, t - 40), (2, ell - 1 - 21), (5, k - 1 - 9)]:
                    assert blind_predictions[v][j] == (pr, pulse)
            observations.append((t + 1, i, ell, k, r, pulse))
    # Score all local contacts in complete cycles, including negative answers.
    for v in (2, 5):
        n = C["periods"][v]
        for j in range(len(seq[v]) - 3 * n, len(seq[v]) - n):
            assert blind_predictions[v][j - n] == (pr, actual[v].get(j))
            assert predict[v][j] == actual[v].get(j), (
                v,
                j,
                pr,
                extra,
                hand,
                predict[v][j],
                actual[v].get(j),
            )
    for t in range(200, 320):
        assert predict[1][t] == actual[1].get(t)
        if t >= 240:
            assert blind_predictions[1][t - 40] == (pr, actual[1].get(t))
    group = dial[200][0]
    n = 2 if group in (0, 7) else 3
    assert len(observations) == 3 * n
    assert sum(x[0] > 240 for x in observations) == 2 * n
    assert all(
        sum(1 + sum(x) for x in channels[t : t + 40]) == 54 for t in (200, 240, 280)
    )
    assert all(
        sum(x is not None for x in list(predict[v].values())[-3 * b : -b]) == 2 * n
        for v, b in [(2, 21), (5, 9)]
    )
    return group, observations


def surplus(trial, events, code, extended):
    """Follow-up. Predict by how much the first report overshoots the target."""
    pr, hand, extra, words, reports = trial
    row = ROWS[pr]
    channels, _ = marks(words[1], row)
    seq = local(row, words, reports)
    central, near = extended[pr]
    for mark, _, ell, k, r, pulse in events:
        t = mark - 1
        advance = reports[0][r - 1] - ell
        answer = (*pulse, advance)
        assert central[code[channels[t - 40 : t]]] == answer
        for v, j, w in ((2, ell - 1, 15), (5, k - 1, 9)):
            assert near[v][C["key"](seq[v][j - w : j])] == answer
        yield advance


def main():
    code = C["decoder"]()
    tables = [C["tables"](p) for p in (0, 1)]
    pooled = pool(code, tables)
    extended = [C["tables"](p, True) for p in (0, 1)]
    excess = Counter()
    changed = {
        k: (v, tables[1][0][k]) for k, v in tables[0][0].items() if tables[1][0][k] != v
    }
    assert set(changed) == {(1, 14), (6, 13)}
    print(
        "First scans predicted",
        sum(scans(code).values()),
        "priority effects",
        changed,
        flush=True,
    )
    seen = set()
    originals = {}
    pulses = Counter()
    for trial in load():
        pr, hand, extra, words, reports = trial
        case = (pr, tuple(hand), extra)
        assert case not in seen
        seen.add(case)
        group, events = test(trial, code, tables, pooled)
        pulses[pr, bool(extra)] += len(events)
        excess.update(surplus(trial, events, code, extended))
        if hand == ROWS[pr]["first"] and not extra:
            print("Original", pr, events[:2], flush=True)
        channels, _ = marks(words[1], ROWS[pr])
        if not extra:
            originals[tuple(hand[1:])] = channels
        else:
            old = originals[tuple(hand[1:])]
            fixed = REPLAY["model"](ROWS[pr], hand, bytes(360), 1200)
            assert marks(fixed[1].hex(), ROWS[pr])[0] == old
            assert channels[: extra + 1] == old[: extra + 1]
            g, d = code[old[extra + 1 : extra + 41]]
            assert code[channels[extra + 1 : extra + 41]] == (g, (d + 1) % 40)
        grants = bytes(int(t == extra and extra > 0) for t in range(360))
        assert words == [x.hex() for x in REPLAY["model"](ROWS[pr], hand, grants, 1200)]
    expected = {
        (pr, (row["first"][0], *h), 0)
        for pr, row in enumerate(ROWS)
        for h in product(range(3), repeat=6)
    }
    expected.update(
        (False, tuple(h), x)
        for h in C["ev"]["PANEL"]["openings"](ROWS[0], C["ev"]["READ"])
        for x in range(100, 140)
    )
    assert seen == expected
    assert excess == {0: 4920, 1: 2820, 2: 4008, 3: 954, 4: 1980}
    print("Excess reports", excess)
    print(len(seen), "runs", pulses, "total pulses", sum(pulses.values()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
