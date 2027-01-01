"""Sharp operation predictions on a cyclic clock, with no assumption of a state return."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(
    str(
        HERE
        / "../../../../../../../../../collective_current/phase_transport/paired_clock/period_bounds/dispatch/rate_error/two_returns.py"
    )
)
STARTS = {
    662994: [26, 27, 28, 29, 14, 15],
    662999: [25, 26, 27, 28, 9, 10],
    1728332: [5, 6, 7, 8, 9, 4],
    1728345: [15, 16, 17, 18, 19, 20],
}
# T, phases at code 0 through 5, reciprocal flight
GRIDS = (
    (16, (0, 2, 4, 8, 10, 12), 1),
    (18, (0, 2, 4, 10, 12, 14), 2),
    (18, (0, 4, 6, 10, 12, 14), 1),
)


def candidates(n):
    """Positive local gaps and mandatory flights. Clock positions are two subunits apart."""
    allowed = []
    for others in combinations(range(1, n), 5):
        u, v, r, s, t = others
        d = 2 * s - u - n
        if d == t + s - v - n and 0 < d < r - v:
            allowed.append((2 * n, tuple(2 * q for q in (0, *others)), d))
    return allowed


def local(book, site, partner, chart, count):
    """Stop at the end of the agreed number of complete intakes and issues."""
    direct = 3 + chart[site][1].index(partner)
    i = 0
    ticks = {}
    for turn in range(count):
        for issues in (True, False) if site % 2 == 0 else (False, True):
            if issues:
                assert book[i : i + 3] == bytes(range(3))
                n = 3
            else:
                n = 0
                while book[i + n] >= 3:
                    n += 1
                intake = book[i : i + n]
                assert list(intake) == sorted(set(intake)) and intake.count(direct) == 1
            for j in range(n):
                ticks[site, i + j + 1] = turn + int(issues and site % 2)
            i += n
    cyclic = bytes(range(6)) * 2
    starts = [book.find(cyclic[j : j + 6], 0, i) + 1 for j in range(6)]
    assert min(starts) > 0
    return ticks, starts


def missing(book, size, phase, start):
    """At each of six proposed dates ask for the code, or an explicit absence."""
    groups = book.split(bytes(range(3)))[start : start + 64]
    assert len(groups) == 64 and groups == groups[:8] * 8
    samples = {}
    for cycle, intake in enumerate(groups):
        for k, pos in enumerate(phase):
            samples[cycle * size + pos // 2] = k if k < 3 or k in intake else 6
    assert len(samples) == 64 * 6
    # No query at any of the unused grid positions. Compare only actual pairs.
    lags = set()
    display = {}
    for i, value in samples.items():
        assert display.setdefault(i % (8 * size), value) == value
        for lag in range(1, 8 * size):
            if i + lag in samples and samples[i + lag] != value:
                lags.add(lag)
    assert len(lags) == 8 * size - 1
    assert F(len(lags), 16) == {8: F(63, 16), 9: F(71, 16)}[size]


def programs(lab):
    """Minimum Hilbert space for a single predictor programmed only by its input."""
    p = lab["sites"][0]
    words = []
    for count in range(1, 5):
        raw = bytes.fromhex(lab["runs"][str(count)]["words"][str(p)])
        groups = raw.split(bytes(range(3)))[33:97]
        assert groups == groups[:8] * 8
        words.append(groups)
    totals = []
    for grids in (GRIDS[:1], GRIDS[1:2], GRIDS[2:], GRIDS[1:]):
        n = grids[0][0] // 2
        width = 8 * n
        queries = []
        for period, phases, _ in grids:
            assert period == 2 * n
            for groups in words:
                # Only readings inside three consecutive recorded turns.
                answers = {
                    b * n + q // 2: k if k < 3 or k in g else 6
                    for b, g in enumerate(groups[:24])
                    for k, q in enumerate(phases)
                }
                queries.append(answers)
        # For any two starts, compare the earlier one at an offset that
        # makes the earlier query occur at or after its starting position.
        # Use three actual turns to cover starts and every possible lag.
        for i, first in enumerate(queries):
            for j, second in enumerate(queries):
                for lag in range(int(i == j), width):
                    assert any(
                        t + lag in second and v != second[t + lag]
                        for t, v in first.items()
                        if width <= t < 2 * width
                    )
        totals.append(len(queries) * width)
    return tuple(totals)


def wait_bound(sites, books, sent, ticks):
    """Crossed payments on the free release, all indices local and one-based."""
    p, h, d, _, _, f, _ = sites
    v, u = 662996, 663003
    assert sent[h, 51] == (v, 32)
    assert sent[u, 34] == (v, 33) and sent[u, 35] == (d, 50)
    assert sent[f, 47] == (d, 51) and sent[f, 48] == (p, 56)
    for station, first, codes in (
        (v, 32, (3, 4)),
        (u, 34, (0, 1)),
        (d, 50, (4, 5)),
        (f, 47, (1, 2)),
    ):
        assert books[station][first - 1 : first + 1] == bytes(codes)
    assert (books[p][55], ticks[p, 56], books[h][50], ticks[h, 51]) == (5, 10, 1, 11)
    # A necessary candidate under a stronger assumption of identical delays.
    ten = [(T, ph, b) for T, ph, b in candidates(10) if ph[2] > 2 * ph[1]]
    assert ten == [(20, (0, 2, 6, 10, 12, 16), 1)]
    margins = []
    for period, phase, flight in (*GRIDS, *ten):
        _, r, s, _, a, b = phase
        origin = r + flight - a
        difference = (10 * period + b) - (11 * period + origin + r) - flight
        assert difference == s - 2 * r
        margins.append(F(difference, period))
    assert margins == [0, 0, F(-1, 9), F(1, 10)]
    assert -margins[2] / 2 == F(1, 18)
    assert 1 / margins[3] == 10


def audit(lab, chart, run, arm=None, *, contacts=104, start=33):
    p, h, _, _, x, _, y = lab["sites"]
    books = {int(u): bytes.fromhex(w) for u, w in run["words"].items()}
    sent, rec = G["match"](chart, books)
    latest, inc, todo = G["project"](books, sent, (p, h, x, y))
    n = 88 if arm is not None else contacts
    ticks = {}
    for u, v in [(p, h), (h, p)]:
        t, starts = local(books[u], u, v, chart, n)
        if arm is not None:
            assert starts == STARTS[u]
        ticks.update(t)
    direct = [(a, b) for a, b in sent.items() if a in ticks and b in ticks]
    assert len(direct) == 2 * n
    if p == 662994:
        s = lab["sites"][3]
        assert sent[p, 3] == (s, 1) and sent[s, 2] == (p, 4)
        assert books[p][2:4] == bytes([2, 3])
        if arm == "free":
            wait_bound(lab["sites"], books, sent, ticks)
    markers = {}
    if arm is not None:
        for tag, expected in (("X", 8), ("Y", 4)):
            stops = []
            for k, _, _, leaf in G["reports"](lab, arm, tag, books, sent, rec, inc):
                markers[leaf] = k - 3
                stops.append(k)
            assert len(stops) * expected == 64 and all(
                b - a == expected for a, b in zip(stops, stops[1:])
            )
        assert len(markers) == 24

    for period, phase, d in GRIDS:
        assert phase[0] == 0 and 0 < phase[-1] < period
        assert (
            2 * d
            == 2 * phase[4] - phase[1] - period
            == phase[4] + phase[5] - phase[2] - period
        )
        # Each phase uses a different position of the Fourier clock.
        size = period // 2
        assert len({size * r // period for r in phase}) == 6
        assert all((size * r) % period == 0 for r in phase)
        missing(books[p], size, phase, 25 if arm is not None else start)
        offset = phase[chart[p][0].index(h)] + d - phase[4]
        times = {
            (u, i): period * b + phase[books[u][i - 1]] + offset * (u == h)
            for (u, i), b in ticks.items()
        }
        assert {times[b] - times[a] for a, b in direct} == {d}
        times.update({leaf: period * b + phase[4] for leaf, b in markers.items()})
        G["extend"](todo, times, sent, inc, d, strict=True)
    return len(direct), len(markers), len(sent)


def check():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == G["SOURCE"]["DIGEST"]
    originals = json.loads(raw)
    G["SOURCE"]["check"]()
    standard = []
    for lab in originals:
        chart = {int(k): v for k, v in lab["chart"].items()}
        for arm in ("free", "F", "Y"):
            standard.append(audit(lab, chart, lab["runs"][arm], arm))
    extra = []
    replay = run_path(str(HERE / "pause" / "read.py"))
    replay["check"]()
    for lab, other, control in zip(
        originals,
        *[
            json.loads(decompress((HERE / "pause" / name).read_bytes()))
            for name in ("pulses.json.gz", "eighth.json.gz")
        ],
        strict=True,
    ):
        assert programs(other) == (256, 288, 288, 576)
        chart = {int(k): v for k, v in lab["chart"].items()}
        for subset in (other, control):
            for key, entry in subset["chart"].items():
                assert chart.setdefault(int(key), entry) == entry
            for run in subset["runs"].values():
                extra.append(audit(lab, chart, run))
    assert len(extra) == 16
    six = F(25, 12)
    uniform = 6 * six / 5
    unequal = (5 + 4 * six) / 5
    assert (uniform, unequal) == (F(5, 2), F(8, 3))
    assert candidates(6) == candidates(7) == []
    assert candidates(8) == [GRIDS[0]]
    assert set(candidates(9)) == set(GRIDS[1:])
    assert [F(d, t) for t, _, d in GRIDS] == [F(1, 16), F(1, 9), F(1, 18)]
    return (
        tuple(map(sum, zip(*standard))),
        tuple(map(sum, zip(*extra))),
        uniform,
        unequal,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
