"""Read the source contrast on X's own clock and allow independent range calibration errors."""

from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "approach/read.py"))
CLOCK = run_path(
    str(
        HERE.parent
        / "live_ruler/motors/radar_prices/equal_budget/common/acceleration/return_clock.py"
    )
)
RAY = BASE["RAY"]
load = BASE["M"]["load"]


def science(book, ledger, root, chart, origins):
    _, events, sends, heard = CLOCK["ordered"](book, chart)
    removed = set()
    for i in range(0, len(ledger), 3):
        group = ledger[i : i + 3]
        m = group[0][0]
        assert [p[1] for p in group] == chart[str(m)]["doors"]
        for worker, v, credit, debit in group:
            assert m == worker
            issue = m, v, i // 3 + 1
            h, index = heard[issue]
            assert h == v
            # A service can add multiple credits to v before the instrument retires
            # its one motor payment. Compare at the *end* of this committed batch.
            c0, d0 = origins[str(v)]
            n = credit - c0 + debit - d0
            assert index <= n and (n == 0 or (v, n) in events)
            assert sum(events[v, j][0] for j in range(1, n + 1)) == credit - c0
            assert all(events[v, j][0] for j in range(index, n + 1))
            removed.update((sends[issue], heard[issue]))
    residual = {}
    for site, raw in book.items():
        keep = bytes(
            b
            for j, b in enumerate(bytes.fromhex(raw), 1)
            if (int(site), j) not in removed
        )
        if keep:
            residual[site] = keep.hex()
    return BASE["M"]["flight"](root, residual, chart)


def date(shot, trial, sources, chart):
    _, x, y, o, f = shot["members"]
    m, z = shot["motor"], shot["landing"]
    p, event, sends, heard = CLOCK["ordered"](shot["report"], chart)
    assert all(
        shot["report"].get(h, "").startswith(raw) for h, raw in shot["cut"].items()
    )
    launch, first, second = sends[x, y, 1], heard[x, y, 1], heard[y, z, 1]
    future = CLOCK["future"]
    assert first in future(p, launch) and second in future(p, first)
    z_paid = next(n for t, n in heard.items() if t[:2] == (z, y) and event[n][2] & 8)
    reply = next(n for t, n in heard.items() if t[:2] == (y, x) and event[n][2] & 16)
    assert z_paid in future(p, second) and reply in future(p, z_paid)
    ticks = [heard[m, x, n] for n in range(1, 11)]
    lo = sum(t[1] < launch[1] for t in ticks)
    hi = next(i for i, t in enumerate(ticks, 1) if t[1] > reply[1])
    assert lo == 3 and ticks[hi - 1] in future(p, second)

    def status(node):
        j = shot["opening_x"][0] + sum(event[x, i][0] for i in range(1, node[1] + 1))
        (cut,) = [row for row in shot["x_receipts"] if row[0] < j <= row[1]]
        return cut[2] == trial["opening_bids"], cut[3] == shot["opening_sources"]

    assert all(str(s) not in shot["cut"] for s in sources)
    assert shot["cut_bids"] == trial["opening_bids"]
    return lo, hi, status(reply), status(ticks[hi - 1])


def height2(sq):
    # Six squared edges for (Y,X,O,F). Gram uses vectors YX, YO and YF.
    yx, yo, yf, xo, xf, of = sq
    a, b, d = (yx + yo - xo) / 2, (yx + yf - xf) / 2, (yo + yf - of) / 2
    area2 = yx * yo - a * a
    if area2 <= 0:
        return None
    return yf - (yo * b * b - 2 * a * b * d + yx * d * d) / area2


def worst(sq, error):
    # A common change of length unit factors out. Each of the six distances
    # may independently differ from its purchased value by up to 'error'.
    factors = ((1 - error) ** 2, (1 + error) ** 2)
    heights = []
    ratios = []
    for choice in product(factors, repeat=6):
        edge = [v * s for v, s in zip(sq, choice, strict=True)]
        height = height2(edge)
        if height is None or height <= 0:
            return F(0), F(0)
        heights.append(height)
        ratios.append(height / edge[0])
    return min(heights), min(ratios)


def floor_root(times, value):
    return isqrt(value.numerator * times**2 // value.denominator)


def check(box, old, filename):
    chart = box["roster"]
    rows = {}
    for key, ref in old["trials"]["C3"]["continuation"].items():
        x, y, f = ref["stations"]
        o = old["trials"]["blank"]["continuation"][key]["stations"][2]
        common_count = {}
        common_distance = {}
        times = {}
        for arm, trial in box["trials"].items():
            shot = trial["continuation"][key]
            assert trial["formation"] == old["trials"][arm]["formation"]
            assert trial["opening_bids"] == old["trials"][arm]["opening_bids"]
            assert shot["motor"] == ref["motors"][0] and shot["motor_grant"] == (
                30 if x == 12 else 31
            )
            c = box["sources"][1]
            assert shot["members"] == [c, x, y, o, f] and shot["landing"] == (
                f if arm == "C3" else o
            )
            assert [len(b) - 1 for b in shot["cut_bids"]] == [
                2,
                2 if arm == "blank" else 1,
            ]
            # On the idle control, each payee's first new entry is its motor receipt.
            idle_p = CLOCK["ordered"](shot["idle"], chart)
            idle_heard = idle_p[3]
            origins = {}
            for m, v, c1, d1 in shot["idle_log"][:3]:
                n = idle_heard[m, v, 1][1]
                assert n == 1
                origins[str(v)] = (c1 - 1, d1)
            assert len(shot["idle_log"]) == 30 and science(
                shot["idle"], shot["idle_log"], x, chart, origins
            ) == [x]
            assert science(shot["cut"], shot["cut_log"], x, chart, origins) == [
                x,
                y,
                shot["landing"],
            ]
            assert (
                len(shot["report_log"]) == 30
                and shot["report_log"][: len(shot["cut_log"])] == shot["cut_log"]
            )
            times[arm] = date(shot, trial, box["sources"], chart)
            survey = shot["survey"]
            grants = {}
            if arm != "C3":
                grants[str(box["donor"])] = 3
            if arm != "direct":
                grants[str(c)] = 1
            assert survey["pad"] == grants
            work = BASE["WORK"]
            initial = work(trial["formation"]) + work(shot["cut"])

            def column(label, col):
                book = col["book"]
                RAY["certify_column"](book, chart)
                gross = initial + work(book)
                assert common_count.setdefault(label, gross) == gross
                ledger = shot["cut_log"] + col["retired"]
                assert len(ledger) == 30
                for i in range(0, len(ledger), 3):
                    assert [(v[0], v[1]) for v in ledger[i : i + 3]] == [
                        (shot["motor"], v) for v in chart[str(shot["motor"])]["doors"]
                    ]
                for index, (motor, v, credit, debit) in enumerate(col["retired"]):
                    _, c0, d0 = survey["local"][str(v)]
                    end = credit - c0 + debit - d0
                    assert end > 0
                    entries = bytes.fromhex(book[str(v)])[:end]
                    slot = chart[str(v)]["incoming"].index(motor)
                    assert len(entries) == end
                    assert sum(b % 8 >= 3 for b in entries) == credit - c0
                    assert sum(b % 8 == 3 + slot for b in entries) == index // 3 + 1
                return {str(h): book.get(str(h), "") for h in survey["watched"]}

            prices = {
                "local": {str(h): survey["local"][str(h)] for h in survey["watched"]},
                "blank": column("zero", survey["zero"]),
                "columns": {},
            }
            for dose, group in survey["columns"].items():
                prices["columns"][dose] = {
                    h: column((dose, h), col) for h, col in group.items()
                }
            ds = RAY["CAL"](prices, shot["members"], chart)
            for n, d in ds.items():
                assert common_distance.setdefault(n, d) == d
        assert times["C3"][:2] == times["blank"][:2] == times["direct"][:2]
        lo, hi = times["C3"][:2]
        assert (lo, hi) == (3, 6 if x == 12 else 5)
        assert times["C3"][2:] == ((True, True), (True, True))
        if x != 12:
            assert times["C3"] == times["blank"] == times["direct"]
        else:
            assert (
                times["blank"][2:]
                == times["direct"][2:]
                == ((False, False), (False, False))
            )
        for n, d in common_distance.items():
            sq = [d[u, v] for u, v in combinations([y, x, o, f], 2)]
            h = height2(sq)
            assert h and h > 0
            uniform = 2 * floor_root(10**6, h) // (hi - lo) ** 2
            # Bracket the first relative calibration with a planar realization.
            # Along the segment from the measured squares to this failing corner
            # the base Gram stays positive definite and the height crosses zero.
            lo_err, hi_err = 0, 2000  # integer basis points
            while hi_err - lo_err > 1:
                mid = (hi_err + lo_err) // 2
                if worst(sq, F(mid, 10000))[0]:
                    lo_err = mid
                else:
                    hi_err = mid
            e = F(hi_err, 10000)
            assert any(
                (value := height2([v * s for v, s in zip(sq, choice, strict=True)]))
                is not None
                and value <= 0
                for choice in product(((1 - e) ** 2, (1 + e) ** 2), repeat=6)
            )
            robust, ratio = worst(sq, F(1, 10))
            assert robust > 0 and ratio > 0
            err = 2 * floor_root(10**6, robust) // (hi - lo) ** 2
            scale_free = floor_root(10**6, 4 * ratio)
            assert scale_free > 1393000 and lo_err >= 1600
            rows[x % 10**6, n] = (uniform, err, scale_free, lo_err, hi_err)
            print(
                filename,
                x % 10**6,
                n,
                "span <",
                hi - lo,
                "normal D >",
                uniform / 1e6,
                "10% range errors >",
                err / 1e6,
                "scale-free with 10% errors >",
                scale_free / 1e6,
                "first planar calibration in basis points",
                lo_err,
                hi_err,
            )
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    orig = load(HERE.parent / "leg_times/books.json.gz")
    for name in ("books", "held"):
        data = load(HERE / (name + ".json.gz"))
        narrow, wide = (check(data[w], orig[w], w) for w in ("14", "18"))
        assert narrow == wide
