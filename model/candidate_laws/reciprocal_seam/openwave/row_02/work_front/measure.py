"""Terminal field work on separate copies of the 38077–38078 preparation."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from struct import Struct

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.beam.flight import (
    read as flight,
)

HERE = Path(__file__).resolve().parent
EXTRA = "22c4fe1245a5ac8db49da2939f581db15af59035a74831d69caef8377d25ce29"
L, F = flight.L, flight.F
STAGE = (F, 1360103639)
VIA = 1360103641
DELIVERY = [(flight.S, VIA), (VIA, L), (flight.S, VIA)]
SCHEDULE = [(L, 0), (L, 1), (F, 1), (F, 2)]


def sample(full=False):
    # Full replay of the source, old chart and clocks also checks the run manifest.
    prior = json.loads((flight.HERE / "record.json").read_bytes())
    assert json.loads(json.dumps(flight.measure(full), default=str)) == prior
    raw = (HERE / "extra.json").read_bytes()
    assert sha256(raw).hexdigest() == EXTRA
    extra = dict(json.loads(raw))
    native = flight.cavity.N
    if full:
        root = native.stock.m.ARCHIVE / native.stock.m.RUN / "material"
        check = {i: b"" for i in extra}
        for name, fmt in native.FORMATS.items():
            width = Struct(fmt).size
            with (root / name).open("rb", buffering=0) as stream:
                for i in check:
                    stream.seek(i * width)
                    check[i] += stream.read(width)
        assert {i: v.hex() for i, v in check.items()} == extra
    data = dict(json.loads((flight.HERE / "rows.json").read_bytes()))
    assert len(extra) == 97 and not extra.keys() & data.keys()
    data.update(extra)
    cols, n, rows, links, _ = flight.cavity.chart(data.__getitem__, depth=3)
    assert len(data) == len(rows) == 288 and len(cols) == 67
    sides = flight.pilot.signs(cols)
    for c in cols:
        div = Counter()
        for (x, y), s in c.items():
            div[x] += s
            div[y] -= s
        assert not any(div.values())
    for x in (F, L):
        taps = [tuple(sorted((a, b))) for a, b in links if a == x]
        assert len(taps) == 3 and all(len(sides[e]) == 2 for e in taps)
        # Even the opening background must be exact at count two.
        assert all(len(sides[t]) == 2 for e in taps for j in sides[e] for t in cols[j])
    beam = flight.beam
    p, labels, prepared, (a, b, tag) = beam.prepare(beam.cuts.source.source_data())
    initial = {
        e: Q(rows[e[0]]["electric.i8"][address[1]])
        for e, address in links.items()
        if e[0] < e[1]
    }
    assert sides.keys() <= initial.keys()
    for i, z in enumerate(prepared):
        x, y = beam.endpoints(p, i)
        e = tuple(sorted((x, y)))
        if e in initial:
            sign = 1 if x < y else -1
            assert initial[e] == sign * p["e"][i]
            initial[e] = sign * z
        else:
            assert z == p["e"][i]
    for x, y in links:
        if x in (L, F):
            for t in (x, y):
                if t not in labels:
                    labels[t] = native.label(t, rows[t])
    return prior, cols, n, links, labels, initial, (a, b, tag)


def energy(cols, n, e, b):
    # The unobserved exterior cancels in every instantaneous work difference.
    total = sum(z * z for z in e.values())
    for c, size, m in zip(cols, n, b, strict=True):
        if m:
            total += Q(size, 6) * m * m - m * sum(s * e[t] for t, s in c.items()) / 3
    return total / 36


def propagate(cols, n, e):
    e = e.copy()
    b = [Q(0)] * len(n)
    frames = [(e.copy(), b.copy())]
    start = energy(cols, n, e, b)
    for _ in range(2):
        for j, c in enumerate(cols):
            b[j] -= Q(2, n[j]) * sum(s * e[t] for t, s in c.items())
        for m, c in zip(b, cols, strict=True):
            if m:
                for t, s in c.items():
                    e[t] += s * m / 3
        assert energy(cols, n, e, b) == start
        frames.append((e.copy(), b.copy()))
    return frames


def exchange(labels, e, x, y):
    edge = tuple(sorted((x, y)))
    s = 1 if x < y else -1
    old = s * e[edge]
    term = swap_term(labels[x], labels[y], old)
    labels[x], labels[y] = term.left, term.right
    e[edge] = s * term.flux
    return term.flux - old


def visitors(cols, n, links, labels, frame, home):
    start, b = frame
    e, stocks = start.copy(), labels.copy()
    base = energy(cols, n, e, b)
    if home == F:
        assert exchange(stocks, e, *STAGE) == -1
    ready = energy(cols, n, e, b)
    gains, work, reading = [], [], []
    for y in sorted(y for x, y in links if x == home):
        # One terminal exchange per copy. The previous visitor never remains.
        after = e.copy()
        d = exchange(stocks.copy(), after, home, y)
        assert d
        w = energy(cols, n, after, b) - ready
        gains.append(d)
        work.append(w)
        reading.append((36 * w / d - d) / 2)
    return dict(
        stage_work=ready - base,
        gains=gains,
        work=work,
        thirds=reading,
        cut=sum(reading),
    )


def measure(full=False):
    prior, cols, n, links, labels, initial, (a, b, tag) = sample(full)
    # Two signs give a local hand on matched clock replicas. Use the earlier
    # 3636 calibration and construct the same check on a 3510 contact.
    hand = flight.check_word(tag, labels, links)
    assert flight.check_word(tag[::-1], labels, links) == flight.add((-1, hand))
    tap = (L, 1360103511)
    clock = [hand[tap], next(flight.pilot.direct(cols, n, hand, 1))[tap]]
    assert abs(clock[0] - clock[1]) > Q(2, 1000)
    pulses = []
    for trial in prior["arms"]["launches"]:
        u, v = trial["turns"]
        word = flight.beam.word(a, u) + flight.beam.word(b, v)
        shift = flight.check_word(word, labels, links)
        opening = initial.copy()
        for e, d in shift.items():
            opening[e] += d
        frames = propagate(cols, n, opening)
        bills = [visitors(cols, n, links, labels, frames[t], x) for x, t in SCHEDULE]
        if not pulses:
            assert (u, v) == (0, 0)
            blank = bills
        for i, (bill, idle) in enumerate(zip(bills, blank, strict=True)):
            assert bill["gains"] == [1] * 3
            diff = [w - z for w, z in zip(bill["work"], idle["work"], strict=True)]
            expected = (
                [0] * 3 if i == 0 else list(map(Q, trial[("", "L1", "F1", "F2")[i]]))
            )
            assert [36 * z for z in diff] == expected
            assert bill["cut"] == idle["cut"] and sum(diff) == 0
            bill["minus_blank"] = diff
        pulses.append(dict(turns=[u, v], bills=bills))
    # Same launch/blank pair with one lower actively delivered to L. No
    # comparisons intervene during the transposition.
    controls = []
    for entry in (pulses[0], pulses[-1]):
        u, v = entry["turns"]
        e = initial.copy()
        for t, z in flight.check_word(
            flight.beam.word(a, u) + flight.beam.word(b, v), labels, links
        ).items():
            e[t] += z
        stocks = labels.copy()
        for x, y in DELIVERY:
            assert (x, y) in links
            exchange(stocks, e, x, y)
        assert stocks[VIA] == labels[VIA] and stocks[flight.S] == labels[L] == 4
        assert stocks[L] == labels[flight.S] == 5
        frames = propagate(cols, n, e)
        bills = [visitors(cols, n, links, stocks, frames[t], L) for t in (0, 1)]
        for bill, ref in zip(bills, entry["bills"][:2], strict=True):
            assert bill["gains"] == [4] * 3
            bill["minus_undelivered_cut"] = bill["cut"] - ref["cut"]
            assert (
                bill["minus_undelivered_cut"]
                == CHARGE_THIRDS[5] - CHARGE_THIRDS[4]
                == -3
            )
        controls.append(dict(turns=[u, v], bills=bills))
    return dict(
        run=prior["run"],
        manifest=prior["manifest"],
        rows=288,
        faces=len(cols),
        contacts={x: [links[x, y] for a, y in sorted(links) if a == x] for x in (L, F)},
        stage=STAGE,
        schedule=SCHEDULE,
        hands={
            L: dict(tap=links[tap], word=tag, hand=clock),
            F: prior["clocks"][str(F)],
        },
        pulses=pulses,
        delivery=DELIVERY,
        delivered_at_L=controls,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = json.dumps(measure(args.full), default=str, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.write:
        path.write_text(receipt)
    assert path.read_text() == receipt
    print(
        "Verified terminal work at both receivers, matched blanks and charged transfers."
    )


if __name__ == "__main__":
    main()
