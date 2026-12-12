"""A registered aperture comparison including the delayed signal and its bearing."""

import argparse
import json
from pathlib import Path

import numpy as np

from ..measure import receipt, SEED_HAND, MAX_BANKS, hands
from ....row_26.vacuum_release.sphere import Survey
from ..atlas import charts, require
from ..detector import Detector
from .field import LAST, UNIT, FREQUENCIES, prepare, transfer, bounds, current, channels
from .late import compare
from .gain import intervention, STOP

HERE = Path(__file__).resolve().parent


def rounded(obj):
    if isinstance(obj, dict):
        return {key: rounded(value) for key, value in obj.items()}
    if isinstance(obj, (tuple, list)):
        return [rounded(v) for v in obj]
    return round(float(obj), 7) if isinstance(obj, (float, np.floating)) else obj


def error(transfer, z, row):
    """Finite history and division errors, propagated through both ratios."""
    h, m = transfer
    dh, dm = bounds(z)
    delay = (dm + dh * abs(m[0] / h[0])) / (abs(h[0]) - dh)
    dr = dh * (np.sum(abs(h[1:])) + 6 * (abs(h[0]) + dh))
    length = (
        np.sum(abs(np.imag(h[1:] * np.conjugate(h[0])))) * row["direction_fraction"]
    )
    return float(delay), float(np.rad2deg(np.arcsin(dr / length)))


def observe(det, ring, traces, census=None):
    bank, trace, reverse, guide, rec = prepare(det, ring, census=census)
    if traces is not None:
        traces[str(rec["source"])] = dict(
            forward=trace.tolist(), reverse=reverse.tolist()
        )
    out = []
    for decay, period in FREQUENCIES:
        z = np.exp(-1 / decay - 2j * np.pi / period)
        all_taps = transfer(trace, z)
        observed = all_taps[:, :7]
        ret = transfer(reverse, z)[:, 0]
        read = current(observed, guide)
        predicted = {key: op.solve(z) for key, op in bank.items() if key != "shared"}
        direct, entry = bank["shared"].solve(z, all_taps[:, 7:])
        reconstructed = observed - entry
        # Two independent predictions for the signal and logarithmic derivative.
        for check in (predicted["full"], direct + entry):
            require(np.max(abs(observed - check)) < 1e-8, "Discrepant optical transfer")
        delay, bearing = error(observed, z, read)
        require(delay < 1e-5 and bearing < 1e-5, "Unresolved group delay or direction")
        require(abs(read["delay"] - (ret[1] / ret[0]).real) < 1e-6, "Reciprocity")
        # Insert a known wait at readout. Retain the entire delayed record.
        padded = np.pad(trace[:, :7], ((2, 0), (0, 0)))
        wait = current(transfer(padded, z), guide)
        offset = wait["delay"] - read["delay"]
        require(
            abs(offset - 2) < 1e-8 and abs(wait["bearing"] - read["bearing"]) < 1e-8,
            "Undetected wait",
        )
        inferred = current(reconstructed, guide)
        ideal = current(direct, guide)
        require(
            abs(inferred["delay"] - ideal["delay"]) < 1e-5
            and abs(inferred["bearing"] - ideal["bearing"]) < 1e-5,
            "Unmodeled core response",
        )
        even = (predicted["punctured"] + predicted["parity"]) / 2
        out.append(
            dict(
                decay=decay,
                period=period,
                full=read,
                reverse_delay=float((ret[1] / ret[0]).real),
                added_wait=offset,
                within_eight=current(predicted["patch"], guide),
                avoiding_centre=current(predicted["punctured"], guide),
                even_crossings=current(even, guide),
                without_returns=inferred,
                shared_prediction=ideal,
            )
        )
    return dict(**rec, readings=out)


def interval(rec, row):
    limits = [rec["hand"]["radians"], rec["remote_hand"]["radians"]]
    tau = [row["full"]["delay"], row["reverse_delay"]]
    require(min(tau) > 0, "Negative time requires interval reversal")
    return [
        sum((t + j * 1e-5) * v[i] for t, v in zip(tau, limits, strict=True)) / 24
        for i, j in enumerate((-1, 1))
    ]


def differences(book):
    co, fl = book
    rows = []
    for x, y in zip(co["readings"], fl["readings"], strict=True):
        a, b = interval(co, x), interval(fl, y)

        def delta(op, k):
            return x[op][k] - y[op][k]

        require(
            all(
                abs(delta("without_returns", k)) < 1e-5
                for k in ("delay", "bearing", "amplitude")
            ),
            "Changed confined signal",
        )
        rows.append(
            dict(
                decay=x["decay"],
                period=x["period"],
                delay=delta("full", "delay"),
                bearing=delta("full", "bearing"),
                hand_radians=[a[0] - b[1], a[1] - b[0]],
            )
        )
    return rows


def core_signature(s, ring):
    a, b, ports, core, _ = channels(s, ring)
    ix = {x: i for i, x in enumerate(core)}
    require(
        len(ix) == 100 and all(s.dual.degree(x) == 6 for x in core),
        "Changed common sector",
    )
    adjacency = [sorted(ix[j] for j in s.dual[i] if j in ix) for i in core]
    return ix[a], ix[b], sorted(ix[i] for i in ports), adjacency


def run(traces=None):
    s = Survey(4)
    source = receipt(s)
    det = Detector(s)
    rings = charts(s)
    require(
        core_signature(s, rings[0]) == core_signature(s, rings[1]),
        "Non-isometric sector",
    )
    census = np.zeros((STOP + 1, det.ch.F), dtype=np.int64)
    book = [observe(det, rings[0], traces, census), observe(det, rings[1], traces)]
    gains = intervention(det, book[0], census, book[1], traces)
    return rounded(
        dict(
            source=source,
            chart_sha256=det.digests,
            divisions=UNIT,
            last=LAST,
            clock=dict(
                seed=SEED_HAND,
                queries=det.banks,
                limit=MAX_BANKS,
                shots=hands.SHOTS,
                tail=hands.TAIL,
            ),
            late=compare(s, rings, book),
            gains=gains,
            differences=differences(book),
            stations=book,
        )
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    opt = cli.add_mutually_exclusive_group()
    opt.add_argument("--verify", action="store_true")
    opt.add_argument("--traces", action="store_true")
    args = cli.parse_args()
    traces = {} if args.traces else None
    data = run(traces)
    result = (
        json.dumps(traces if args.traces else data, allow_nan=False, indent=1) + "\n"
    )
    if args.verify:
        require(
            (HERE / "measurements.json").read_text() == result,
            "Changed pulse comparison",
        )
        print(
            "Verified the two matched arcs, all counted late routes and six phase comparisons."
        )
    else:
        print(result, end="")
