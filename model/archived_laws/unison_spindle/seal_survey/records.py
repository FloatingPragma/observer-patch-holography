"""Conditional odds from a single opening and the clock that later belongs to the tip."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr, log_ndtr

from ...unison_loom import seal_clock
from .. import clock_trial
from ..conditional_entropy import archive, generate, stock
from ..wall_clock import replication
from . import hands

HERE = Path(__file__).parent
SAMPLE = generate.HERE / "sample"


def odds(tape, groups):
    data = []
    for k, (dates, edges, hi, _, cases, _) in groups.items():
        parent = edges[:, 0]
        a = 2 * hi - 1
        d = (
            a
            * (tape["lo"][dates, parent] - tape["close"][dates - 1, parent])
            / np.sqrt(18)
        )
        # Exact blank using the independent average instead of either side.
        avg = (tape["lo"][dates, parent] + tape["hi"][dates, parent]) / 2
        blank = a * (avg - tape["close"][dates - 1, parent]) / np.sqrt(12)
        data.extend(zip(d, cases == 0, blank, strict=True))
    if not data:
        return dict(n=0, quiet=0, expected=0.0, gain=0.0, reversed=0.0, blank=0.0)
    d, flag, blank = np.array(data).T

    def score(z):
        return float(np.sum(log_ndtr((2 * flag - 1) * z) + np.log(2)))

    return dict(
        n=len(data),
        quiet=int(flag.sum()),
        expected=float(ndtr(d).sum()),
        gain=score(d),
        reversed=score(-d),
        blank=score(blank),
    )


def calibration(info, book, edges):
    blocked = set()
    keep = []
    equal = (book[:, 0] == book[:, 1])[edges]
    for i in np.flatnonzero(equal.all(axis=1)):
        if i in blocked:
            continue
        keep.append(i)
        blocked.update(info["neighbors"][i])
    return np.array(keep, dtype=int)


def terminal(info, tape, signs, delay, bits, spindle):
    mesh, _, all_cuts = stock.groups(info, tape)
    _, _, last = stock.groups(info, tape, final_only=True)
    book = stock.words(info, mesh)[-1]
    result = dict(earlier=odds(tape, all_cuts), last=odds(tape, last))
    inputs = hands.entrance(info, mesh, tape, signs, spindle)
    v, port, x, start, contacts = inputs
    cal = calibration(info, book, contacts)
    if np.any(signs[-1, cal]):
        raise ValueError("calibration reset")
    result["calibration"] = hands.score(
        cal, delay, signs[-1, cal] != 0, bits, inputs, spindle
    )[0]
    if not last:
        return result
    ((k, g),) = last.items()
    dates, edges, hi, words, cases, _ = g
    t = int(dates[0])
    e, f = edges[0, :2]
    homes = mesh.pair[e]
    (tip,) = set(mesh.pair[f]) - set(homes)
    if contacts[tip, 2] != f:
        raise ArithmeticError("child not last")
    if any(book[j, 0] != book[j, 1] for j in contacts[tip, :2]):
        return result
    # Child receives no reset when equal. On the exposed branch,
    # local positive chooses the larger share for the tip.
    small = book[e, :2].sum() // 2
    stake = int(book[f, int(mesh.pair[f, 1] == tip)] - small)
    needs_quiet = bool((x[tip, -1] > 0) != stake)
    reset = bool(cases[0] and needs_quiet)
    if reset != (signs[t, tip] != 0):
        raise ArithmeticError("reset prediction")
    scored, p, q, r = hands.score(
        np.array([tip]), delay, np.array([reset]), bits, inputs, spindle
    )
    a = int(2 * hi[0] - 1)
    z = a * (tape["lo"][t, e] - tape["close"][t - 1, e]) / np.sqrt(18)
    prob = float(ndtr(z))
    result["sign"] = scored
    result["tip"] = dict(
        home=int(tip),
        parent=int(e),
        child=int(f),
        children=k,
        write=t + 1,
        delay=int(delay[tip]),
        last_before=int(start[tip]),
        stake=stake,
        ports=port[tip].tolist(),
        angles=x[tip].tolist(),
        quiet_chance=prob,
        quiet=bool(cases[0] == 0),
        vulnerable=needs_quiet,
        reset=reset,
        seal=int(bits[tip]),
        forecast=float(p[0]),
        after_reset=float(q[0]),
        after_carry=float(r[0]),
        vector=np.column_stack([v[tip].real, v[tip].imag]).tolist(),
    )
    return result


def tasks(root, extra):
    yield from archive.jobs(root, extra)
    for arm in generate.ARMS:
        for key, row in json.loads(
            (generate.HERE / f"{arm}.json").read_bytes()
        ).items():
            yield "sample_" + arm, key, SAMPLE / arm, row


def process(job):
    panel, key, base, row = job
    pin = None
    if base is None:
        _, pin, info, tape, signs, _ = replication.deliveries(row)
        base = row[0] / "spindle"
        row = pin[0]
        signs = signs[:, :, 0]
    else:
        info, tape, signs = clock_trial.read(base, key, row)
    hops = seal_clock.distances(info["neighbors"])
    with np.load(base / "records" / key / "versions.npz") as book:
        delay, bits = seal_clock.seal_bits(
            info, dict(book), row["receipts"][0]["active_sha256"], hops
        )
    item = terminal(info, tape, signs, delay, bits, panel != "sample_loom")
    return panel, key, pin, item


def pool(rows):
    out = {}
    for field in ("earlier", "last", "calibration", "sign"):
        present = [r[field] for r in rows if field in r]
        if present:
            out[field] = {k: sum(row[k] for row in present) for k in present[0]}
    return out


def run(root, extra, workers):
    cases, control, pins = {}, {}, {}
    with ProcessPoolExecutor(max_workers=workers) as executor:
        for panel, key, pin, row in executor.map(process, tasks(root, extra)):
            dest = control if panel == "sample_loom" else cases
            if key in dest:
                raise ValueError("repeated booking")
            dest[key] = dict(panel=panel, **row)
            if pin is not None:
                pins[key] = pin, None
            print(panel, key, row["last"]["n"], "tip" in row, flush=True)
    replication.combine(pins, lambda z: len(z))
    expected = json.loads((generate.HERE / "incidence.json").read_bytes())["cases"]
    if expected.keys() != cases.keys() or tuple(control) != generate.KEYS:
        raise ValueError("incomplete archive")
    for name, r in cases.items():
        ref = expected[name]["final"]
        if bool(ref) != bool(r["last"]["n"]):
            raise ValueError("gate change")
        if "tip" in r and r["tip"]["child"] != ref["edges"][1]:
            raise ValueError("different tip")
    panels = dict(all=pool(list(cases.values())), loom=pool(list(control.values())))
    panels.update(
        {
            p: pool([r for r in cases.values() if r["panel"] == p])
            for p in sorted(set(r["panel"] for r in cases.values()))
        }
    )
    return dict(panels=panels, cases=cases, control=control)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("extra", type=Path)
    p.add_argument("--workers", type=int, default=3)
    args = p.parse_args()
    result = run(args.root, args.extra, args.workers)
    print(result["panels"]["all"])
    (HERE / "records.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
