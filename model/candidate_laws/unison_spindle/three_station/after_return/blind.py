"""Hide one comparison. Use the first contrasts and other orderings only."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import chi2

from ....chime import ports, sphere
from ....unison_loom import connection, reader
from ...regular_ball import drive
from ...seal_survey import larger
from . import listen

HERE = listen.HERE
HIDDEN = (198, 1722)


def inputs(info, tape):
    layout = {k: info[k] for k in drive.LAYOUT}
    orders = np.sign(tape["lo"] - tape["hi"]).astype(np.int8)
    orders[HIDDEN] = 0
    return layout, tape["lo"][0] - tape["hi"][0], orders


def forecast(args, *, hidden=HIDDEN, prefix=False):
    """Forward conditional means, without any detector, hand, route or seed."""
    (layout, initial, order), choice = args
    if set(layout) != set(drive.LAYOUT) or order[hidden] or choice not in (-1, 1):
        raise ValueError("unmasked or unrecognized input")
    appointments = order.copy()
    appointments[hidden] = choice
    m = reader.layout(layout)
    mesh = connection.Mesh(layout)
    np.testing.assert_array_equal(m.pair, mesh.ends)
    loads = np.array(layout["initial_loads"], int)
    z = np.sqrt(connection.S) * initial / 2
    a = np.expm1(1j * z)[:, None, None]
    link = np.eye(5) + a * ports.P[m.port] + a.conj() * ports.Q[m.port]
    electric = np.zeros_like(link)
    journal, currents, rate, close = [], [], [], []
    for t, row in enumerate(appointments):
        if not (0 in loads and 2 in loads):
            raise ValueError("continuation beyond consent")
        code, gain = drive.compare(m, loads, row)
        journal.append(code)
        currents.append(gain)
        loops, gradient = mesh.evaluate(link)
        rate.append(connection.channels(loops))
        link, electric = mesh.step(link, electric, gain, gradient)
        close.append(connection.central(electric))
    if not prefix and 0 in loads and 2 in loads:
        raise ValueError("premature stop")
    return dict(
        rate=np.stack(rate),
        close=np.stack(close),
        current=np.stack(currents),
        words=np.stack(journal, axis=1).astype(np.uint8),
    )


def window(x, a, b, truth):
    y, first, second = x[:, a - 1 : b]
    d = first - second
    gap = float(np.linalg.norm(d.ravel()) / np.sqrt(3))
    score = float((d * (y - (first + second) / 2)).sum() / (3 * gap)) if gap else None
    rss = float(((y - x[1 + truth, a - 1 : b]) ** 2).sum() / 3)
    tail = 2 * min(chi2.cdf(rss, y.size), chi2.sf(rss, y.size))
    return dict(gap=gap, score=score, rss=rss, dof=y.size, tail=float(tail))


def test_record(info, tape, candidates):
    positive, negative = candidates
    truth = int(tape["lo"][HIDDEN] < tape["hi"][HIDDEN])
    np.testing.assert_array_equal(
        candidates[truth]["words"], sphere._codes(info).reshape(1280, -1, 3)
    )
    delta = positive["current"] - negative["current"]
    _, _, _, cuts = listen.graph(info, delta)
    result = dict(negative=truth, groups={})
    for name, ids in cuts.items():
        entry = {}
        for m, idx in ids.items():
            x = np.stack([v[m][:, idx] for v in (tape, positive, negative)])
            entry[m] = {f"{a}-{b}": window(x, a, b, truth) for a, b in listen.WINDOWS}
        result["groups"][name] = entry
    return result


def run(pilot, repeat, l3):
    source, archive, receipts = listen.unpack(pilot, repeat)
    info, external, _, seals = larger.read(l3, "spindle", "L3-1804")
    cases = {a: (source[a], archive["new" + a]) for a in ("000", "100")}
    cases["release"] = info, external
    material = [inputs(*row) for row in cases.values()]
    for layout, initial, order in material[1:]:
        if layout != material[0][0]:
            raise ValueError("different setup")
        np.testing.assert_array_equal(order, material[0][2])
    np.testing.assert_array_equal(material[0][1], material[1][1])
    base = material[0]
    coarse = (base[0], np.nextafter(base[1], np.copysign(np.inf, base[1])), base[2])
    same_platform = np.array_equal(base[1], material[2][1])
    work = [base, coarse] + ([] if same_platform else [material[2]])
    with ProcessPoolExecutor(max_workers=2) as pool:
        values = list(pool.map(forecast, [(x, flip) for x in work for flip in (1, -1)]))
    out = dict(
        same_contrasts=same_platform,
        receipts=seals,
        plan=listen.booking.digest(HERE / "BLIND_PLAN.md"),
        readings={},
    )
    for name, item in cases.items():
        pair = values[-2:] if name == "release" and not same_platform else values[:2]
        out["readings"][name] = test_record(*item, pair)
    out["readings"]["rounded"] = test_record(*cases["000"], values[2:4])
    return out, base, values[:2]


if __name__ == "__main__":
    data, base, means = run(*map(Path, sys.argv[1:]))
    (HERE / "blind.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    selected = {}
    for k in listen.HOMES:
        m = reader.layout(base[0])
        for key, idx in (
            ("rate", base[0]["faces"][k]),
            ("close", np.where((m.pair == k).any(1))[0]),
        ):
            selected[f"{k}_{key}"] = np.stack([item[key][:, idx] for item in means])
    np.savez_compressed(
        HERE / "predictions.npz", initial=base[1], orders=base[2], **selected
    )
    for a, row in data["readings"].items():
        print(a, row["negative"], row["groups"]["494"]["rate"]["202-316"])
