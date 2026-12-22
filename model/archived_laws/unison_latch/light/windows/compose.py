"""A causal composition check using delivered readings from full settlements."""

from collections import Counter
from pathlib import Path
import json

import numpy as np

from ....unison_loom import reader
from ....unison_reply import packet
from ..refinement import read, chart
from . import paths, crossed, further, moving

OUT = Path(__file__).with_suffix(".json")
CHAIN = list(crossed.LINKS)
VERTICES = [18, 38, 28, 40]


def gain(trial):
    i, t, _ = trial
    return read.front._gains(reader.layout(i), read.words(i), t["lab"])


def contrast(base, trial, flips):
    """Every difference before the intervention, and all other offers, are forbidden."""
    i, t, h = base
    j, u, g = trial
    assert i["faces"] == j["faces"] and i["initial_loads"] == j["initial_loads"]
    np.testing.assert_array_equal(h[:4], g[:4])
    for k in t:
        np.testing.assert_array_equal(t[k][:4], u[k][:4])
    np.testing.assert_array_equal(t["lab"][4], u["lab"][4])
    np.testing.assert_array_equal(t["rate"][4], u["rate"][4])
    ref = np.stack([t[name][4] for name in ("lo", "hi")])
    expected = ref.copy()
    for e in flips:
        expected[:, e] = ref[::-1, e]
    np.testing.assert_array_equal(
        expected, np.stack([u[name][4] for name in ("lo", "hi")])
    )
    gain0, gain1 = gain(base)[4], gain(trial)[4]
    return np.flatnonzero(gain0 != gain1), np.abs(t["close"][4] - u["close"][4])


def raw_window(base, pulse, source, sign):
    loop, _, diff, _ = read.match(base, pulse, source, sign)
    # Changed readings in this window are due to the opening alone.
    if diff[:5].any():
        raise ValueError("unmatched gains before loop six")
    delta = loop[:, VERTICES]
    return dict(
        raw=read.hits(delta, 0).tolist(),
        by_tol=[read.hits(delta, tol).tolist() for tol in read.LEVELS],
        shifts=delta[:6].tolist(),
    )


def chain_words(trial):
    i, t, h = trial
    m = reader.layout(i)
    records = read.words(i)[4]
    codes = []
    for e in CHAIN:
        x, y = m.pair[e]
        slot = np.flatnonzero(t["lab"][4, x] == y).item()
        codes.append(int(records[x, slot]))
    return dict(
        writes=len(h),
        codes=codes,
        gains=gain(trial)[4, CHAIN].tolist(),
        close=float(t["close"][4, 105]),
        offers=[float(t[k][4, 105]) for k in ("lo", "hi")],
    )


def compose(ref, switched):
    trials = {key[1:]: x for key, x in crossed.load()}
    i = ref[0]
    mesh = reader.layout(i)
    homes = mesh.pair[CHAIN].tolist()
    assert homes == [[36, 39], [38, 39], [38, 77], [57, 77], [57, 59]]
    for e, coords in ((78, [18, 38]), (105, [28, 40])):
        a, b = mesh.pair[e]
        assert sorted(set(i["faces"][a]) & set(i["faces"][b])) == coords
    rows = []
    for e in (4, 54):
        for sign in (-1, 1):
            off = trials[e, sign, 0, 0]
            on = trials[e, sign, 1, 0]
            changed, shift = contrast(off, on, [78])
            rows.append(
                dict(
                    source=e,
                    sign=sign,
                    changes=changed.tolist(),
                    loops_off=raw_window(ref, off, e, sign),
                    loops_on=raw_window(switched, on, e, sign),
                    before=chain_words(off),
                    after=chain_words(on),
                    difference=float(shift[105]),
                )
            )
    controls = []
    for k in CHAIN[1:]:
        for start in (0, 1):
            trial = trials[-1, 0, start, k]
            changed, shift = contrast(ref, trial, [k] + ([78] if start else []))
            controls.append(
                dict(
                    cut=k,
                    start=start,
                    changes=changed.tolist(),
                    result=chain_words(trial),
                    difference=float(shift[105]),
                )
            )
    return dict(
        endpoints=VERTICES,
        homes=homes,
        base=chain_words(ref),
        swap=chain_words(switched),
        crossed=rows,
        controls=controls,
    )


def report():
    refs = paths.controls()
    x = refs[crossed.SEED]
    m = chart.maps(x[0])
    theta = m["angle"][:, m["edges"]].min(axis=2)
    screens = []
    probes = []
    counts = [Counter() for _ in read.LEVELS]
    witness = None
    for (seed, w, e, sign), trial in paths.load():
        ref = refs[seed]
        if w == 5:
            changed, shift = contrast(ref, trial, [e])
            degrees = np.rad2deg(theta[e, changed])
            idx = changed[degrees >= 41]
            screens.append(
                dict(
                    seed=seed,
                    e=e,
                    writes=len(trial[2]),
                    changes=changed.tolist(),
                    separation=degrees.tolist(),
                    far=idx.tolist(),
                    far_close=shift[idx].tolist(),
                )
            )
            if seed == crossed.SEED and e == 78:
                witness = trial
        else:
            p = further.panel(ref, trial, e, sign, w, m)
            checked = []
            for row in p["rows"]:
                if abs(row["angle"] - np.pi / 3) > 1e-10:
                    continue
                pred = {
                    model: int(moving.arrivals(model, w, np.array(row["angle"])))
                    for model in moving.KNOTS
                }
                for j, count in enumerate(counts):
                    count["total"] += 1
                    if not p["prepared"]:
                        count["unprepared"] += 1
                    elif row["first"][j] < 0:
                        count["censored"] += 1
                    elif not row["isolated"][j]:
                        count["confounded"] += 1
                    else:
                        count["isolated"] += 1
                        count["incidence"] += int(row["first"][j] == row["target"])
                        for model, time in pred.items():
                            count[model] += int(row["first"][j] == time)
                checked.append(dict(**row, moving=pred))
            probes.append(
                dict(
                    seed=seed,
                    e=e,
                    writes=len(trial[2]),
                    prepared=p["prepared"],
                    trials=checked,
                )
            )
    if witness is None:
        raise ValueError("missing switch")
    return dict(
        receipts=[packet.digest(p) for p in (paths.BOOK, crossed.paths("crossed")[0])],
        levels=list(read.LEVELS),
        screen=screens,
        flight=probes,
        counts=counts,
        composition=compose(x, witness),
    )


if __name__ == "__main__":
    result = report()
    print(result["counts"])
    print([r for r in result["screen"] if r["far"]])
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
