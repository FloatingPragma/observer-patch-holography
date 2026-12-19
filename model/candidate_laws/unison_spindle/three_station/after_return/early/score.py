"""A single-record route test early in each of four complete Spindle histories."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from .....unison import observer, versions
from ....seal_survey import larger
from .. import blind, listen
from . import start

HERE = start.HERE
WINDOWS = [(10, 24), (25, 48)]


def delivered(folder, pin, station):
    for name, value in pin.items():
        if listen.booking.digest(folder / name) != value:
            raise ValueError("alternate archive")
    log = json.loads((folder / "home.json").read_bytes())
    with (
        np.load(folder / "pass.npz") as data,
        np.load(folder / "versions.npz") as saved,
    ):
        tape, book = dict(data), dict(saved)
    versions.audit(log, tape, book)
    previous = last = None
    seals = []
    for h in (station, 0, 1279):
        info, reports, hands, s = observer.delivered(
            log, tape, book, h, corner_bundle=True
        )
        if "lab" in reports or "seed" in info or {0, 2} <= set(info["final_loads"]):
            raise ValueError("unexpected preparation")
        if seals:
            if info != previous or s["active_sha256"] != seals[0]["active_sha256"]:
                raise ValueError("receiver disagreement")
            for m in reports:
                np.testing.assert_array_equal(reports[m], last[m])
        previous, last = info, reports
        seals.append(s)
    return info, reports, seals


def mask(info, tape, loc):
    layout = {k: info[k] for k in blind.drive.LAYOUT}
    signs = np.sign(tape["lo"][:48] - tape["hi"][:48]).astype(np.int8)
    signs[loc] = 0
    return layout, tape["lo"][0] - tape["hi"][0], signs


def predict(data, loc, stay):
    stay_first, move_first = [
        blind.forecast((data, side), hidden=loc, prefix=True) for side in (stay, -stay)
    ]
    for m in listen.METERS:
        np.testing.assert_array_equal(stay_first[m][: loc[0]], move_first[m][: loc[0]])
    return stay_first, move_first


def score(args):
    key, pins, p, base, root = args
    a, b = p["start"], p["other"]
    loc = p["label"] - 1, p["edge"]
    materials = {
        "release": delivered(
            base / "spindle" / key,
            {f: larger.PINS[f"spindle/{key}/{f}"] for f in listen.booking.FILES},
            a,
        )
    }
    for i in (0, 1):
        name = f"{key}-{i}"
        materials[str(i)] = delivered(root / name, pins[name]["files"], a)
    info, tape, _ = materials["release"]
    ref = json.loads((base / "spindle" / key / "receipts.json").read_bytes())
    if ref["receipts"] != materials["release"][2][1:] or materials["0"][0] != info:
        raise ValueError("different delivery")
    masks = {k: mask(row[0], row[1], loc) for k, row in materials.items()}
    layout, initial, signs = masks["release"]
    for k, row in materials.items():
        if start.select(row[0], row[1]) != p or masks[k][0] != layout:
            raise ValueError("selection failure")
        np.testing.assert_array_equal(masks[k][1], initial)
        np.testing.assert_array_equal(masks[k][2], signs)
    plus = np.sign(materials["0"][1]["lo"] - materials["0"][1]["hi"])
    minus = np.sign(materials["1"][1]["lo"] - materials["1"][1]["hi"])
    np.testing.assert_array_equal(np.argwhere(plus != minus), [loc])
    opposite = listen.current(materials["1"][0]) - listen.current(info)
    np.testing.assert_array_equal(np.argwhere(opposite), [loc, (loc[0] + 1, loc[1])])
    if np.any(opposite.sum(0)) or abs(opposite[loc]) != 1:
        raise ValueError("not a reversed single current")
    expected = predict(masks["release"], loc, p["stay"])
    rounded = predict(
        (layout, np.nextafter(initial, np.copysign(np.inf, initial)), signs),
        loc,
        p["stay"],
    )
    _, _, _, cuts = listen.graph(info, opposite)
    D, _ = listen.balance.design(info)
    groups = dict(
        home=dict(close=np.flatnonzero(D[a]), rate=info["faces"][a]),
        far=cuts["far"],
        all=dict(close=np.arange(1920), rate=np.arange(642)),
    )
    out = dict(pick=p, seals={k: r[2] for k, r in materials.items()}, tests={})
    local = dict(initial=initial, orders=signs)
    for tag, (h, y, _) in list(materials.items()) + [("rounded", materials["release"])]:
        choice = int(np.sign(y["lo"][loc] - y["hi"][loc]) != p["stay"])
        pair = rounded if tag == "rounded" else expected
        words = listen.records.sphere._codes(h).reshape(1280, -1, 3)[:, :48]
        np.testing.assert_array_equal(words, pair[choice]["words"])
        tests = {}
        for group, ids in groups.items():
            tests[group] = {}
            for m, indices in ids.items():
                x = np.stack([r[m][:48, indices] for r in (y, *pair)])
                tests[group][m] = {
                    f"{s}-{t}": blind.window(x, s, t, choice) for s, t in WINDOWS
                }
                if group == "home":
                    local[f"{tag}_{m}"] = x
        out["tests"][tag] = dict(move=choice, groups=tests)
    if out["tests"]["0"]["move"] == out["tests"]["1"]["move"]:
        raise ValueError("missed comparison")
    np.savez_compressed(HERE / f"{key}.npz", **local)
    print(key, a, b, out["tests"]["0"]["move"], flush=True)
    return key, out


def run(base, root):
    meta = json.loads((root / "manifest.json").read_bytes())
    if listen.booking.digest(HERE / "PLAN.md") != meta["plan"]:
        raise ValueError("changed plan")
    jobs = [(k, meta["arms"], meta["picks"][k], base, root) for k in larger.KEYS]
    with ProcessPoolExecutor(max_workers=2) as pool:
        return dict(pool.map(score, jobs))


if __name__ == "__main__":
    result = run(*map(Path, sys.argv[1:]))
    (HERE / "scores.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
