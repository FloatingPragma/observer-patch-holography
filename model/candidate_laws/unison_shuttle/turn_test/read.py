"""Compare two central-drift predictions and a bound allowing arbitrary phases."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.special import rel_entr

from .. import records
from .predict import forecast

HERE = Path(__file__).parent
ROOT = HERE.parent / "twins" / "sample"
PIN = "997c9651a9c9662f3ee743e649382082b585eb15cc8e807ad4709bafad08b0b3"
WIDTH = 22
NAMES = ("matched", "constrained", "arbitrary")
LIMIT = float(np.log(3 * 33 / 0.01))


def compare(p, observed):
    if not np.all((p > 0) & (p < 1)):
        raise ValueError("non-interior forecast")
    loss = -np.log(np.where(observed[:, None] > 0, p, 1 - p)).sum(0)
    exact = p[:, 0]
    predicted = -(exact * np.log(exact) + (1 - exact) * np.log1p(-exact)).sum()
    sd = np.sqrt(np.sum(exact * (1 - exact) * np.log(exact / (1 - exact)) ** 2))
    result = dict(
        signs=len(p),
        loss=float(loss[0]),
        mean=float(predicted),
        sd=float(sd),
        standardized=float((loss[0] - predicted) / sd) if sd else None,
    )
    for j, key in enumerate(NAMES, 1):
        q = p[:, j]
        result[key] = dict(
            separated=int(np.sum(abs(exact - q) > 1e-10)),
            advantage=float(loss[j] - loss[0]),
            expected=float(np.sum(rel_entr(exact, q) + rel_entr(1 - exact, 1 - q))),
        )
    return result


def maximum(r):
    return float(np.max(abs(r), initial=0))


def audit(args):
    key, pin, seals = args
    info, tape, signs, receipts = records.receive(ROOT, key, pin)
    if seals != receipts or [s["receiver"] for s in receipts] != [0, 79]:
        raise ValueError("wrong delivery")
    width = min(WIDTH, info["passes"])
    d = tape["lo"] - tape["hi"]
    shifted = d.copy()
    shifted[0] = np.nextafter(d[0], np.copysign(np.inf, d[0]))
    checks = []
    for delta, native in ((d, True), (d, False), (shifted, False)):
        values, mask, moved = forecast(info, tape["lab"], delta, native)
        if checks:
            np.testing.assert_array_equal(checks[0][1], mask)
        checks.append((values, mask, moved))
    # The hand outcomes are used only here, after all forecasts are fixed.
    values, mask, moved = checks[0]
    np.testing.assert_array_equal(mask, abs(signs))
    writes = np.where(mask)[0] + 1
    use = (writes > 1) & (writes <= width)
    no_move = (~moved) | (writes == 1)
    alias = maximum(values[:, 0] - values[:, 4])
    unchanged = maximum(values[no_move, 1:4] - values[no_move, :1])
    if max(alias, unchanged) > 1.0e-9:
        raise ArithmeticError("structural control failed")
    score = compare(values[use, :4], signs[mask][use])
    controls = []
    for v, _, _ in checks[1:]:
        trial = compare(v[use, :4], signs[mask][use])
        delta = np.max(abs(values[:, :4] - v[:, :4]), axis=1)
        unstable = writes[delta > 1.0e-5]
        jump = max(abs(score[k]["advantage"] - trial[k]["advantage"]) for k in NAMES)
        flip = any(
            (score[k]["advantage"] >= LIMIT) != (trial[k]["advantage"] >= LIMIT)
            for k in NAMES
        )
        controls.append(
            dict(
                prefix=maximum(delta[writes <= width]),
                whole=maximum(delta),
                first=int(unstable.min()) if len(unstable) else None,
                log_change=jump,
                changed=flip,
                ratios=[trial[k]["advantage"] for k in NAMES],
            )
        )
    return key, dict(
        writes=info["passes"],
        prefix=width,
        initial=int((writes == 1).sum()),
        moved=int(moved[use].sum()),
        alias=alias,
        unmoved=unchanged,
        checked=controls[0],
        shifted=controls[1],
        **score,
    )


def summary(data):
    if set(k.split("/")[2] for k in data) != {"a", "b"} or len(data) != 32:
        raise ValueError("incomplete arms")
    rows = list(data.values())
    controls = [row[q] for row in rows for q in ("checked", "shifted")]
    pooled = {}
    for j, k in enumerate(NAMES):
        score = sum(r[k]["advantage"] for r in rows) / 2
        trial = [
            sum(r[q]["ratios"][j] for r in rows) / 2 for q in ("checked", "shifted")
        ]
        pooled[k] = dict(
            advantage=score,
            expected=sum(r[k]["expected"] for r in rows) / 2,
            individual=sum(r[k]["advantage"] >= LIMIT for r in rows),
            minimum=min(r[k]["advantage"] for r in rows),
            separated=sum(r[k]["separated"] for r in rows),
            pooled_change=maximum(np.array(trial) - score),
        )
    flag = any(
        x["prefix"] > 1e-5 or x["log_change"] > 0.01 or x["changed"] for x in controls
    )
    for j, k in enumerate(NAMES):
        r = pooled[k]
        flag |= (
            r["pooled_change"] > 0.01
            or abs(r["advantage"] - LIMIT) <= r["pooled_change"]
        )
    return dict(
        pooled=pooled,
        flagged=flag,
        signs=sum(r["signs"] for r in rows),
        moved=sum(r["moved"] for r in rows),
        alias=max(r["alias"] for r in rows),
        unmoved=max(r["unmoved"] for r in rows),
        loss_z=max(abs(r["standardized"] or 0.0) for r in rows),
        first_unstable=min((r["first"] for r in controls if r["first"]), default=None),
        unstable=sum(
            any(r[q]["first"] is not None for q in ("checked", "shifted")) for r in rows
        ),
        prefix_shift=max(r["prefix"] for r in controls),
        log_shift=max(r["log_change"] for r in controls),
    )


def run():
    pin = records.booking.digest(ROOT / "manifest.json")
    if pin != PIN:
        raise ValueError("different starts")
    cases = json.loads((ROOT / "manifest.json").read_text())["cases"]
    seals = json.loads((ROOT / "receipts.json").read_text())
    with ProcessPoolExecutor(max_workers=3) as pool:
        data = dict(pool.map(audit, ((k, p, seals[k]) for k, p in cases.items())))
    return dict(
        manifest=pin, width=WIDTH, limit=LIMIT, cases=data, summary=summary(data)
    )


if __name__ == "__main__":
    output = run()
    (HERE / "signs.json").write_text(
        json.dumps(output, indent=1, allow_nan=False) + "\n"
    )
    print(json.dumps(output["summary"], indent=1))
