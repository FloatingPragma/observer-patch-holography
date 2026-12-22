"""Attach outcomes to the previously frozen forecasts, keeping the starts separate."""

import json
from decimal import Decimal, localcontext
from math import fsum, log
import numpy as np

from .. import confirm
from ..passage import read
from ..radial import project
from ..shell import depth
from . import archive, blind, orbit


def ratio(a, b, y):
    x, z = (a, b) if y == 1 else (1 - a, 1 - b)
    if x <= read.PAD:
        raise ValueError("unresolved numerator")
    return log((x - read.PAD) / (z + read.PAD))


def summary(rows):
    if not rows:
        return dict(n=0)
    plus = sum(r["sign"] == 1 for r in rows)
    with localcontext() as ctx:
        ctx.prec = 50
        count = confirm.count_test([Decimal.from_float(r["unit"]) for r in rows], plus)
    return dict(
        n=len(rows),
        plus=plus,
        expected=fsum(r["unit"] for r in rows),
        count_tail=[count["low"], count["high"]],
        flag=count["high"] < 0.005,
        positions=sum(r["positions"] for r in rows),
        fixed={k: fsum(r["fixed"][k] for r in rows) for k in rows[0]["fixed"]},
        robust={k: fsum(r["robust"][k] for r in rows) for k in orbit.RIVALS},
        power={k: fsum(r["rivals"][k]["mean_log"] for r in rows) for k in orbit.RIVALS},
    )


def attach(entry, y):
    if abs(y) != 1:
        raise ValueError("not a measured sign")
    fixed = {
        k: ratio(entry[a], entry[b], y)
        for k, a, b in [
            ("total", "meter", "shell"),
            ("shell", "shell", "meter"),
            ("unit_total", "unit", "unit_shell"),
            ("unit_shell", "unit_shell", "unit"),
        ]
    }
    for name in orbit.RIVALS:
        fixed[name] = ratio(entry["unit"], entry["rivals"][name]["fixed"], y)
    return dict(**entry, sign=y, robust=orbit.realised(entry, y), fixed=fixed)


def panel(data):
    groups = {}
    all_hands = []
    frames = None
    for name, p in data["starts"].items():
        info, tape = archive.inputs(name)
        paths = read.select(info, tape["lab"])
        if frames is None:
            frames = project.frame(info)
            layout = (info["faces"], info["neighbors"])
        if layout != (info["faces"], info["neighbors"]):
            raise ValueError("different mesh")
        h, _ = depth.predict(info, tape, paths, frames)
        z = h.weight * h.gain[:, None]
        predicted = h.positive(
            np.column_stack([z.sum(1), z @ depth.transfer(h.nu, blind.RADIUS)])
        )
        np.testing.assert_allclose(
            predicted, [[r["meter"], r["shell"]] for r in p["rows"]], atol=1e-9, rtol=0
        )
        all_hands.append(h)
        signs = archive.answers(name)
        selected = []
        for r, path in zip(p["rows"], paths, strict=True):
            if any(r[k] != path[k] for k in ("t", "j", "origin", "ambiguous", "q")):
                raise ValueError("different releases")
            selected.append(attach(r, int(signs[r["t"] - 1, r["j"]])))
        groups[name] = selected
    combined = depth.Hand(
        *(
            np.concatenate([getattr(h, n) for h in all_hands])
            for n in ("base", "interference", "weight", "gain")
        ),
        frames[6],
    )
    rows = [r for v in groups.values() for r in v]
    y = [r["sign"] for r in rows]
    test = depth.Comparison(combined, y)
    main = summary(rows)
    np.testing.assert_allclose(
        test.score([blind.RADIUS]), [main["fixed"]["total"]], atol=1e-8, rtol=0
    )
    checks = {k: main["fixed"][k] > log(400.0) for k in ("total", "shell")}
    checks.update({k: main["robust"][k] > log(600.0) for k in orbit.RIVALS})
    return dict(
        primary=main,
        above=checks,
        unambiguous=summary([r for r in rows if not r["ambiguous"]]),
        calibrated=test.enclose(),
        unit=depth.Comparison(combined, y, True).enclose(),
        starts={k: summary(v) for k, v in groups.items()},
        actual={
            k: [
                {a: r[a] for a in ("origin", "t", "j", "sign", "fixed", "robust")}
                for r in v
            ]
            for k, v in groups.items()
        },
    )


def report():
    path = archive.HERE / "calibration.json"
    data = json.loads(path.read_bytes())
    if (
        data["view"] != archive.digest(archive.ROOT / "hashes.json")
        or data["plan"] != archive.digest(archive.HERE / "PLAN.md")
        or data["radius"] != blind.RADIUS
        or [name for item in data["panels"].values() for name in item["starts"]]
        != list(archive.cases())
    ):
        raise ValueError("booking")
    return dict(
        calibration=archive.digest(path),
        panels={k: panel(v) for k, v in data["panels"].items()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
