"""Infer one opening's radiation from three signed readings on its own contact."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import subprocess

from .. import measure as support
from ..branches import openings

HERE = Path(__file__).parent
OUT = HERE / "readings.json"
STEP = F(1, 3)


def calibration(kicks):
    """Return the recurrence coefficient and a held third-lag discrepancy."""
    k1, k2, k3 = map(F, kicks)
    if not k1:
        raise ValueError("No response")
    r = k2 / k1
    if abs(r) >= 2:
        raise ValueError("No stable oscillatory calibration")
    return r, k3 - r * k2 + k1


def decode(means, kicks):
    """Only one outward time series and the same contact's three lag responses."""
    r, error = calibration(kicks)
    if error:
        raise ValueError("More than one responding frequency or a changed response")
    p, q, t = map(F, means)
    base = (p + t - r * q) / (2 - r)
    x, y, z = p - base, q - base, t - base
    # R = [[0,-k1],[k1,0]]. Solve R a = [x,y] and pair with [y,z].
    k1 = F(kicks[0])
    action = -(y * y - x * z) / (2 * k1)
    return dict(stationary=str(base), action=str(action), radiation=str(action / STEP))


def run(collider=None):
    raw = support.OUT.read_bytes()
    record = json.loads(raw)
    source = record["source"]
    if collider is not None:
        assert support.archive(collider) == source
    a, b, h = openings.A, openings.B, openings.H
    codes = {(0, 0): 0, (1, 1): 1, (1, 0): 4, (1, -3): 5}
    start = {
        site: codes[tuple(source["load_and_thirds"][str(site)])]
        for site in sorted(set(sum(source["faces"], [])))
    }
    assert [start[s] for s in (a, b, h, openings.STORE)] == [5, 0, 4, 4]
    arms = []
    for x, upper in [(h, b), (b, h)]:
        labels = {**start, a: 6, openings.STORE: 0, x: 0, upper: 4}
        arms.append(dict(x=x, labels=labels))
    base, extra = [record["charts"][i] for i in (0, 3)]
    assert base["faces"] == source["faces"] == extra["faces"][:-1]
    assert extra["faces"][-1][1:3] == [1553752996, 1553752999]
    if collider is not None:
        rows = json.loads(
            subprocess.check_output(
                ["node", HERE / "acquire.mjs", collider],
                input=json.dumps(dict(A=a, arms=arms, charts=[base, extra])),
                text=True,
            )
        )
    else:
        rows = json.loads(OUT.read_text())["contacts"]
    results = []
    for arm, row in zip(arms, rows, strict=True):
        assert arm["x"] == row["x"] and set(row["traces"]) == {"0", "3"}
        kicks, control = row["kicks"]
        r, residual = calibration(control)
        assert residual
        stay, move = (row["traces"][d] for d in ("0", "3"))
        prior = F(stay[0])
        assert len(set(stay)) == 1 and F(move[0]) == prior + 3
        hit = decode(move, kicks)
        total = (F(move[0]) ** 2 - prior**2) / 36
        results.append(
            dict(
                vacant=arm["x"],
                recurrence=str(calibration(kicks)[0]),
                no_transfer=decode(stay, kicks),
                transfer=hit,
                field_change=str(total),
                stationary_change=str(total - F(hit["radiation"])),
                extra_recurrence=str(r),
                extra_lag_error=str(residual),
            )
        )
    return dict(
        release=record["release"],
        run=record["run"],
        lead=record["lead"],
        manifest_sha256=record["manifest_sha256"],
        receipts_sha256=sha256(raw).hexdigest(),
        scope="Fresh ordinary openings and separate phase kicks. Exact conditional means.",
        source=a,
        step=str(STEP),
        control_added_face=extra["faces"][-1],
        contacts=rows,
        results=results,
        rest_energy=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    data = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert OUT.read_text() == data
    else:
        OUT.write_text(data)
