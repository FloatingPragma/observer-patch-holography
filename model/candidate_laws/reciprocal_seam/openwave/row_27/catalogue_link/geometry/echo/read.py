"""Calibrate the incident electric differences on the first two paired counts."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import subprocess

from model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.echo.direction import (
    read as direction,
)

from .. import read as paths

HERE = Path(__file__).resolve().parent
step = direction.echo.step
marker = paths.marker


def decode(a, b, c):
    """a=23, b=37, c=A slot zero, all in the stored direction at two."""
    w = Q(81, 20) * (b - a)
    x = b + w / 1539
    m = -6 * c
    n = (57 * x - 3 * m) / 4
    return w, x, m, n


def receive(p, stars, arms, w, m, n):
    e = [w * int(i == 6) for i in range(len(p["taps"]))]
    opening, flux = step(p, e, [Q()] * len(p["ids"]))
    pilot = [m * i + n * j for i, j in zip(*arms[1:], strict=True)]
    fired = [u + v for u, v in zip(opening, pilot, strict=True)]
    assert fired[23] == opening[23] and fired[37] == opening[37] == 0
    final, _ = step(p, fired, flux)
    a, b = final[23], final[37]
    assert a == Q(3 * m + 4 * n, 57) - 127 * w / 513
    assert b == Q(3 * m + 4 * n, 57) - w / 1539
    for star in stars:
        assert paths.local(p, star, fired) == [0, 0, 0]
        assert paths.local(p, star, final) == [b, -b, 0]
    A, B = [
        paths.local(p, dict(contacts=t["contacts"], owners=[t["owner"]]), final)
        for t in stars[0]["taps"]
    ]
    c = A[0]
    result = decode(a, b, c)
    assert result == (w, Q(3 * m + 4 * n, 57), m, n)
    assert opening[23] == 9 * (a - b) / 20 == -w / 9
    assert A == [c, -c - b, b] and B == [-b, c + b, -c]
    return dict(
        write=str(w),
        trips=[m, n],
        at_two=list(map(str, [a, b, c])),
        decoded=list(map(str, result)),
        earlier_23=str(opening[23]),
        A=list(map(str, A)),
        B=list(map(str, B)),
    )


def run(full=False):
    old = direction.record(full)
    prior = paths.run(full)
    input1 = (direction.HERE / "record.json").read_bytes()
    input2 = (paths.HERE / "readings.json").read_bytes()
    assert old == json.loads(input1) and paths.r.m.matches(
        paths.HERE / "readings.json", prior
    )
    assert old["manifest_sha256"] == prior["manifest_sha256"] == paths.r.m.PIN
    p, _, _ = direction.prepare()
    _, chart, _, _, _, _, arms = list(paths.r.panels())[1]
    for key in ("left", "right", "corners", "ids", "taps"):
        assert p[key] == chart[key]
    trials = old["trials"]
    first, second = trials["sender"], trials["second"]
    assert first["launches"] == [6] and second["launches"] == [7]
    assert old["changes_at"] == [21, 23, 37]
    gain = Q(first["difference"][1]) / first["writes"][0]
    factor = Q(second["difference"][2]) / second["writes"][0]
    assert (gain, factor) == (-Q(1, 9), Q(1, 171))
    cases = json.loads((marker.HERE / "readings.json").read_bytes())["cases"]
    holders = [i for k in ("23", "37") for i in old["contacts"][k][:4:3]]
    hands = marker.flight.hands(holders, 77348)
    modes = [(0, 0)] + [tuple(t["trips"]) for t in prior["cases"][0]["trains"]]
    modes.extend([(-m, -n) for m, n in modes[1:]])
    rows = [
        receive(p, cases, arms, w, m, n) for w in [Q(), Q(3), Q(3, 2)] for m, n in modes
    ]
    if full:
        engine = paths.r.m.LDC / "sphere-field.js"
        assert sha256(engine.read_bytes()).hexdigest() == prior["engine_sha256"]
        request = dict(
            **p,
            arms=arms[1:],
            trials=[dict(write=row["write"], trips=row["trips"]) for row in rows],
        )
        actual = json.loads(
            subprocess.check_output(
                ["node", str(HERE / "flight.mjs"), str(engine)],
                input=json.dumps(request),
                text=True,
            )
        )
        for row, taps in zip(rows, actual, strict=True):
            assert list(map(Q, taps)) == list(
                map(Q, [row["earlier_23"], *row["at_two"]])
            )
    for row in rows:
        _, b, _ = map(Q, row["at_two"])
        w, x, _, _ = map(Q, row["decoded"])
        assert gain * w == Q(row["earlier_23"]) and b == factor * gain * w + x
    return dict(
        release=prior["release"],
        run=prior["run"],
        manifest_sha256=prior["manifest_sha256"],
        echo_direction_sha256=sha256(input1).hexdigest(),
        four_paths_sha256=sha256(input2).hexdigest(),
        gains=[str(gain), str(factor)],
        hands=hands,
        columns=["tap23", "tap37", "A0"],
        decode=["w", "x", "m", "n"],
        cases=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    data = run(args.full)
    if args.verify:
        assert data == json.loads((HERE / "readings.json").read_bytes())
        print("Verified the two counts, both stars and three-contact recovery.")
    else:
        print(json.dumps(data, allow_nan=False, indent=2))
