"""Four endpoint closure and a two-loop pilot invisible to the material encounter."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from ..material.launch import read as marker

r = marker.r
HERE = Path(__file__).resolve().parent


def local(p, case, field):
    values = []
    for contact in case["contacts"]:
        (i,) = [i for i, t in enumerate(p["taps"]) if t[:6] == contact]
        sign = 1 if contact[0] == case["owners"][0] else -1
        values.append(sign * field[i])
    return values


def direct(pilot, tap):
    a = [Q(x) for x in tap["direct"]]
    b = [Q(x) for x in tap["unit_return"]]
    return [pilot[0] * x - 12 * pilot[1] * y for x, y in zip(a, b, strict=True)]


def run(full=False):
    known = marker.run(full)
    assert r.m.matches(marker.HERE / "readings.json", known)
    launch = json.loads((marker.flight.HERE / "readings.json").read_bytes())["cases"][1]
    _, p, C, f, g, listeners, arms = list(r.panels())[1]
    assert [p["ids"][k] for k in (f, g)] == [77461, 77347]
    pilots = [(1, 0), (0, 1), (4, -3), (4, 3)]
    trains = [
        [m * x + n * y for x, y in zip(*arms[1:], strict=True)] for m, n in pilots
    ]
    steps = [r.send.step(p, x) for x in trains]
    if full:
        r.collider([dict(**p, arms=trains)])
    occupied = {
        v for station in launch["stars"] for v in station["rim"] + station["neighbours"]
    }
    output = []
    for case in known["cases"]:
        assert occupied.isdisjoint(case["owners"])
        blocked = occupied | set(
            case["owners"] + known["partners"] + list(known["colours"])
        )
        assert launch["rays"][0]["owner"] == listeners[0]
        assert all(
            tap["owner"] == listener
            for tap, listener in zip(case["taps"], listeners, strict=True)
        )
        readings = []
        for idx, (mode, train, step) in enumerate(
            zip(pilots, trains, steps, strict=True)
        ):
            m, n = mode
            cost = Q(sum(z * z for z in train), 36)
            assert cost == Q(3, 2) * (m * m + n * n)
            assert not any(local(p, case, train))
            x, y, z = local(p, case, step)
            assert x == -y == Q(3 * m + 4 * n, 57) and z == 0
            assert (x == 0) == (idx == 2)
            rays = []
            for tap in case["taps"]:
                a = direct(mode, tap)
                assert sum(a) == 0 and any(a)
                assert all(
                    not set(contact[:4:3]) & blocked for contact in tap["contacts"]
                )
                assert not any(
                    local(
                        p, dict(contacts=tap["contacts"], owners=[tap["owner"]]), train
                    )
                )
                assert a == local(
                    p, dict(contacts=tap["contacts"], owners=[tap["owner"]]), step
                )
                rays.append(list(map(str, a)))
            readings.append(
                dict(trips=mode, work=str(cost), X=str(x), A=rays[0], B=rays[1])
            )
        # Normalize first changed inbound contacts by their own direct coefficient.
        factors = []
        for rec in readings[:2]:
            coeff = []
            for t, i, k in zip(case["taps"], (1, 0), ("A", "B"), strict=True):
                coeff.append(Q(t["unit_return"][i]) / Q(rec[k][i]))
            factors.append(coeff)
        assert factors == [[Q(2, 39), -Q(1, 9)], [-Q(1, 12)] * 2]
        d = factors[0][0] - factors[0][1]
        assert d == Q(19, 117)
        intervals = {}
        for trial in ("ordinary", "alias"):
            j = marker.iv.mpf(case[trial]["pilot_write"])
            effect = j * marker.real(d)
            assert effect > 0 or effect < 0
            intervals[trial] = dict(
                marker_write=marker.span(j),
                scalar=marker.span(effect),
                imaginary=marker.span(-j * marker.real(Q(38, 849)) * marker.iv.sqrt(3)),
            )
        output.append(
            dict(
                centre=case["owners"][0],
                trains=readings,
                factors=[[str(x) for x in t] for t in factors],
                closure=intervals,
            )
        )
    return dict(
        release=known["release"],
        run=known["run"],
        manifest_sha256=known["manifest_sha256"],
        marker_sha256=sha256((marker.HERE / "readings.json").read_bytes()).hexdigest(),
        engine_sha256=json.loads((marker.flight.HERE / "readings.json").read_bytes())[
            "engine_sha256"
        ],
        listeners=listeners,
        cases=output,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    result = run(args.full)
    if args.verify:
        assert r.m.matches(HERE / "readings.json", result)
        print("Verified four paths, both apertures and the equal-work null.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
