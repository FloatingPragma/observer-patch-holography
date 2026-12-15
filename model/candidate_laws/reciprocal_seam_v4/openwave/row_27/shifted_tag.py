"""A travelling signed tag at the four-place colour release. Sharp handoffs."""

from cmath import exp
import json
from math import pi
from pathlib import Path

import sympy as sp

from . import angular_ports as ports
from . import face_scale as fs

OUT = Path(__file__).with_suffix(".json")
LOWERS = (1549354419, 1549354381, 1549354374)


def exterior():
    """A unit inward star per lower is curl-free on every face."""
    _, read = fs.ad.field()
    homes = fs.rc.registration()[0]
    seen = set(LOWERS) | {homes[-1]}
    stars = {}
    for lower, source in zip(LOWERS, homes[:-1], strict=True):
        rim = []
        for slot, (b, live) in read(lower).items():
            assert live and b not in seen
            assert read(b)[fs.fork.OTHER[slot]] == (lower, True)
            rim.append(b)
            seen.add(b)
        assert source in rim and len(rim) == 3
        stars[str(lower)] = sorted(rim)
    return stars


def pulse():
    """Exact free displacements on H0, H8 and R10 at the first three writes."""
    d, lap, contacts, k = ports.chart()
    step = 2 * sp.eye(d.rows) - d * lap / 3
    u = 216 * d * k["P8"]
    # Every neighbour of a face supporting u lies in the chart.
    deficit = lap * sp.ones(d.rows, 1)
    assert all(x == 0 or y == 0 for x, y in zip(u, deficit, strict=True))
    trim = d * sp.Matrix.hstack(k["P2"], k["J2"])
    correction = -(contacts.T * trim).inv() * contacts.T * step * u
    v = step * u + trim * correction
    assert contacts.T * sp.Matrix.hstack(u, v) == sp.zeros(2)
    assert all(x.is_integer for col in (u, v) for x in col)
    readers = sp.Matrix.hstack(-contacts[:, 0], contacts[:, 1], k["R10"])
    # The terminal charge addition has no first-write projection at R.
    assert k["R10"].T * d * contacts == sp.zeros(1, 2)
    return list(map(int, correction)), readers.T * sp.Matrix.hstack(u, v, step * v - u)


def moment(background, rates, shifts, frequency):
    """Bounded complex scores, retaining late or absent launch and every vacancy."""

    def read(sign):
        return sum(
            pv * pt * exp(1j * frequency * (float(b) + sign * float(shift)))
            for b, pv in zip(background, rates, strict=True)
            for shift, pt in shifts
        )

    off = read(0)
    return (read(1) / off + (read(-1) / off).conjugate()) / 2


def prompt(ratio):
    c = ratio - 1
    if c.real >= 0:
        raise ValueError("No resolved tag at this frequency")
    return -(abs(c) ** 2) / (2 * c.real)


def report():
    trim, taps = pulse()
    table = fs.channel()
    h8 = list(fs.traces(fs.faces()[2])[1][1, :])
    rows = {}
    for name, z in fs.rc.ARMS.items():
        rates = table @ (fs.doors.BLANK + z * fs.doors.SWITCH)
        rows[name] = {"vacancy_IGHV": rates.round(12).tolist()}
        for mode, on, late in (
            ("prompt", 1, 0),
            ("delay", 0.75, 0.25),
            ("loss", 0.75, 0),
        ):

            def shifts(i, j, on=on, late=late):
                return [(taps[i, j], on), (taps[i, j - 1], late), (0, 1 - on - late)]

            h = moment(h8, rates, shifts(1, 2), pi / 14)
            r = moment([0] * 4, rates, shifts(2, 1), -pi / 4)
            tail = moment([0] * 4, rates, shifts(2, 2), -pi / 4)
            raw = sum(
                pv * pt
                for b, pv in zip(h8, rates, strict=True)
                for shift, pt in shifts(1, 2)
                if b + shift > sp.Rational(27, 2)
            )
            rows[name][mode] = dict(
                H8_above_13_5=round(float(raw), 12),
                H8_prompt=round(float(prompt(h)), 12),
                R10_prompt=round(float(prompt(r)), 12),
                R10_third=[round(float(x), 12) for x in (tail.real, tail.imag)],
            )
    return dict(
        manifest_sha256=fs.fork.MANIFEST,
        stars=exterior(),
        P8_P2_J2=[216, *trim],
        shifts={
            k: list(map(str, v))
            for k, v in zip(("H0", "H8", "R10"), taps.tolist(), strict=True)
        },
        H8_off=list(map(str, h8)),
        sharp=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
