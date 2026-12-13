"""Envelope of the three-encounter contrast over all weak launches and ages."""

import argparse
import json
from pathlib import Path
from fractions import Fraction as Q
from mpmath import iv

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.restriction.weak import (
    read as weak,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates.contact import (
    read as contact,
)

HERE = Path(__file__).resolve().parent
a = contact.a


def enclose(value):
    # Round outward to six significant decimal digits and recheck.
    from math import floor, log10

    factor = 10 ** (max(0, 5 - floor(log10(float(value.a)))))
    lower = int(float(value.a) * factor) - 1
    upper = int(float(value.b) * factor) + 2
    assert a(Q(lower, factor)) < value < a(Q(upper, factor))
    return [lower / factor, upper / factor]


def loss(i, j, e):
    k = Q(9, 5) * (i * i + j * j + Q(4, 3) * i * j) / (2 * 54**2)
    return a(k) * (1 - iv.mpf([0, 1]) * a(e * k / 3))


def envelope(e):
    var = iv.mpf([3, 11])
    corr = iv.mpf([0.5, 1])
    one = iv.exp(-var / 5832)
    plus = iv.exp(-2 * var * (1 + corr) / 5832)
    minus = iv.exp(-2 * var * (1 - corr) / 5832)
    s = iv.sin(iv.pi / 12)
    u = s * iv.cos(iv.pi / 12) ** 2
    v = s**3
    k = a(contact.COMM)
    gain = (
        2
        * iv.sin(a(contact.P))
        * (
            iv.sin(k / 2)
            * (-u * u * plus * loss(1, 1, e) + u * v * minus * loss(-1, 1, e))
            + u * v * one * loss(0, 1, e) * iv.sin(k)
        )
    )
    return one * loss(1, 0, e) / 8, gain


def run(full=False):
    earlier = json.loads((contact.HERE / "readings.json").read_text())
    pulses = json.loads((weak.HERE / "readings.json").read_text())
    assert earlier["manifest_sha256"] == pulses["manifest_sha256"]
    if full:
        assert weak.run(True) == pulses
        assert contact.run(True) == earlier
    drop, gain = envelope(Q(1, 27))
    assert a(Q("5.26e-11")) < gain < a(Q("5.30e-11"))
    assert a(Q("3.85e-5")) < drop < a(Q("3.86e-5"))
    assert all(x["contrast_write"][1] < 722 * 4.52e-11 for x in earlier["ages"])
    cases = []
    for row in pulses["launches"]:
        if row["waits"] < 2:
            continue
        E = Q(row["energy"])
        for age in (0, 1, 2, 12):
            src = weak.signals(row["turns"], age)
            _, amount = contact.predicted(src)
            ratio = amount / a(E)
            assert a(Q("5.26e-11")) < ratio < a(Q("5.30e-11"))
        cases.append(
            dict(
                waits=row["waits"],
                energy=str(E),
                second_exchange_drop_ppt=enclose(drop * a(E) * 10**12),
                returned_component_atto=enclose(gain * a(E) * 10**18 / 171),
            )
        )
    return dict(
        release=earlier["release"],
        run=earlier["run"],
        manifest_sha256=earlier["manifest_sha256"],
        owners=[contact.s.PREFIX + i for i in contact.OBSERVERS],
        max_energy="1/27",
        exchange_drop_per_work_ppm=enclose(drop * 10**6),
        pilot_odd_write_per_work_ppt=enclose(gain * 10**12),
        intervals=cases,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    report = run(args.full)
    if args.verify:
        assert report == json.loads((HERE / "readings.json").read_text())
        print("Verified the age-independent response bounds on both receivers.")
    else:
        print(json.dumps(report, indent=2))
