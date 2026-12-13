"""Check arbitrary local gains on the restored exterior and varying detector phase."""

from fractions import Fraction as Q
import json
from math import asin, sqrt

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.transfer.support.leak import (
    halo,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.transfer.gain.interval import (
    read as r,
)


def receipt():
    return json.loads((r.HERE / "readings.json").read_text())


def test_signed_paths_on_extended_chart():
    g = json.loads(halo.PARENT.read_text())
    h = json.loads(halo.HALO.read_text())
    edges, _, F, A, _ = r.gain.support.esc.topology(
        {k: g[k] + h[k] for k in ("faces", "missing")}
    )
    ports = r.wiring(edges, F, A)
    assert F.cols > 61
    # Inhomogeneous electric and magnetic actions with unknown incident fields.
    a = [Q(1, 3) + Q((7 * i) % 23, 1000) for i in range(F.rows)]
    b = [Q(1, 3) - Q((11 * i) % 17, 1000) for i in range(F.cols)]
    voltage = [Q(i % 5 - 2, 5) for i in range(F.rows)]
    flux = [Q(i % 7 - 3, 4) for i in range(F.cols)]
    arm = receipt()["results"][1]
    banks = {}
    for p, (i, s) in ports.items():
        banks[p] = []
        for n, f in enumerate([r.DIRECT[p]] + ([r.CROSS[p]] if p in r.CROSS else [])):
            pair = []
            for sign in (+1, -1):
                u = [v + sign * F[j, f] for j, v in enumerate(voltage)]
                z = u[i]
                if n:
                    for k in range(F.cols):
                        if F[i, k]:
                            phi = flux[k] - sum(
                                F[j, k] * a[j] * v for j, v in enumerate(u)
                            )
                            z += F[i, k] * b[k] * phi / A[k, k]
                # Include a different phase origin and asymmetric blank on each bank.
                pair.append(
                    r.gain.bank(
                        sum(
                            w
                            * r.gain.phasor(
                                s * z + delta,
                                arm["q"][p],
                                0,
                                a[i] / 36,
                                0,
                                offset=2.93 + n,
                            )
                            for delta, w in ((-1, 0.2), (2, 0.8))
                        )
                    )
                )
            banks[p].append(pair)
    actual = r.read(banks, arm["q"], receipt()["orientation"])
    assert abs(actual["a_S"] - a[ports["S"][0]]) < 1e-6
    assert abs(actual["b_27"] - b[27]) < 1e-6
    assert abs(actual["b_58"] - b[58]) < 1e-6
    assert abs(actual["path57"] - a[edges.index((918, 919))] * b[57]) < 1e-6


def test_controls_and_counterfeit():
    assert r.run() == receipt()
    high = receipt()["results"][1]["cases"]
    # A direct electric comparison cannot distinguish these three alterations.
    for p in r.PORT:
        assert (
            high["both"]["banks"][p][0]
            == high["electric"]["banks"][p][0]
            == high["reciprocal"]["banks"][p][0]
        )
        if p != "R":
            assert high["face57"]["banks"][p] == high["registered"]["banks"][p]
    for name, factor in (
        ("registered", 1),
        ("reciprocal", 1),
        ("electric", r.C),
        ("both", r.C**2),
    ):
        y = high[name]["recovered"]["cross"]
        assert abs(y["L"] - factor / 9) < 2e-8
        assert abs(y["P"] + factor / 9) < 2e-8
    assert abs(high["face57"]["recovered"]["side_over_main"] - (1 - r.C / 2)) < 1e-6
    for e, m, side in r.CASES.values():
        a, b = Q(e, 3), Q(m, 3)
        h = r.C / 3
        assert (h * (e / r.C), h * (m / r.C), h * (m / r.C) * side) == (a, b, b * side)


def test_error_budget():
    phase = 2 * asin(2 * sqrt(2) * 1e-7 / 0.8)
    cross = (1 + 0.112) * phase / (1 / 9 - phase)
    assert cross < 7.1e-6
    assert 1.5 * cross / (1 / 9 - cross) < 1e-4 < (r.C - 1) / 4
    assert 2 * cross < (r.C - 1) / 9
