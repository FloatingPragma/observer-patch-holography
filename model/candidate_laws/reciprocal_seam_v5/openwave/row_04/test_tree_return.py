"""Two-home calibration, two-list prediction and late verification on complete trees."""

import json
from hashlib import sha256
from itertools import combinations_with_replacement
from math import log, pi

import numpy as np
from flint import acb, arb, ctx
from scipy.linalg import expm

from ... import dynamics
from . import tree_return as tr
from .test_field_release import _sectors, _sweeps


def test_two_local_calibrations_and_holdouts():
    data = json.loads(tr.FILE.read_text())
    check = tr.replay()
    for bank, reference in zip(check["entries"], data["entries"], strict=True):
        for key in ("second", "at_22"):
            np.testing.assert_allclose(bank.pop(key), reference[key], atol=1, rtol=0)
            bank[key] = reference[key]
        for computed, saved in zip(bank["windows"], reference["windows"], strict=True):
            assert computed[0] == saved[0]
            np.testing.assert_allclose(computed[1:], saved[1:], atol=1, rtol=0)
        bank["windows"] = reference["windows"]
    assert check == data
    assert (
        sha256(tr.field_forecast.OUT.read_bytes()).hexdigest()
        == "81358035c49b238008f462a2e4373bdc546827566edeef21125f9b42405fc947"
    )
    assert data["references"] == [[1510291373, 1510291365], [1510635666, 1510630497]]
    assert log(2 * 17 / 0.0009) / (2 * data["trials"]) < 0.0045**2
    assert log(2 * 4 / 0.0001) / (2 * 2**48) < (1.75e-7 - 1e-10) ** 2
    # The price range is at most 2 q² on these paths. Removing its midpoint
    # from each layer is a common phase on both orders.
    for case in tr.field_release.cases():
        h, _, layers = tr.field_release.layout(case)
        assert len(layers) <= 3
        origin = {h}
        for _ in range(2):
            origin |= {
                j + k - i
                for row in layers
                for j, k in row
                for i in origin
                if i in (j, k)
            }
        assert len(origin) == len(case["keys"])
    assert 4 * 3 * (2 * 2.66e-7 + 16 * 7.01e-7) < 0.00015
    rows = data["entries"]
    errors = np.array(
        [
            np.abs(np.array(r["second"]) / tr.UNIT - n / data["trials"])
            for r in rows
            for n in r["counts"]
        ]
    )
    assert errors.shape == (17, 5)
    assert errors[:, 0].max() < 0.001765
    assert (errors > 0.0047).sum(axis=0).tolist() == [0, 17, 17, 9, 15]
    assert errors[:, 1].min() > 0.201 and errors[:, 2].min() > 0.044
    assert np.min(errors[errors[:, 3] > 0.0047, 3]) > 0.016
    # The sign is exactly ambiguous on the (2,2) profile.
    assert rows[2]["second"][0] == rows[2]["second"][4]


def test_clock_of_a_waiting_link():
    """Invert the q=4 second returns with a free per-wait price multiplier."""
    data = json.loads(tr.FILE.read_text())
    rows = [x for x in data["entries"] if x["thirds"] == 4]
    assert len(rows) == 3
    assert all(x["degrees"] == [1, 1] and x["layers"] == 2 for x in rows)
    hits = [n for row in rows for n in row["counts"]]
    assert len(hits) == 6 and sum(hits) == 377361
    total = 6 * data["trials"]
    assert log(2 / 0.0009) / (2 * total) < 0.0016**2
    with ctx.workprec(192):
        mean = arb(sum(hits)) / total
        for sign in (-1, 1):
            g = arb(0.785398182, 2.67e-7)
            d = sign * 8 * arb(0.009259188, 7.02e-7)
            r = (g**2 + d**2).sqrt()
            f = acb(0, -g - d).exp()
            a = f * acb(r.cos(), d * r.sin() / r)
            b = f * acb(0, g * r.sin() / r)
            stay, leave = a**4, 2 * b * b * a
            kept = []
            for j in range(2000):
                scale = arb((j + 0.5) / 1000, 0.000501)
                rate = abs(stay + leave * acb(0, -2 * d * scale).exp()) ** 2
                if not abs(rate - mean) > arb(".0016"):
                    kept.append(j)
            if sign < 0:
                assert not kept
            else:
                assert 999 in kept and 1000 in kept
                assert min(kept) >= 904 and max(kept) <= 1060


def truth(sector, h, active_only):
    """Direct v5 calculation. On the competing rule suppress every idle electric term."""
    u = np.eye(len(sector.words), dtype=complex)
    for layer in sector.layers:
        block = sector._generator(layer)
        if active_only:
            flux = np.array(sector.fluxes, dtype=float)[:, list(layer)]
            block += np.diag(np.sum(flux**2, axis=1) / 108 - sector.electric)
        u = expm(-1j * block) @ u
    paths = u[h, :] * u[:, h]
    # |h> and |away> are distinguished by a single unread answer.
    return [
        abs(paths.sum()) ** 2,
        abs(paths[h]) ** 2 + abs(np.delete(paths, h).sum()) ** 2,
        np.sum(abs(paths) ** 2),
    ]


def test_each_native_sector_with_a_waiting_control():
    tested = 0
    for case in tr.field_release.cases():
        args = (*tr.local(case), pi / 4, 1 / 108)
        for sector, _ in _sectors(case):
            tested += 1
            np.testing.assert_allclose(
                tr.returns(*args), truth(sector, 0, False), atol=2e-14, rtol=0
            )
            assert (
                abs(tr.returns(*args, scale=0)[0] - truth(sector, 0, True)[0]) < 2e-14
            )
    assert tested == 32


def test_local_formula_beyond_paths():
    # Every allowed multiset of neighbouring degrees.
    for m in (1, 2, 3):
        for ds in combinations_with_replacement((1, 2, 3), m):
            edges = [(0, k + 1) for k in range(m)]
            child = m + 1
            for k, d in enumerate(ds, 1):
                for _ in range(d - 1):
                    edges.append((k, child))
                    child += 1
            for order in (edges, edges[::-1], edges[1::2] + edges[::2]):
                for tag, bg in ((1, 4), (5, 4), (1, 5)):
                    labels = {i: bg for i in range(child)}
                    labels[0] = tag
                    sector = dynamics.Sector(order, labels, [0] * len(order))
                    q = abs(dynamics.Q[tag] - dynamics.Q[bg])
                    result = tr.returns(ds, len(sector.layers), q, pi / 4, 1 / 108)
                    np.testing.assert_allclose(
                        result, truth(sector, 0, False), atol=2e-14, rtol=0
                    )


def test_interrupted_control_and_actual_late_stops():
    data = json.loads(tr.FILE.read_text())
    with ctx.workprec(192):
        for q in (1, 3, 4):
            g, d = arb.pi() / 4, arb(q * q) / 216
            r = (g**2 + d**2).sqrt()
            assert abs((g * r.sin() / r) ** 2 - arb(1) / 2) < arb("0.001")
        for case, line in zip(tr.field_release.cases(), data["entries"], strict=True):
            h, k, layers = tr.field_release.layout(case)
            u, _ = _sweeps(case)
            away = {k}
            for _ in case["keys"]:
                for row in layers:
                    for i, j in row:
                        if h not in (i, j) and (i in away or j in away):
                            away.update([i, j])
            # Cutting the first launch edge splits the unique first-list routes.
            for n, f, c in [[22, *line["at_22"]], *line["windows"]]:
                v = u ** (n - 1)
                paths = [v[h, i] * u[i, h] for i in range(u.ncols())]
                x = sum(z for i, z in enumerate(paths) if i in away)
                y = sum(z for i, z in enumerate(paths) if i not in away)
                free, control = abs(x + y) ** 2, abs(x) ** 2 + abs(y) ** 2
                assert abs(free * tr.UNIT - f) < arb("0.5001")
                assert abs(control * tr.UNIT - c) < arb("0.5001")
                assert control < arb(".501")
                if n == 22:
                    assert free - control > arb(".1719")
                else:
                    assert free > arb(".654481") and free - control > arb(".153")
            for (n, _, _), start in zip(line["windows"], tr.AFTER, strict=True):
                assert start <= n <= start + 15
