"""Independent native check of the outgoing amplitudes and two equal-price launches."""

import json

from flint import acb, arb, ctx
import numpy as np
from scipy.linalg import expm

from ...dynamics import CHARGE_THIRDS, Sector
from . import core_flight as m


def test_small_native_contraction_and_no_field(tmp_path):
    holders, t, _ = m.flight.work_order.chart()
    names = holders[218:225]
    edges = list(zip(names[:-1], names[1:], strict=True))
    tr = Sector(
        edges,
        dict(zip(names, [0, 0, 1, 5, 2, 0, 0], strict=True)),
        [-3, -3, -2, -5, -4, -4],
    )
    words = np.array([[w[tr.owners.index(a)] for a in names] for w in tr.words])
    pos = np.array([np.flatnonzero(row) for row in words])
    inside = (pos[:, 0] > 0) & (pos[:, 2] < 6)
    tight = np.max(np.diff(pos), axis=1) < 2
    v = np.zeros((len(words), 2), complex)
    v[0] = [1, 1]
    v[np.all(words == [0, 0, 2, 5, 1, 0, 0], axis=1)] = [1, -1]
    v /= np.sqrt(2)
    original = v.copy()
    gates = [
        expm(-1j * tr._generator(np.flatnonzero(t[218:224] == k))) for k in range(7)
    ]
    record = []
    for j in range(42):
        v = gates[j % 7] @ v
        original = gates[j % 7] @ original
        record.append(
            [
                np.sum(abs(v[~inside]) ** 2, axis=0),
                np.sum(abs(v[inside & tight]) ** 2, axis=0),
            ]
        )
        v[~inside] = 0
    loss = np.array(record)[:, 0]
    # The true outside rate differs from the accumulated discarded norm squared.
    assert (
        np.max(abs(loss.sum(axis=0) - np.sum(abs(original[~inside]) ** 2, axis=0)))
        > 0.01
    )
    assert np.all(
        np.linalg.norm(original - v, axis=0) <= np.sqrt(loss).sum(axis=0) + 1e-12
    )
    exe = m.compile_exe(tmp_path)
    for col, sign in enumerate((1, -1)):
        data = m.run(exe, 2, len(record), sign, gap=2)
        np.testing.assert_allclose(
            data, np.array(record)[:, :, col], rtol=0, atol=1e-12
        )
        # At 98 the launch support cannot reach either omitted rim.
        check = m.run(exe, 30, 98, sign, electric=False)
        assert check[:, 0].sum() == 0 and 1 - check[-1, 1] > 0.3816


def test_prices_and_roundoff():
    _, times, _ = m.flight.work_order.chart()
    assert np.flatnonzero(times == 6).tolist() == [45]
    # On either launch the right-going field is -4 at 434 iff all are left.
    # On the left rim -3 means an empty prefix. Test all charge orders.
    assert times[156] != times[285]
    for mask in range(8):
        q = sum(c for i, c in enumerate((1, -3, 1)) if (mask >> i) & 1)
        assert (q == -1) == (mask == 7)
        assert (q == 0) == (mask == 0)
    for sites in ((220, 221, 222), (346, 347, 446)):
        charges = dict(zip(sites, (CHARGE_THIRDS[k] for k in (1, 5, 2)), strict=True))
        field = -3 + np.cumsum([charges.get(k, 0) for k in range(4, 449)])
        assert field @ field == 5605 and not set(sites) & {45, 46}
    with ctx.workdps(50):
        g = arb.pi() / 4
        for k in range(-40, 41):
            d = arb(k) / 216
            h = (g * g + d * d).sqrt()
            u = acb(h.cos(), d * h.sin() / h)
            t = acb(0, g * h.sin() / h)
            a, b = acb(0, -g - d).exp(), acb(0, -g + d).exp()
            for z, approx in zip(
                (a * u, a * t, b * t, b * u.conjugate()),
                m.flight.rotations(k),
                strict=True,
            ):
                assert abs(z - acb(complex(approx))) < 1e-13
        for k in range(-3100, 3101):
            assert (
                abs(acb(0, -arb(k) / 108).exp() - acb(complex(np.exp(-1j * k / 108))))
                < 1e-13
            )


def test_full_flight():
    saved = json.loads(m.OUT.read_bytes())
    data = m.read()
    for key in ("manifest", "holders", "writes", "radius"):
        assert saved[key] == data[key]
    for arm, values in data["trillionths"].items():
        for key, v in values.items():
            assert abs(v - saved["trillionths"][arm][key]) <= 100
        if arm == "separated":
            assert values["gap50_lower"] > 999_950_000_000
            assert values["far435_lower"] > 996_000_000_000
        else:
            assert values["gap_upper"] < 16_000_000_000
            assert values["outside_upper"] < 10000
            assert values["mean_preoutside_upper"] < 800
