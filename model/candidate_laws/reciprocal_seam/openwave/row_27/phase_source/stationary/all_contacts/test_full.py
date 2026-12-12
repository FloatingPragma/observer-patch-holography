"""Time and gain calibration and the independent odd-energy control."""

from itertools import permutations
import json
import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.all_contacts.measure import (
    HERE,
    readers,
    run,
)


def test_dictionary():
    z = run()
    assert json.loads((HERE / "readings.json").read_text()) == z
    for row in z["rows"]:
        for c in row["tests"]:
            for k in ("degrees", "delay"):
                a, b = c[k]["full"]
                r = c[k]["control_abs"]
                assert b < -r if k == "degrees" and row["sender"] == 429 else a > r
    launch = json.loads((HERE.parent / "readings.json").read_text())
    a, b, c, d = np.array(launch["rows"][0]["four_means"]).transpose(2, 0, 1)
    y = (a - b + c - d) / (4 * launch["scale"])
    rate, turn = readers(y, 21)
    for t in (1, -1):
        shape = 0.67 * y - t * np.gradient(y, axis=0)
        assert abs((rate * shape).sum() - t) < 1e-12
        assert abs((turn * shape).sum()) < 1e-10


def test_control_density():
    # The two pairs live in orthogonal charge sectors. The first
    # interchanges unlike charges and the second pair only colours.
    w = list(permutations([1, 2, 3, 5]))
    root = (1, 5, 2, 3)
    right = (1, 2, 5, 3)

    def swap(a, j):
        b = list(a)
        b[j], b[j + 1] = b[j + 1], b[j]
        return tuple(b)

    mask = [int(5 == t) for a in w for t in a]
    m = np.reshape(mask, (len(w), 4))
    data = json.loads((HERE / "readings.json").read_text())
    D = data["controls"][0]["energy"] - data["controls"][2]["energy"]
    for u in data["controls"]:
        rho = np.zeros((24, 24))

        def add(a, b, t, g):
            i, j = w.index(a), w.index(b)
            rho[i, i] = rho[j, j] = t
            rho[i, j] = rho[j, i] = t * g * u["sign"]

        if u["tag"] == "charge":
            add(root, right, 0.5, 1)
        else:
            add(root, swap(root, 2), 0.25, D)
            add(right, swap(right, 0), 0.25, D)
        assert np.linalg.eigvalsh(rho).min() > -1e-12
        assert np.array_equal(np.diag(rho) @ m, [0, 0.5, 0.5, 0])
        H = 52.5 * np.eye(24)
        stencils = []
        for j in range(3):
            count = 0.0
            for k, y in enumerate(w):
                l1 = w.index(swap(y, j))
                charged = 5 in y[j : j + 2]
                H[k, l1] = -0.5 * (D if charged else 1)
                count += rho[k, l1] * charged
            stencils.append(count)
        assert abs((H * rho).sum() - u["energy"]) < 1e-8
        assert stencils == [0, u["sign"] if u["tag"] == "charge" else 0, 0]


@pytest.mark.collider
def test_direct_flight():
    from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.all_contacts.bypass import (
        run as bypass,
    )

    data = bypass()
    assert json.loads((HERE / "bypass.json").read_text()) == data
    for row in data["runs"]:
        assert row["first_possible"] > row["direct"]["last"]
        assert row["control"]["zero"] - row["direct"]["zero"] > 0.03
        assert abs(row["control"]["angle"] - row["direct"]["angle"]) > 0.7
