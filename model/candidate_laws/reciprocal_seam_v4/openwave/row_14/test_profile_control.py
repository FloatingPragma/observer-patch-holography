"""Check the trial counts and all swap intertwiners on the two full mobile spaces."""

import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, eye, kron

from . import mobile_charge as positive, profile_control as m

D = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay():
    assert m.read() == D
    assert D["manifest"] == (
        "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
    )
    for name, dimension in (("N", 6300), ("P", 4200)):
        d = D[name]
        assert d["dimension"] == dimension
        assert d["layout_per_vacancy"] == 405 and d["tag_per_vacancy"] == 81
        assert d["denominator_per_vacancy"] == 1260
        assert 0.003213 < d["tag_cross_each_direction"] / D["unit"] < 0.003214
        for row in d["panels"]:
            occupied = np.delete(np.arange(10), row["vacancy"])
            radius = abs(occupied - occupied[4])
            assert row["centre"] == occupied[4]
            count = np.bincount(radius, minlength=6)
            if name == "N":
                count[:] = 0
            assert row["all_thirds"] == (420 * count).tolist()
            assert row["tag_thirds"] == (27 * count).tolist()


def test_chart_and_native_contacts():
    for name in "NP":
        g = m.s.Guide() if name == "N" else positive.Positive()
        compact, stride, codes, cuts = g.data
        count = 2 if name == "N" else 3
        full = np.stack(
            [np.insert(m.words(name), v, 0, axis=1) for v in range(10)]
        ).reshape(-1, 10)
        full = full[(full @ stride).argsort()]
        collapsed = np.where(full == 0, 4, full)
        ix = codes.searchsorted(collapsed @ stride)
        np.testing.assert_array_equal(compact[ix], collapsed)
        assert np.all(np.bincount(ix) == count)
        iso = csr_matrix(
            (np.ones(len(ix)) / np.sqrt(count), (np.arange(len(ix)), ix)),
            shape=(len(ix), len(compact)),
        )
        v = kron(iso, eye(5), format="csr")
        assert np.linalg.norm((v.T @ v - eye(v.shape[1])).data) < 1e-12
        full_cuts = np.cumsum(np.asarray(m.neutral.m.Q)[full], axis=1)
        if name == "P":
            full_cuts -= 3
        np.testing.assert_array_equal(full_cuts, cuts[ix])
        expanded = positive.Positive((full, stride, full @ stride, full_cuts))
        for k in range(9):
            assert (
                np.linalg.norm((expanded.gates[k][0] @ v - v @ g.gates[k][0]).data)
                < 1e-11
            )

        # Verify the crossing probability using the full contact matrix and
        # the joint projector, summing incoherently over distinct incoming labels.
        keep = np.where(full == 0)[1]
        labels = full[full != 0].reshape(-1, 3, 3)
        ok = ((labels == 1).sum(2) == 2).all(1)
        turn = expanded.gate(4)
        for site in (4, 5):
            target = np.repeat(keep == 9 - site, 5)
            incident = np.repeat((keep == site) & ok, 5)
            # From either incident side transfer is scalar on all five colours.
            prob = np.linalg.norm(turn[target][:, incident].data) ** 2 / (
                5 * 5 * len(full)
            )
            assert abs(prob - D[name]["tag_cross_each_direction"] / D["unit"]) < 1e-9


def test_low_line_tag_excess_at_each_centre():
    # Read only the four compression probes per score. Use exact 2x2 minors
    # for a directional contrast T-0.5B, retaining every miss.
    for name, source, floor in (
        ("N", m.neutral, 61000000),
        ("P", positive, 30000000),
    ):
        data = json.loads(Path(source.__file__).with_suffix(".json").read_bytes())
        assert data["unit"] == D["unit"]
        for row in data["panels"]:
            for centre in ("left", "right"):
                a, b, x, y = [
                    2 * r - w
                    for r, w in zip(
                        row[centre + "_tag"], row[centre + "_layout"], strict=True
                    )
                ]
                threshold = 2 * (floor + 200000)
                assert min(a, b) > threshold
                assert (
                    4 * (a - threshold) * (b - threshold)
                    > (2 * x - a - b) ** 2 + (2 * y - a - b) ** 2
                )


def test_core_aperture():
    data = json.loads(Path(positive.__file__).with_suffix(".json").read_bytes())
    # A different core observable on the same trial. No postselection.
    for row in data["N"]:
        one, two = row["shells"][:2]
        assert min(one[:2]) > 80_000_000
        assert -20_000_000 < one[0] + two[0] < -19_000_000
        assert 157_000_000 < one[1] + two[1] < 158_000_000


def test_uniform_charge_subtraction():
    # The number of occupied seats at distance two can be correlated with all
    # other records. The upper bound of two suffices on the positive guide.
    for key, total in (("N", 0), ("P", 1)):
        ctrl = D[key]
        for row in ctrl["panels"]:
            count = np.count_nonzero(
                abs(np.delete(np.arange(10), row["vacancy"]) - row["centre"]) == 2
            )
            assert count in (1, 2)
            assert (
                3 * row["all_thirds"][2]
                == count * total * ctrl["denominator_per_vacancy"]
            )
            assert 3 * row["tag_thirds"][2] == count * total * ctrl["tag_per_vacancy"]
    d = json.loads(Path(positive.__file__).with_suffix(".json").read_bytes())
    for key, sign, threshold in (("N", -1, 291000000), ("P", 1, -30000000)):
        for row in d[key]:
            a, b, x, y = [sign * v for v in row["shells"][2]]
            floor = threshold + 200000
            assert min(a, b) > floor
            assert (
                4 * (a - floor) * (b - floor)
                > (2 * x - a - b) ** 2 + (2 * y - a - b) ** 2
            )
    assert 291000000 - 30000000 - 2 * D["unit"] / 9 > 38000000
