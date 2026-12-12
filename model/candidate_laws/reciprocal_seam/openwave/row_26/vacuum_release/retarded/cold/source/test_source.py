"""Cross-check local charge work against the magnetic survey and stationary lines."""

import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source import (
    measure as m,
)


def test_charge_operator_and_mixed_controls():
    h, rev, c, contacts, labels = m.local()
    # Inter-sector hops change charge. Same-sector changes must drop out.
    active = h * (labels[:, None] != labels[None, :])
    m.band.close(active, contacts.sum(axis=0))
    m.band.close(c, -16 * active / 3)
    m.band.close((h - rev) / 2, active)
    m.band.close(np.linalg.norm(active, 2), m.F / np.sqrt(2))
    rows, lines = m.readings()
    assert len(lines) == 72 and sum(x["multiplicity"] for x in lines) == 90
    assert max(x["maximum"] - x["minimum"] for x in lines) < 1e-11
    assert lines[1]["maximum"] < lines[0]["minimum"] < 0
    for i, name in enumerate(("low", "middle", "high")):
        m.band.close(rows[name]["signed_work"], (i - 1) * m.F**2 / m.S)
    m.band.close(rows["matched"]["work"], rows["middle"]["work"])
    m.band.close(rows["matched"]["signed_work"], m.F**2 / m.S**2)


def test_near_bond_and_radial_origin():
    saved = json.loads((m.HERE / "readings.json").read_bytes())
    direct = json.loads((m.HERE.parent / "dual" / "survey.json").read_bytes())["fine"]
    for run in direct[:2]:
        m.band.close(saved["edges"][str(run["wait"])][0], run["length"])
        m.band.close(saved["length"], run["prediction"])
        r = np.array(run["radii"])
        shifted = np.array(run["metric"])
        shifted[:, 2] += 0.2 / r
        m.band.close(m.ruler.flux(r, shifted), run["length"])
    for row in saved["contrasts"].values():
        assert row["leading"] > 0
        assert (
            max(abs(x / row["leading"] - 1) for x in row["finite"].values()) < 0.00055
        )


def test_shared_parity():
    data = json.loads((m.HERE / "entropy.json").read_bytes())
    records = data["records"]
    vis = data["blanks"][1][1]
    base = json.loads((m.HERE / "readings.json").read_bytes())
    for name, row in records.items():
        s = np.array(row["paired"])
        assert np.min(s) > 0
        m.band.close(s.sum(), 1)
        mat = s.reshape((2, 2))
        m.band.close(np.r_[mat.sum(axis=1), mat.sum(axis=0)], row["marginal"])
        if name in base["readings"]:
            local = base["readings"][name]
            m.band.close(s[1] + s[2] + 2 * s[3] - 1, local["signed_work"])
            m.band.close(local["work"] - 17 + row["address"][1], local["signed_work"])
        if name in ("low", "middle", "high"):
            m.band.close(
                s @ [1, -1, -1, 1],
                vis * (1 - row["address"][1]) * (-1 if name == "middle" else 1),
            )
    for ref, response in data["response"].items():
        for k, z in [("rise", "high_minus_low"), ("same_work", "matched_minus_middle")]:
            m.band.close(response[k]["shell"], base["contrasts"][z]["leading"])
        m.band.close(response["same_kick"]["shell"], 0)
        assert response["same_kick"]["paired"] > 0.17
        assert response["same_kick"]["address"] < -0.20


def test_two_sided_entropy_differences():
    data = json.loads((m.HERE / "entropy.json").read_bytes())
    rows = data["records"]
    for label, a, b in [
        ("rise", "high", "low"),
        ("same_work", "matched", "middle"),
        ("same_kick", "half", "middle"),
    ]:
        for channel in ("marginal", "paired", "address"):
            mid = np.array(rows["inside"][channel])
            delta = np.array(rows[a][channel]) - rows[b][channel]

            def entropy(t):
                v = mid + t * delta
                if channel == "marginal":
                    v = np.outer(v[:2], v[2:]).flatten()
                assert np.min(v) > 0
                return -v @ np.log(v)

            slope = (entropy(1e-5) - entropy(-1e-5)) / 2e-5
            np.testing.assert_allclose(
                slope, data["response"]["inside"][label][channel], atol=1e-8
            )
