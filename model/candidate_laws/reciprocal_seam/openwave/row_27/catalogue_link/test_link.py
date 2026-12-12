"""Independent observer projections and blank-transfer controls."""

import json
from shutil import which
import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link import (
    read as r,
)


def test_aperture_without_collider():
    """Integer recurrence in face coordinates, independent of the seam replay."""
    receipt = json.loads(r.REPORT.read_bytes())
    ref, _ = r.inputs()
    _, edges, faces, source = r.cam.load_chart()
    ids = sorted(r.cam.first_front(faces, source))
    assert len(ids) == 103 and r.winding() == 26
    inc = r.cam.signed_incidence(faces)
    C = np.array([[dict(inc.get(e, ())).get(n, 0) for n in ids] for e in edges])
    K = C.T @ C
    slots = [edges.index(r.cam.edge(a, b)) for a, b in r.cam.sides(faces[69])]

    def compare(face, weight, delay):
        y = np.zeros(len(ids), dtype=object)
        y[ids.index(face)] = weight
        frames = []
        B = 0
        for n in range(r.END + 1):
            if n < delay:
                frames.append([0] * 6)
                continue
            frames.append((C[slots] @ y) * C[slots, ids.index(69)] / 9 ** (n - delay))
            if n == 13 and face in (67, 183):
                key = "source_field" if face == 67 else "pilot_field"
                assert r.Fraction(B[ids.index(75)], 9**n) == r.Fraction(receipt[key])
            # B,y use the current scale 9^n. The next y adds B'/3.
            B = 9 * B - 3 * (K.astype(object) @ y)
            y = 9 * y + B // 3
        return np.array(frames, float)

    compare(67, 3, 0)
    np.testing.assert_allclose(compare(183, 3, 0), receipt["pilot_taps"], atol=1e-13)
    np.testing.assert_allclose(compare(75, 1, 13), receipt["return_taps"], atol=1e-13)
    assert ref["stations"][0] == receipt["hand"]["meter"]["owner"]


def test_common_filter_and_resolution():
    rec = json.loads(r.REPORT.read_text())
    E, R = map(np.array, (rec["pilot_taps"], rec["return_taps"]))

    def witness(x, y):
        return np.convolve(x[:, 4], y[:, 2]) - np.convolve(x[:, 2], y[:, 4])

    x, y = [E + j * R for j in rec["direct_j"]]
    assert max(abs(x).max(), abs(y).max()) < 2
    det = witness(x, y)
    assert np.max(abs(det[:15])) < 1e-12
    assert abs(det[15] - rec["determinant"]) < 1e-12
    eps = 1e-7
    assert rec["detector_intervals"][1] + 32 * (4 * eps + eps**2) < -1e-4
    for taps in ([0, 0, 1], [1, -2, 3, 0, 0.4]):
        filtered = np.stack([np.convolve(v, taps)[:21] for v in x.T], axis=1)
        assert abs(witness(x, filtered)[:21]).max() < 1e-12
    for hand in rec["hand"].values():
        assert [
            int(r.read_hand(hand, n)["reference_intervals"]) for n in range(21)
        ] == list(range(21))


def test_separate_angle_and_centroid():
    rec = json.loads(r.REPORT.read_text())
    E, R = map(np.array, (rec["pilot_taps"], rec["return_taps"]))

    def recover(e):
        # Reconstruct magnetic flux by integrating the observed local turn.
        B = np.r_[0, -np.cumsum(e[:-1].sum(axis=1)) / 3]
        # Half the signed energy current with each storage assignment.
        slots = [2, 4, 5]
        u = (e[1:] + e[:-1]) / 2
        current = np.sum(u * (B[1:, None] / 3 - np.diff(e, axis=0) / 2), axis=0)[slots]
        return (
            np.average(np.arange(21), weights=B**2),
            np.angle(current @ np.exp(1j * np.pi * np.array(slots) / 3)),
        )

    z = [recover(E + j * R) for j in rec["direct_j"]]
    np.testing.assert_allclose(
        np.subtract(z[1], z[0]), rec["windows"]["20"], atol=1e-13
    )
    assert rec["windows"]["16"][1] < 0 < rec["minimum"][1]
    assert np.all(np.array(rec["minimum"]) <= np.subtract(z[1], z[0]))
    assert np.all(np.array(rec["maximum"]) >= np.subtract(z[1], z[0]))


@pytest.mark.collider
def test_collider_replay():
    if not which("node") or not r.LDC.is_dir():
        pytest.skip("Requires Node and the adjacent Collider checkout")
    pytest.importorskip(
        "science.gateway_clock.gateway", reason="Put Collider on PYTHONPATH"
    )
    r.check(r.run(), json.loads(r.REPORT.read_text()))
