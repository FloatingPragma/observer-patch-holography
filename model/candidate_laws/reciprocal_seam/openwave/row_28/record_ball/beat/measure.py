"""Test whether the hand reads a phase velocity or a population slope."""

from hashlib import sha256
import json
from math import atan2, cos, pi, sin, sqrt, tan
from pathlib import Path
from struct import unpack_from

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import swap_term

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "record.json"
ARCHIVE = HERE / "archive.json"
STEP = pi / 6


def archive_check(data, archive):
    """Compare the four detector summaries to the small raw extracts."""
    for key in ("release", "manifests"):
        assert archive[key] == data[key]
    entries = archive["selected"]
    assert [x["id"] for x in entries] == data["sites"]
    for x in entries:
        row, field = [bytes.fromhex(x[k]) for k in ("material", "electric")]
        assert len(row) == 48 and len(field) == 8 and row[47] == 1
        if row[22] == 1:
            assert x["status"] == "Acquired" and field[7] < 3
            assert unpack_from("<HH", row, 40) == tuple(x["exposure"])
            assert [row[33] >> k & 1 for k in range(4)] == x["clicks"]
        else:
            assert x["exposure"] is None and x["clicks"] is None
            assert row[33] == 255 and row[40:44] == b"\xff" * 4
    return [[x["id"], x["contact"]] for x in entries if x["exposure"]]


def pair():
    words = [(1, 2), (2, 1)]
    matrix = np.zeros((2, 2))
    for j, x in enumerate(words):
        out = swap_term(*x, -3)
        assert out.flux == -3 and out.collar is None
        matrix[words.index((out.left, out.right)), j] = out.amplitude
    return (np.eye(2) - matrix) / 2


def chain(turn, erase_at=None):
    """Evolve once over equal intervals. Read copies stopped at each endpoint."""
    h = pair()
    z = np.diag([1, -1])
    u = expm(-1j * turn * h)
    rho = np.diag([1.0, 0.0])
    samples = []
    for i in range(4):
        if erase_at == i:
            rho = np.diag(np.diag(rho))
        value = np.trace(z @ rho).real
        negative_slope = (1j * np.trace(z @ (h @ rho - rho @ h))).real
        samples.append((value, negative_slope))
        rho = u @ rho @ u.conj().T
    return np.array(samples)


def measured_hand(setting, data):
    def tangent(arm):
        x, y, _ = arm[-1]
        return tan(atan2(-y, x) / data["visits"])

    a, b = map(tangent, setting["hand_XYZ"])
    return (a - b) / (2 * tan(data["hand_angle"] / 2) * sin(data["extra"]))


def decode(z):
    """Three signs fix the beat on the increasing phase branch. Hold out mark 3."""
    c = (z[0] + z[2]) / (2 * z[1])
    assert -1 < c < 1
    t = sqrt(1 - c * c)
    return atan2(t, c), (c * z[1] - z[2]) / t, 2 * c * z[2] - z[1]


def record():
    data = json.loads(PARENT.read_bytes())
    owners = archive_check(data, json.loads(ARCHIVE.read_bytes()))
    rows = [data["settings"][i] for i in (0, 1, 3, 4)]
    z = np.array([x["means"][2] for x in rows])
    n = np.array([measured_hand(x, data) for x in rows])
    step, hand, held = decode(z)
    phases = np.unwrap(np.arctan2(n, z))
    direct = chain(STEP)
    assert abs(held - z[3]) < 1e-9 and abs(hand - n[1]) < 1e-9
    assert max(abs(np.diff(phases) - step)) < 1e-9
    assert np.max(abs(direct - np.column_stack((z, n)))) < 1e-9
    assert all(row["dephased"] == 0 for row in rows)
    # Erase the phase on a fresh copy at each starting setting, once per test.
    erased = [chain(STEP, erase_at=i) for i in range(3)]
    erased_next = np.array([e[i + 1, 0] for i, e in enumerate(erased)])
    assert max(abs(erased_next - cos(STEP) * z[:-1])) < 1e-9
    assert all(abs(e[i, 1]) < 1e-12 for i, e in enumerate(erased))
    return dict(
        guide_sha256=sha256(PARENT.read_bytes()).hexdigest(),
        archive_sha256=sha256(ARCHIVE.read_bytes()).hexdigest(),
        archived_hand_contacts=owners,
        settings=[0, 1, 3, 4],
        observed_Z=z.tolist(),
        normalized_hand=n.round(10).tolist(),
        phase_advances=np.diff(phases).round(10).tolist(),
        inferred_step=round(step, 10),
        predicted_hand_1=round(hand, 10),
        predicted_Z_3=round(held, 10) + 0.0,
        continuous_pair_Z_and_negative_slope=direct.round(10).tolist(),
        erased_before_next_turn_Z=erased_next.round(10).tolist(),
        erased_first_marks=[row["dephased"] for row in rows],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print(json.dumps(record(), indent=2))
