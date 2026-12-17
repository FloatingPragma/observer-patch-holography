"""An end filter after actual transport, in the full seven-colour tensor product.

Only the common electric phase cancels. The local gate acts on the two
named tensor factors without invoking a spatial coordinate or a path table.
"""

import json

import numpy as np

from . import flight, meeting_source, visit_clock
from .registration import digest

LABELS = visit_clock.NAMES


def vector(projectors):
    return np.linalg.eigh(projectors)[1][..., -1]


def launch(background, mark):
    # Each preparation is one row. Start at B.
    z = np.ones((len(background), 1), complex)
    for name in LABELS:
        z = np.einsum("ai,aj->aij", z, mark if name == "B" else background).reshape(
            len(background), -1
        )
    return z.reshape((-1,) + (3,) * 7)


def move(packet, layer):
    for x, y in layer:
        a, b = LABELS.index(x) + 1, LABELS.index(y) + 1
        packet = ((1 - 1j) * packet + (1 + 1j) * packet.swapaxes(a, b)) / 2
    return packet


def apply(packet, name, filter_set):
    k = LABELS.index(name) + 1
    t = np.moveaxis(packet, k, 1)
    return np.moveaxis(np.einsum("aij,aj...->ai...", filter_set, t), 1, k)


def end_reading(packet, k, background, filters):
    # First test for the mark by rejecting the background, then test the
    # chosen sign. The reported probabilities include every failed trial.
    z = apply(packet, k, np.eye(3) - background)
    t = np.moveaxis(z, LABELS.index(k) + 1, 1).reshape(len(packet), 3, -1)
    r = np.einsum("aij,akj->aik", t, t.conj())
    return np.trace(r, axis1=1, axis2=2).real, np.einsum("aij,bji->ab", r, filters).real


def run():
    rec = visit_clock.read()
    layers = [("BC",), ("CD", "BF"), ("DE", "AB"), ("DG",)]
    frame, _ = visit_clock.instruments()
    p = flight.spectrum()
    probe = np.concatenate([p, p.conj()])
    # A possible trial of the common lottery. The background is zero sign,
    # the marked answer is positive in the selected polarization.
    ref = frame[:, 2]
    packet = launch(vector(ref), vector(p))
    watched = packet.copy()
    for layer, end in zip(layers, "CDDG", strict=True):
        packet = move(packet, layer)
        watched = move(watched, layer)
        for edge in layer:
            for k in edge:
                watched = apply(watched, k, (np.eye(3) - ref) if k == end else ref)
    out = {}
    for name in LABELS:
        arrival, joint = end_reading(packet, name, ref, probe)
        assert arrival.min() > 1e-4
        out[name] = {
            "arrival": arrival.tolist(),
            "joint": joint.tolist(),
        }
    arrival, check = end_reading(watched, "G", ref, probe)
    assert np.max(abs(check - np.array(out["G"]["joint"]))) < 1e-12
    assert np.max(abs(arrival - 1 / 16)) < 1e-12
    # A complementary answer at the end would detect a copied private
    # label. Compare a coherent sum of the two orthogonal polarizations.
    left, right = vector(p), vector(p.conj())
    plus = (left + right) / np.sqrt(2)
    test = np.einsum("ai,aj->aij", plus, plus.conj())
    checks = []
    for tag in (left, right, plus):
        z = launch(vector(ref), tag)
        for layer in layers:
            z = move(z, layer)
        selected = apply(z, "G", test)
        checks.append((np.linalg.norm(selected.reshape(12, -1), axis=1) ** 2).round(14))
    return {
        "manifest_sha256": rec["manifest_sha256"],
        "source": digest(meeting_source.FILE),
        "preparation": "B",
        "visits": [list(layer) for layer in layers],
        "terminal": out,
        "watched_G": check.tolist(),
        "superposition_at_G": checks[2].tolist(),
        "label_copied_at_G": ((checks[0] + checks[1]) / 2).tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
