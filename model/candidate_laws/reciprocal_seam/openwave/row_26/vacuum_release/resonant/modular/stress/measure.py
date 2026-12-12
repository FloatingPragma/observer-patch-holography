"""Independent local material time variations on the ten-word source."""

import argparse
import json
from math import log
from pathlib import Path

import numpy as np

from ......receipts import matches
from ....band_drift.measure import clean
from ...shell import RING, sources, require
from ..balance.measure import EYE, source
from ..measure import current, phase_masks

HERE = Path(__file__).resolve().parent
BETA = log(1.5)
WEIGHTS = np.array([1, 2, 3, 4, 5, 5, 4, 3, 2, 1])


def work():
    """Direct derivative of the action, retaining off-shell exit costs."""
    reg, digest, parity, _, _ = source()
    entries = json.loads((HERE.parents[1] / "readings.json").read_text())
    f = np.exp(-np.mean(entries["calibration"]["kernel"]) / 72)
    words = list(sources())
    edges = [tuple(sorted((RING[i - 1], RING[i % 5]))) for i in range(1, 6)]
    available = {tuple(m["edge"]) for m in entries["shell"]["moves"]}
    edges += [
        next(edge for edge in available if u in edge and not set(edge) <= set(RING))
        for u in RING
    ]
    H = np.zeros((10, 10, 10))
    for m in entries["shell"]["moves"]:
        a, b = m["edge"]
        e = edges.index((a, b))
        i, j = m["start"], m["end"]
        H[e, i, i] += 8 * int((a in words[i]) != (b in words[i])) + 0.5
        if j is not None:
            H[e, i, j] -= 0.5 * f ** (m["write"] ** 2)
    return reg, digest, edges, H, parity


def color_pair():
    """Independent count of both neighbours holding colours."""
    return np.array(
        [
            np.diag(
                [
                    int(w.get(a) in (1, 2, 3) and w.get(b) in (1, 2, 3))
                    for w in sources()
                ]
            )
            for a, b in zip(RING, RING[1:] + RING[:1])
        ]
    )


def reconstruct():
    reg, digest, edges, H, P = work()
    E = H.sum(0)
    v = phase_masks()[0]
    spectator = np.concatenate([8 * (v + np.roll(v, -1, axis=0)), 8.5 * (EYE - v)])
    changes = np.concatenate([P, np.zeros_like(P)])
    np.testing.assert_allclose(H, changes + spectator, atol=1e-13)
    # Recover every edge from the two site kick/return registers.
    slope, kicked = current(E - 52 * EYE)
    x = sum((-1) ** k * np.roll(slope, k, axis=1) for k in range(5))
    quiet = color_pair()
    np.testing.assert_allclose((EYE - quiet - x.sum(0)) / 2, P, atol=1e-13)
    # Directed current from f into e. Opposite entries must cancel.
    G = H[:, None] @ H[None, :]
    flow = 1j * (G.swapaxes(0, 1) - G)
    np.testing.assert_allclose(flow.sum(1), 1j * (E @ H - H @ E), atol=1e-13)
    np.testing.assert_allclose(flow + flow.swapaxes(0, 1), 0, atol=1e-13)
    return reg, digest, edges, H, P, spectator, flow, kicked


def experiment():
    reg, digest, edges, H, P, S, flow, kicked = reconstruct()

    # Positive minus negative pair is also a tangent at the uniform reference.
    def contrast(i, j):
        return np.outer(EYE[i], EYE[j]) + np.outer(EYE[j], EYE[i])

    results = {}
    for name, delta in [
        ("first", contrast(0, 1)),
        ("rotated", contrast(2, 3)),
        ("vacancy", contrast(0, 9)),
        ("population", np.diag(EYE[2] - EYE[0])),
    ]:

        def read(op):
            return np.einsum("...ij,ji->...", op, delta)

        dw = read(H)
        dp = read(P)
        correction = WEIGHTS @ read(S)
        np.testing.assert_allclose(
            WEIGHTS @ dw, WEIGHTS[:5] @ dp + correction, atol=1e-12
        )
        opposite = read(kicked[0] - kicked[1]).real / 0.02
        est = sum((-1) ** k * np.roll(opposite, k, axis=1) for k in range(5))
        q = read(color_pair())
        results[name] = dict(
            change=dw.tolist(),
            work=dw.sum(),
            weighted=WEIGHTS @ dw,
            weighted_entropy=BETA * WEIGHTS[:5] @ dp,
            correction=correction,
            finite_kick=WEIGHTS[:5] @ (-q - est.sum(0)) / 2 + correction,
        )
    require(
        abs(results["first"]["weighted"] - results["rotated"]["weighted"]) > 0.96,
        "Matched work",
    )
    return clean(
        dict(
            run=reg,
            source_sha256=digest,
            contacts=list(map(list, edges)),
            weights=WEIGHTS.tolist(),
            trials=results,
            disjoint_current_norm=np.linalg.norm(flow[0, 2], 2),
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    if parser.parse_args().verify:
        require(matches(HERE / "readings.json", experiment()), "Changed work")
        print("Verified the ten material work operators and recoil reconstruction.")
    else:
        print(json.dumps(experiment(), indent=2))
