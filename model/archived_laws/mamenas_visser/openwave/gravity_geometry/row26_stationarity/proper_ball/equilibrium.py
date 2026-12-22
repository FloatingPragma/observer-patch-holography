"""Prepare and measure the entropy-maximizing visible word at given clock lengths."""

import argparse
import hashlib

import numpy as np
from scipy.special import logsumexp

from acquire import (
    EDGES,
    FEATURES,
    HERE,
    LABEL,
    OFFERS,
    SECTOR,
    VISIBLE,
    check_sources,
    compare_or_write,
    group_receipts,
    mesh,
    native_banks,
)
from material import DELTAS, group, lengths, setting

DIGEST = "6b1c290871193946fc4633c3d86a4149923df7e83e207874836056da4b225fea"
IN_VIEW = [e for e in EDGES if 4 not in e]
NEAR = sorted({i for e in EDGES if 4 in e for i in e if i != 4})
VSPIN = 1 - 2 * ((np.arange(2048)[:, None] >> np.arange(11)) & 1)
SPIN = {i: VSPIN[:, j] for j, i in enumerate(VISIBLE)}
PAIR = np.stack([SPIN[a] * SPIN[b] for a, b in IN_VIEW], axis=1).astype(float)
NEIGHBOR = np.stack([SPIN[j] for j in NEAR], axis=1).astype(float)
PARITY = np.prod(VSPIN, axis=1)


def means(coeff, edges):
    a, b, d = coeff[:3]
    return np.array([(a / 5, b / 5, d / 20)[group(edge)] for edge in edges])


def maximize(target):
    lam = np.zeros(len(target))
    for _ in range(20):
        score = PAIR @ lam
        lz = logsumexp(score)
        q = np.exp(score - lz)
        obs = q @ PAIR
        if np.max(abs(obs - target)) < 6e-15:
            return lam, q
        cov = (PAIR - obs).T @ (q[:, None] * (PAIR - obs))
        lam += np.linalg.solve(cov, target - obs)
    raise AssertionError("finite Gibbs solver did not close the measured constraints")


def complete(q, coeff):
    # The conditional hidden spin enforces the other five seam correlations.
    C = NEIGHBOR.T @ (q[:, None] * NEIGHBOR)
    m = means(coeff, [(4, j) for j in NEAR])
    w = np.linalg.solve(C, m)
    cond = NEIGHBOR @ w
    assert np.max(abs(cond)) < 1
    p = q[LABEL] * (1 + np.array([row[-1] for row in FEATURES]) * cond[LABEL]) / 2
    for i, (a, b) in enumerate(EDGES):
        pieces = 1 - 2 * (((np.arange(4096) >> a) ^ (np.arange(4096) >> b)) & 1)
        assert np.isclose(p @ pieces, means(coeff, [EDGES[i]])[0], rtol=0, atol=2e-14)
    return p, w


def collect():
    check_sources()
    assert (
        hashlib.sha256((HERE / "EQUILIBRIUM_DESIGN.md").read_bytes()).hexdigest()
        == DIGEST
    )
    assert len(IN_VIEW) == 25 and len(NEAR) == 5
    rng = np.random.default_rng(261136)
    spectra, rates, _ = native_banks()
    acquisitions = []
    for arm, t in [("ordinary", 0)] + [
        (name, t) for name in ("pole", "belt") for t in DELTAS
    ]:
        coeff = setting(arm, t)
        target = means(coeff, IN_VIEW)
        lam, q = maximize(target)
        assert np.max(abs(q - q[::-1])) < 1e-15
        arms = []
        for phase in (0, -1 / 32, 1 / 32):
            trial = q + phase * PARITY / 2048
            assert np.min(trial) > 0
            p, w = complete(trial, coeff)
            if phase == 0 or arm == "ordinary":
                words, edges = group_receipts(rng, coeff, p, rates, spectra)
            else:
                words, edges = None, None
            deficit = sum(trial * np.log(trial / q))
            arms.append(
                dict(
                    phase=phase,
                    hidden_weights=w.tolist(),
                    minimum_probability=float(p.min()),
                    relative_entropy=float(deficit),
                    joint_sector=words,
                    edges=edges,
                )
            )
        body, _ = mesh(lengths(*coeff[:3]))
        acquisitions.append(
            dict(
                arm=arm,
                t=t,
                setting=coeff,
                mesh=body,
                multipliers=lam.tolist(),
                log_partition=float(logsumexp(PAIR @ lam)),
                variants=arms,
            )
        )
    return dict(
        design=DIGEST,
        seed=261136,
        sector_trials=SECTOR,
        offers=OFFERS,
        constrained_edges=IN_VIEW,
        neighbors=NEAR,
        panels=acquisitions,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    x = collect()
    compare_or_write(HERE / "equilibrium.json.gz", x, cli.parse_args().write)
    print(
        "Nine maximum-entropy materials, eighteen displaced finite controls; eleven independent acquisition panels."
    )
