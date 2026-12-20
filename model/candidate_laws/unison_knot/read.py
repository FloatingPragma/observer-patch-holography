"""Score settings from the detector vectors committed in actual deliveries."""

import json
from math import exp, log, sqrt
import numpy as np
from ..unison_reply import front, packet
from ..unison_loom import connection
from ..unison_relay.bell import certificate
from . import runs, predict


def paths(arm, skip=None):
    """Propagate the two columns along recorded transfers independently of the graph."""
    i, t, _ = arm
    w = front._words(i)
    field = front.field.layout(i)
    index = {tuple(p): k for k, p in enumerate(field.pair)}
    mesh = connection.Mesh(i)
    f = front._gains(field, w, t["lab"])
    traveling = {6: 6, 15: 15}
    basis = {a: np.eye(5, dtype=complex)[:, [0, 3]] for a in traveling}
    for k in range(2):
        for a in basis:
            if not (k == 1 and skip == a):
                basis[a] = predict._tick() @ basis[a]
        order = t["lab"][k]
        angle = (t["lo"][k] - t["hi"][k]) / sqrt(12)
        turns = np.array(
            [predict.ports.pulse(p, q) for p, q in zip(field.port, angle, strict=True)]
        )
        if k == 0:
            links = turns.copy()
        for x, y in front._contacts(order):
            e = index[x, y]
            for tag, site in traveling.items():
                if site not in (x, y):
                    continue
                basis[tag] = (turns[e] if site == x else turns[e].conj().T) @ basis[tag]
                if f[k, e]:
                    basis[tag] = (links[e] if site == x else links[e].conj().T) @ basis[
                        tag
                    ]
                    traveling[tag] = x + y - site
        if k == 0:
            force = mesh.force(links)
            gain = f[k].copy()
            if skip == "force":
                force[:] = 0
            if skip == "gain":
                gain[:] = 0
            links, _ = mesh.step(links, np.zeros_like(links), gain, force)
    if traveling != {6: 12, 15: 3}:
        raise ValueError("wrong route")
    return {site: basis[a] for a, site in traveling.items()}


def dephased(basis, views):
    # All four joint block weights are one quarter.
    p, q = (
        np.linalg.norm(basis[a].conj().T @ views[a]) ** 2 / 2 for a in predict.SITES
    )
    return np.outer([p, 1 - p], [q, 1 - q])


def tables(ref, ordinary):
    basis = predict.directions(ref)
    direct = paths(ref)
    for a in predict.SITES:
        np.testing.assert_allclose(direct[a], basis[a], atol=1e-11, rtol=0)
    rivals = {str(s): paths(ref, s) for s in (6, 15, "gain", "force")}
    bank = runs.banks()
    grid = 1 if ordinary else 6
    models = {
        k: np.empty((grid, grid, 2, 2))
        for k in ("joint", "product", "dephased", *rivals)
    }
    for i, j in np.ndindex(grid, grid):
        views = (
            {a: predict.native(a) for a in predict.SITES}
            if ordinary
            else {12: bank[12][i], 3: bank[3][j]}
        )
        models["joint"][i, j] = predict.joint(basis, views)
        models["product"][i, j] = predict.joint(basis, views, coupled=False)
        models["dephased"][i, j] = dephased(basis, views)
        for name, dirs in rivals.items():
            models[name][i, j] = predict.joint(dirs, views)
    if not ordinary:
        # The conjugate bases on an ideal pair forbid unequal signs here.
        for i in range(grid):
            ideal = np.eye(2) / 2
            np.testing.assert_allclose(models["joint"][i, i], ideal, atol=1e-12, rtol=0)
            models["joint"][i, i] = ideal
    # Neither later crossing received a first impulse. Use exactly the
    # same structural zeros for that indistinguishable path.
    np.testing.assert_allclose(models["gain"], models["joint"], atol=2e-12, rtol=0)
    models["gain"] = models["joint"].copy()
    return models


def identify(arm, ref, g):
    i, t, h = arm
    if i != ref[0] or len(h) != 2 or not np.array_equal(h[0], ref[2][0]):
        raise ValueError("changed preparation")
    for key in ("lo", "hi", "rate", "close", "lab"):
        np.testing.assert_array_equal(t[key], ref[1][key])
    out = []
    for site in predict.SITES:
        if not h[1, site]:
            raise ValueError("missing terminal read")
        options = runs.banks()[site] if g else np.array([predict.native(site)])
        diff = np.linalg.norm(options - t["view"][1, site], axis=1)
        (choice,) = np.flatnonzero(diff < 1e-11)
        out.append(int(choice))
    return (*out, *(int(h[1, s] < 0) for s in predict.SITES))


def compare(counts, models, control):
    n = int(counts.sum())

    def likelihood(p):
        # Structural zeros on unused entries carry no information.
        mask = counts > 0
        if np.any(p[mask] <= 0):
            return None
        return float(counts[mask] @ np.log(p[mask]))

    values = {k: likelihood(v) for k, v in models.items()}
    actual = values["product" if control else "joint"]
    row = dict(
        n=n,
        counts=counts.tolist(),
        log_advantage={
            k: actual - v if v is not None else None for k, v in values.items()
        },
        forbidden={k: int(counts[p == 0].sum()) for k, p in models.items()},
    )
    if counts.shape[0] == 1:
        row["predicted"] = models["joint"][0, 0].tolist()
        return row
    w = certificate.UNIT + 3 * certificate.S
    weights = w[:, :, None, None] * np.array([[1, -1], [-1, 1]])
    mean = float((counts * weights).sum() / n)
    se = sqrt(((counts * weights**2).sum() / n - mean**2) / (n - 1))
    ii = np.arange(6)
    given = counts.sum((2, 3))[:, :, None, None] / n
    row.update(
        equal_settings=counts[ii, ii].sum(0).tolist(),
        expected_given_settings={
            k: float((weights * p * given).sum()) for k, p in models.items()
        },
        score=mean,
        standard_error=se,
        settings=counts.sum((2, 3)).tolist(),
        upper_tail=exp(-n * max(0, mean - 1) ** 2 / 18),
        expectations={k: float((weights * p).sum() / 36) for k, p in models.items()},
    )
    return row


def report():
    ordinary = {}
    groups = [np.zeros((d, d, 2, 2), dtype=int) for d in (1, 6, 6)]
    for name, g, k, arm in runs.load():
        if g == -1:
            i, t, h = arm
            ordinary[name] = dict(
                writes=len(h),
                signs=int(np.count_nonzero(h)),
                strict=i["strict_repairs"],
            )
            if name == f"open-{runs.SEED}":
                ref = arm
            continue
        groups[g][identify(arm, ref, g)] += 1
    six = tables(ref, False)
    return dict(
        receipt=packet.digest(runs.BOOK),
        openings=ordinary,
        native=compare(groups[0], tables(ref, True), False),
        axes=compare(groups[1], six, False),
        control=compare(groups[2], six, True),
        clock_threshold=log(400),
    )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=1))
