"""A dual circle from the delivered electric and loop channels. No simulated hidden links."""

import json
import numpy as np
from ...unison_loom import balance
from ...unison_reply import front, packet
from . import runs, random_runs, validation_runs, heat


def layout(i):
    d = balance.design(i)[0]
    c = balance.loops(i, d)
    signs = np.sign(np.linalg.eigh(c.T @ c)[1][:, 0])
    signs *= signs[0]  # Fix the overall orientation at ring zero.
    b = c * signs
    np.testing.assert_array_equal(b.sum(1), 0)
    np.testing.assert_array_equal(d @ b, 0)
    if (np.linalg.matrix_rank(d), np.linalg.matrix_rank(b)) != (19, 11):
        raise ValueError("not the complete L0 gradient and curl diagram")
    return d, b, signs


def dual_increment(rate, orient):
    return (-2 / 25) * (2 * rate[..., 1] - 3 * rate[..., 3]) * orient


def random(panel):
    outcomes = {"global": [], "local": []}
    for _, (i, t, h) in panel.load():
        if not len(h):
            continue
        d, b, orient = layout(i)
        # Direct first-read comparison. No opening contrasts or link decoding.
        gain = front._gains(front.field.layout(i), front._words(i)[:1], t["lab"][:1])[0]
        delta = dual_increment(t["rate"][0], orient) @ b.T
        actual = t["close"][0] - gain
        for name, mask in [
            ("global", np.arange(len(gain))),
            ("local", np.flatnonzero(d[14])),
        ]:
            if name == "local":
                np.testing.assert_array_equal(
                    np.flatnonzero(abs(b[mask]).sum(0)), sorted(i["faces"][14])
                )
            outcomes[name].append(float(actual[mask] @ delta[mask]))
    return {k: heat.sign_test(x) for k, x in outcomes.items()}


def tree(b, phase):
    """Fix one corner. Recover all phases via eleven edge readings only."""
    psi = {0: np.ones(len(phase), complex)}
    edges = list(zip(b.argmax(1), b.argmin(1), strict=True))
    while len(psi) < b.shape[1]:
        n = len(psi)
        for e, (a, z) in enumerate(edges):
            if a in psi and z not in psi:
                psi[z] = psi[a] * phase[:, e].conj()
            elif z in psi and a not in psi:
                psi[a] = psi[z] * phase[:, e]
        if len(psi) == n:
            raise ValueError("not connected")
    return np.array([psi[j] for j in range(len(psi))]).T


def circle(x):
    return np.exp(2j * np.pi * x)


def recover(b, e):
    psi = tree(b, circle(e))
    differences = np.angle(psi) / (2 * np.pi) @ b.T
    return psi, float(np.max(abs(circle(differences - e) - 1)))


def dual_prediction(b, j, n):
    # Hamiltonian split, p is conjugate to the dual scalar. This predicts
    # withheld comparisons on a central hold. It cannot create evidence.
    p = np.zeros(b.shape[1])
    phi = np.zeros_like(p)
    y = []
    for _ in range(n):
        phi += 0.48 * (np.sin(p / 3) + np.sin(p / 2))
        e = j + b @ phi
        y.append(e)
        p -= e @ b / 3
    return np.array(y)


def paths():
    pair = {}
    trials = []
    for (name, n, k, s), (key, (i, t, h)) in zip(
        runs.cases(), runs.load(), strict=True
    ):
        if name != key or len(h) < 26:
            raise ValueError("missing calibration")
        if n:
            if n >= 97:
                trials.append((k, s, t["close"][1:25]))
            continue
        gain = front._gains(front.field.layout(i), front._words(i)[:25], t["lab"][:25])
        np.testing.assert_array_equal(gain[1:], 0)
        pair[k, s] = (t["close"][:25], t["rate"][:25], gain[0])
    d, b, orient = layout(i)
    rows = []
    phases = []
    template = []
    for k in range(len(runs.PATHS)):
        e, y, j = [(p - m) / 2 for p, m in zip(pair[k, 1], pair[k, -1], strict=True)]
        np.testing.assert_array_equal(j, j.round())
        phi = np.cumsum(dual_increment(y, orient), axis=0)
        err = float(np.max(abs(e - j - phi @ b.T)))
        prediction = dual_prediction(b, j, len(e))
        template.append(prediction[1:])
        forward = float(np.max(abs(prediction - e)))
        if max(err, forward) > 1e-10:
            raise ValueError("dual prediction")
        q = d @ j
        np.testing.assert_allclose(e @ d.T, np.tile(q, (len(e), 1)), atol=1e-10, rtol=0)
        psi, closure = recover(b, e)
        phases.append(psi)
        principal = e - np.round(e)
        margin = float(np.min(0.5 - abs(principal)))
        winding = np.rint(principal @ d.T).astype(int)
        np.testing.assert_array_equal(winding, q - np.round(e) @ d.T)
        rows.append(
            dict(
                path=runs.PATHS[k],
                integer_flux=j.tolist(),
                error=err,
                closure=closure,
                forward=forward,
                branch_margin=margin,
                charge=q.tolist(),
                winding=winding.tolist(),
                agrees=(np.flatnonzero(np.all(winding == q, axis=1)) + 1).tolist(),
                nonzero=int(np.any(winding != 0, axis=1).sum()),
            )
        )
    # Compare only within endpoint pairs at known route and sign, from write two.
    alternative = {0: 6, 6: 0, 4: 5, 5: 4}

    def gain(measured, reference):
        return float((np.sum((measured - reference) ** 2) - np.sum(measured**2)) / 6)

    comparisons = {}
    for a, z in ((0, 6), (4, 5)):
        ge = []
        for k, s, x in trials:
            if k in (a, z):
                true, other = s * template[k], s * template[alternative[k]]
                ge.append(gain(x - true, other - true))
        comparisons[str(a)] = dict(n=len(ge), log_vs_swapped=sum(ge))
    return dict(
        fresh=comparisons,
        rows=rows,
        route_controls=[
            dict(
                routes=[a, z],
                difference=np.max(abs(phases[a] - phases[z]), axis=1).tolist(),
            )
            for a, z in ((0, 6), (4, 5))
        ],
    )


def report():
    return dict(
        receipts=[packet.digest(p.BOOK) for p in (random_runs, validation_runs, runs)],
        initial=random(random_runs),
        repeat=random(validation_runs),
        controlled=paths(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
