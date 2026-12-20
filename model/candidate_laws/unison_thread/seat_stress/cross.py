"""The delayed two-source prediction uses only measured differences on loop 151."""

import json

import numpy as np
from scipy.sparse.csgraph import shortest_path

from . import cross_run as run
from .matched import circuits, differences, field, groups, norm

ALPHA = np.array([1 / 9, -1 / 6])
CONTACT = [30, 64, 66, 151]


def geometry(head):
    mesh = field.layout(head)
    d, c = circuits(mesh)
    v = abs(c)
    rings = np.unique(np.array(head["faces"])[list(run.HOMES)])
    dist = shortest_path(v @ v.T, directed=False, unweighted=True)
    lengths = shortest_path(abs(d) @ abs(d.T), directed=False, unweighted=True)
    sites = lengths[list(run.HOMES)].min(0)
    choices = []
    for i in range(len(mesh.pair)):
        g = v[:, i] > 0
        if (
            dist[rings][:, g].min() >= 3
            and dist[151, g].min() == 3
            and dist[[30, 64, 66]][:, g].min() >= 4
        ):
            choices.append(i)
    if c[151, 310] != 1 or c[151, 168] or c[151, 308]:
        raise ValueError("unisolated contact")
    return mesh, d, c, sites, choices


def identical(a, b):
    return a.shape == b.shape and a.dtype == b.dtype and a.tobytes() == b.tobytes()


def history(base, alt, d, sites, faces):
    if not identical(base["header"], alt["header"]) or not identical(
        base["consent"], alt["consent"]
    ):
        raise ValueError("different start or consent")
    checks = {"direct": True, "imports": True}
    for t in range(3):
        # V(3,h) includes V(2,neighbors), hence V(1,distance-two homes).
        for key, distance in [("direct", 0), ("imports", 2 - t)]:
            homes = sites <= distance
            edges = d[homes].any(axis=0)
            loops = np.unique(faces[homes])
            for field_name, idx in [
                ("lab", homes),
                ("word", homes),
                ("sign", homes),
                ("lo", edges),
                ("hi", edges),
                ("close", edges),
                ("rate", loops),
            ]:
                checks[key] &= identical(
                    base[field_name][t, idx], alt[field_name][t, idx]
                )
    for name in ("lab", "word", "gain", "sign"):
        checks[name] = identical(base[name], alt[name])

    def winners(data):
        return data["lo"][:3] > data["hi"][:3]

    checks["winners"] = identical(winners(base), winners(alt))
    return checks


def complex_pair(q):
    return q[..., ::2] + 1j * q[..., 1::2]


def standard(y):
    return (y["lo"][0] - y["hi"][0]) / np.sqrt(12)


def crossed(x, cuts):
    ab, bc = differences(x, cuts)
    return dict(stay=float(ab), exchange=float(bc), slope=float(-ab - bc / 2))


def compare(base, alt, c):
    weight = 6 / abs(c).sum(1)
    j = np.array([m["gain"][2, 310] for m in base])
    words = np.array([m["word"][2, 105, -1] for m in base])
    cuts = groups(words)
    if j[0] != 0:
        raise ValueError("calibration")

    def col(q, k, t):
        return np.stack([m[k][t - 1] for m in q])

    def trace(q):
        return complex_pair(col(q, "rate", 4))

    # Allow the earlier distant pulse to affect only ring 151 in this set.
    # Use only one no-transfer background difference for calibration.
    ref = complex_pair(alt[0]["rate"][3, 151] - base[0]["rate"][3, 151])
    angles = j[:, None] * ALPHA
    predicted = ref * np.exp(1j * angles)
    rival = ref * np.exp(-1j * angles)
    shadow = -weight[151] * ((predicted - ref).real.sum(1)) / 5
    # Now unmask the rest.
    shift = trace(alt) - trace(base)
    observed = shift[:, 151]
    mixed = shift - shift[0]
    total = -(mixed.real.sum(2) @ weight) / 5

    def kinetic(key):
        def read(q):
            return (
                col(q, "close", 3)
                if key == "close"
                else (col(q, "lo", 4) + col(q, "hi", 4)) / 2
            )

        a, b = read(alt), read(base)
        return ((a - b) * (a + b)).sum(1) / 12

    peak = norm(total)
    # Predict the even real interaction from the odd imaginary response.
    odd = (observed[j == 1][0] - observed[j == -1][0]) / 2
    signed = weight[151] * float(np.tan(ALPHA / 2) @ odd.imag) / 5
    result = dict(
        calibration=np.column_stack([ref.real, ref.imag]).tolist(),
        forecast=crossed(shadow, cuts),
        measured=crossed(total, cuts),
        closing=crossed(kinetic("close"), cuts),
        opening=crossed(kinetic("opening"), cuts),
        odd_predicts_exchange=signed,
        mixed=total.tolist(),
        peak=peak,
        lower_bound=peak / 4,
        trace_error=norm(predicted - observed),
        reverse_error=norm(rival - observed),
        additive_error=norm(ref - observed),
        cost_error=norm(total - shadow),
        other_contact=norm(shift[:, CONTACT[:-1]]),
        outside=norm(np.delete(mixed, 151, axis=1)),
        resolved=peak > 1e-9,
    )
    return result


def report(replay=False):
    data = list(run.read(replay))
    base = data[:8]
    head = json.loads(base[0]["header"].item())
    mesh, d, c, sites, choices = geometry(head)
    if max(choices, key=lambda e: abs(standard(base[0])[e])) != 408:
        raise ValueError("wrong edge")
    rows = []
    for i, dose in enumerate(run.STEPS[1:], 1):
        alt = data[8 * i : 8 * (i + 1)]
        rows_checks = []
        for a, b in zip(base, alt, strict=True):
            z = standard(a)
            z[408] *= 1 + dose
            np.testing.assert_allclose(z, standard(b), rtol=0, atol=1e-13)
            np.testing.assert_allclose(
                a["lo"][0] + a["hi"][0], b["lo"][0] + b["hi"][0], rtol=0, atol=1e-13
            )
            rows_checks.append(history(a, b, d, sites, np.asarray(head["faces"])))
        counts = {name: sum(r[name] for r in rows_checks) for name in rows_checks[0]}
        use = all(
            counts[name] == 8 for name in ("direct", "lab", "word", "gain", "winners")
        )
        result = compare(base, alt, c) if use else None
        rows.append(dict(d=dose, matched=counts, eligible=use, result=result))
    return dict(
        candidates=choices,
        remote_homes=mesh.pair[408].tolist(),
        min_home_steps=int(sites[mesh.pair[408]].min()),
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
