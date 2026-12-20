"""L1 paired loop phases. Use verified settled deliveries only."""

import json
from pathlib import Path

import numpy as np

from ....unison_loom import reader
from ....unison_reply import packet
from ..refinement import acquire, later, ordinary, read

OUTPUT = Path(__file__).with_suffix(".json")
TARGET = 12


def incidence(mesh):
    """Signed dual circuit around each vertex, in the supplied orientation."""
    a = np.zeros((mesh.corners, len(mesh.pair)), int)
    for corners, ids, backwards in mesh.rings:
        a[corners[:, None], ids] = 1 - 2 * backwards
    return a


def phases(tape, gains, a):
    """Half the doublet determinant phase from delivered offers and closes."""
    lo, hi = tape["lo"][:4], tape["hi"][:4]
    x, z = (lo + hi) / 2, (lo - hi) / 2
    phi = -z[0] * np.sqrt((1 + 1 / (x[0] ** 2 + z[0] ** 2)) / 3) / 2
    out = []
    m = np.zeros_like(phi)
    for j, g in enumerate(gains[:4]):
        u = x[j] - m
        r = 1 + (1 + 2 * abs(m) - g**2 - 2 * m * g) / (u**2 + z[j] ** 2)
        m = tape["close"][j] - u * np.sqrt(r)
        phi -= m / 6
        if j >= 2:
            out.append(a @ phi)
    return out  # phases at writes four and five


def doublet(x):
    return x[..., 2] + 1j * x[..., 3]


def gain_from_phase(dz, phi, orientation):
    """The changed source gain is withheld here. Its magnitude is at most two."""
    if abs(dz) < 1e-10 or abs(orientation) != 1:
        raise ValueError("need a resolved source contrast on an incident edge")
    beta = np.angle(-(dz**2) * np.exp(-2j * phi))
    return float(-6 * orientation * beta)


def predict(data, edge, change):
    """Only ordinary inputs and a decoded source kick enter the forecast."""
    mesh = data.mesh
    state = ordinary.entrance(data, np.ones(len(mesh.pair), bool))
    for g in data.gains[:3]:
        state = ordinary.step(mesh, state, g)
    u, p = state
    source = reader.loops_and_gradient(mesh, u)[0]

    def next_read(links, momentum):
        links, _ = ordinary.step(mesh, (links, momentum), data.gains[3])
        return reader.loops_and_gradient(mesh, links)[0][TARGET]

    ref = next_read(u, p)
    shifted = u.copy()
    shifted[edge] = u[edge] @ np.diag(np.exp(change * reader.Y.diagonal() / 3))
    momentum = p.copy()
    momentum[edge] += change * reader.Y
    return next_read(shifted, momentum) - ref, source, ref


def phase_test(dz, phi, psi, ordinary_trace):
    """Two checks of pure phase rotation, one without a reference trace."""
    return dict(
        half_determinant_change=float(psi - phi),
        midpoint_real=float((dz * np.exp(-0.5j * (phi + psi))).real),
        modulus_change=float(abs(ordinary_trace + dz) - abs(ordinary_trace)),
    )


def compare(seed, edge, base, trial):
    loop, _, changed, _ = read.match(base, trial, edge, 0, 3)
    info, t, h = base
    other, u, k = trial
    data = ordinary.inputs(info, t["lo"], t["hi"], t["lab"])
    mesh, g = data.mesh, data.gains
    a = incidence(mesh)
    ends = np.flatnonzero(a[:, edge])
    assert TARGET in info["faces"][8] and TARGET not in ends
    np.testing.assert_array_equal(np.flatnonzero(changed[2]), [edge])
    np.testing.assert_array_equal(loop[:3], 0)
    np.testing.assert_array_equal(np.flatnonzero(loop[3] > 1e-10), ends)
    delta = u["rate"][3] - t["rate"][3]
    phi, phi5 = phases(t, g, a)
    dz = doublet(delta)
    estimates = [gain_from_phase(dz[v], phi[v], a[v, edge]) for v in ends]
    # Use the lower numbered vertex even when both have a bridge into 12.
    forecast, source, ref = predict(data, edge, estimates[0])
    reverse, _, _ = predict(data, edge, -estimates[0])

    # Score against the reserved readings. Identify direct hits separately.
    q = ordinary.inputs(other, u["lo"], u["hi"], u["lab"]).gains
    psi, psi5 = phases(u, q, a)
    measured = u["rate"][4, TARGET] - t["rate"][4, TARGET]
    bridges = []
    for v in ends:
        for b in np.flatnonzero(a[v] * a[TARGET]):
            weight = -2 * a[v, b] / np.count_nonzero(a[v])
            pred = weight * (2 * delta[v, 1] - 3 * delta[v, 3]) / 5
            bridges.append(
                dict(
                    vertex=int(v),
                    bridge=int(b),
                    gains=[arr[3:5, b].tolist() for arr in (g, q)],
                    predicted_close_change=float(pred),
                    close_change=float(u["close"][3, b] - t["close"][3, b]),
                )
            )
    return dict(
        seed=seed,
        edge=edge,
        endpoints=ends.tolist(),
        decoded_gain_changes=estimates,
        gain_change=int(q[2, edge] - g[2, edge]),
        source_homes=mesh.pair[edge].tolist(),
        source_signs=[arr[2, mesh.pair[edge]].tolist() for arr in (h, k)],
        source_phase=[
            phase_test(dz[v], phi[v], psi[v], doublet(source[v])) for v in ends
        ],
        bridges=bridges,
        direct_changes=np.flatnonzero(changed[3] & (a[TARGET] != 0)).tolist(),
        predicted=forecast.tolist(),
        observed=measured.tolist(),
        max_error=float(max(abs(forecast - measured))),
        reversed_error=float(max(abs(reverse - measured))),
        target_phase=phase_test(
            doublet(measured), phi5[TARGET], psi5[TARGET], doublet(ref)
        ),
    )


def report():
    refs = {s: t for (s, e, _), _, t in acquire.load("aperture") if e == -1}
    rows = []
    for phase in ("later", "repeat"):
        for arm, _, trial in later.load(phase):
            seed, w, e, sign = arm if phase == "repeat" else (later.SEED, *arm)
            if w == 3 and sign == 0:
                rows.append(compare(seed, e, refs[seed], trial))
    return dict(
        receipts={
            name: packet.digest(acquire.paths(name)[0])
            for name in ("aperture", "later", "repeat")
        },
        rows=sorted(rows, key=lambda row: (row["seed"], row["edge"])),
    )


if __name__ == "__main__":
    OUTPUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
