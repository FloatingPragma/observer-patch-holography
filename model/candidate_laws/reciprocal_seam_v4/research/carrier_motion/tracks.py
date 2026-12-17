"""Forecast free detections from ranges and single contacts. Check monitored paths."""

import json
from itertools import combinations, pairwise

import numpy as np
from scipy.linalg import expm

from .flight import TICKS, apparatus, guide, normal_launch, spectrum
from .registration import GUIDE
from .survey import exchange, ranges, read, recover


def one_contact():
    # Prepare one colour to the left of a vacancy. The field is one
    # before the swap and zero afterwards. Measure transfer and relative
    # phase through projections on two coherent exchange references.
    from ...dynamics import Sector

    s = Sector([(152, 288)], {152: 1, 288: 0}, [1])
    a, b = s.evolve(1)
    return [
        float(abs(b) ** 2),
        float(abs(a + b) ** 2 / 2),
        float(abs(a - 1j * b) ** 2 / 2),
    ]


def gates(x, errors, raw, visits):
    # If every single contact is a mean of two unit readings, no jump
    # can exceed one. A connected five-site release needs four edges.
    dist = ranges(x)
    possible = [
        (i, j) for i, j in combinations(range(5), 2) if dist[i, j] <= 1 + errors
    ]
    assert len(possible) == 4
    p, r, h = raw
    # Global phase removed. Detuning reverses under interchange.
    c = r - 0.5 + 1j * (h - 0.5)  # conjugate(a)*b
    assert abs(abs(c) ** 2 - p * (1 - p)) < 1e-12
    ratio = (1 - p) / c  # a/b
    # The ratio of the active transfer amplitude to an idle amplitude
    # requires the common phase. Infer it on the shortest branch from
    # the calibrated root of the exchange and measured detuning.
    g = np.pi / 4
    d = g * (r - 0.5) / p
    # (right price - left price)/2. The tag on left costs more.
    w = np.hypot(g, d)
    transfer = 1j * np.exp(-1j * g) * g * np.sin(w) / w
    active = transfer * np.array([[ratio, 1], [1, -ratio.conjugate()]])
    assert np.allclose(active.conj().T @ active, np.eye(2))
    # Inactive links supply a relative price for markers to their left.
    mats = []
    for u, v in sorted(possible, key=lambda e: visits[e]):
        a = np.eye(5, dtype=complex)
        a[np.ix_([u, v], [u, v])] = active
        for i, j in possible:
            if (i, j) != (u, v):
                a[: i + 1] *= np.exp(2j * d)
        a[:u] *= np.exp(1j * d)
        a[v + 1 :] *= np.exp(-1j * d)
        mats.append(a)
    return mats


def monitored(origin, n):
    # Keep the colour, read only presence. An entry contains an
    # unnormalised vector for the three colours of the detected marker.
    systems = [apparatus(origin, c) for c in (1, 2, 3)]
    ids = [
        [
            next(i for i, w in enumerate(s.words) if w[s.owners.index(j)] == c)
            for j in GUIDE
        ]
        for c, s in enumerate(systems, 1)
    ]
    layers = [
        np.stack(
            [
                expm(-1j * s._generator(layer))[np.ix_(order, order)]
                for s, order in zip(systems, ids, strict=True)
            ]
        )
        for layer in systems[0].layers
    ]
    ref = normal_launch(spectrum())
    ray = np.linalg.eigh(ref)[1][:, -1]
    histories = {(GUIDE.index(origin),): ray}
    for t in range(n):
        new = {}
        for path, v in histories.items():
            for dest, amps in enumerate(layers[t % len(layers)][:, :, path[-1]].T):
                if np.any(abs(amps) > 1e-13):
                    new[path + (dest,)] = v * amps
        histories = new
    prob = {}
    for path, v in histories.items():
        q = np.vdot(v, v).real
        assert abs(np.vdot(v, ref @ v).real / q - 1) < 1e-12
        prob[path] = float(q)
    assert abs(sum(prob.values()) - 1) < 1e-12
    return prob


def run():
    records = read()
    a, da, _, _ = recover(records, 152)
    b, _, _, _ = recover(records, 153)
    # The frame is determined by delivered colours. One address sets the offset.
    rot = exchange(records, 152, 153)
    off = b[0] - a[0] @ rot
    raw = one_contact()
    visits = {
        e: q for e, q in zip(pairwise(range(5)), guide()["priorities"], strict=True)
    }
    mats = gates(a, 0.0005, raw, visits)
    runs = {}
    for sender in (152, 153):
        bank = records["origins"][str(sender)]
        position = np.eye(5)[GUIDE.index(sender)]
        free = [position]
        forecast = [position]
        for t in range(TICKS):
            u = mats[t % len(mats)]
            free.append(u @ free[-1])
            forecast.append(abs(u) ** 2 @ forecast[-1])
        free = abs(np.array(free)) ** 2
        forecast = np.array(forecast)
        measured = np.array(bank["terminal_probability"])
        np.testing.assert_allclose(free, measured, atol=1e-12, rtol=0)
        earliest = [int(np.flatnonzero(col > 1e-12)[0]) for col in free.T]
        assert earliest == [bank["stations"][str(i)]["first"] for i in GUIDE]
        n = max(earliest)
        paths = monitored(sender, n)
        terminal = np.zeros(5)
        path_error = 0
        velo_error = 0
        flux_error = 0
        first = {}
        fields = np.array(guide_fields(sender))
        for path, prob in sorted(paths.items()):
            terminal[path[-1]] += prob
            expected = np.prod(
                [abs(mats[t % 4][j, i]) ** 2 for t, (i, j) in enumerate(pairwise(path))]
            )
            path_error = max(path_error, abs(prob - expected))
            # The local electric read is one to the right of a single
            # colour and zero to its left. Compare successive records.
            el = fields[list(path)]
            xa = a[path[0]] + (el[0] - el) @ da
            xb = b[list(path)]
            flux_error = max(flux_error, np.max(abs(xa @ rot + off - xb)))
            velo_error = max(
                velo_error, np.max(abs(np.diff(xa, axis=0) @ rot - np.diff(xb, axis=0)))
            )
            if path[-1] != path[0] and abs(path[-1] - path[0]) == 4:
                assert not first
                first = {
                    "addresses": [GUIDE[i] for i in path],
                    "probability": prob,
                    "field": el.tolist(),
                    "position_B": xb.round(11).tolist(),
                    "velocity_A": np.diff(xa, axis=0).round(11).tolist(),
                }
        assert np.max(abs(terminal - forecast[n])) < 1e-12
        runs[str(sender)] = {
            "support": earliest,
            "paths_at_first_far": len(paths),
            "first_far": first,
            "position_discrepancy": float(flux_error),
            "velocity_discrepancy": float(velo_error),
            "max_path_probability_error": float(path_error),
            "monitored_terminal": terminal.round(13).tolist(),
            "free_terminal": measured[n].tolist(),
            "max_free_probability_error_through_29": float(
                np.max(abs(free - measured))
            ),
            "free_versus_monitored_TV_at_first_far": float(
                abs(terminal - measured[n]).sum() / 2
            ),
            "tv_at_29": float(abs(forecast[-1] - measured[-1]).sum() / 2),
        }
    return {"isolated_transfer_plus_phase": raw, "runs": runs}


def guide_fields(sender):
    s = apparatus(sender, 1)
    return [
        list(
            s.fluxes[
                next(i for i, w in enumerate(s.words) if w[s.owners.index(j)] == 1)
            ]
        )[::-1]
        for j in GUIDE
    ]


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
