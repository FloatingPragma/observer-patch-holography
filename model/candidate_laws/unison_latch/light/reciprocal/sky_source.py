"""First active close of L1 929. Test whole classes of common source responses."""

from collections import Counter
from math import log
from pathlib import Path
import json

import numpy as np
from scipy.linalg import eigvalsh

from . import regional, reservoir, sky_flux as sky

OUT = Path(__file__).with_suffix(".json")
PLACES = reservoir.POSITIONS
# Retrospective separating directions. All probabilities stay positive near zero.
DIRECTIONS = {
    "raw": np.array([-22 / 25, -3 / 25, 1 / 3, 1 / 3, 1 / 3]),
    "common": np.array([-4 / 3, 1 / 3, 1 / 3, 1 / 3, 1 / 3]),
    "matched": np.array([-13 / 5, 8 / 5, 2, 0, -1]),
}


def routes(mesh, tape, words):
    visits = tape["lab"][0]
    result = [() for _ in visits]
    idx = {tuple(p): e for e, p in enumerate(mesh.pair)}
    for a, b in sky.front._contacts(visits):
        e = idx[a, b]
        w = int(words[a, list(visits[a]).index(b)])
        changed = w // 27 != w // 3 % 3
        strict = w in (22, 58)
        token = (
            int(e),
            float(tape["lo"][0, e]),
            float(tape["hi"][0, e]),
            changed,
            strict,
        )
        result[a] += ((1, token),)
        result[b] += ((-1, token),)
        if changed:
            result[a], result[b] = result[b], result[a]
    return result


def audit_hands(cases):
    """Compare exact ordered lists of inputs, without comparing rounded amplitudes."""
    history = []
    sites = [0, 4, 8, 11, 12, 16]
    counts = []
    agreements = []
    indices = {k: j for j, k in enumerate(sites)}
    for j, (i, t, h, w, groups) in enumerate(cases):
        labels = (w[11, 0] == 40, w[4, 0] == 40)
        if labels != (j // 8 == 0, j // 8 == 1):
            raise ValueError("class not identified by two agreements")
        agreements.append(sum(map(int, labels)))
        pairs = routes(sky.current.layout(i), t, w)
        histories = [pairs[k] for k in sites]
        if any(token[-1] for row in histories for _, token in row):
            raise ValueError("a regional hand encountered a strict pair")
        history.append(histories)
        counts.append(h[0, sites] != 0)
        if j >= 24 and (
            history[j] != history[16 + j % 8]
            or not np.array_equal(counts[j], counts[16 + j % 8])
        ):
            raise ValueError("third class has a distinguishable hand")
    mask = np.array(counts).reshape(5, 8, -1)
    different = {}
    for k, idx in indices.items():
        different[str(k)] = [
            j
            for j in range(8)
            if mask[2, j, idx]
            and (not mask[0, j, idx] or history[j][idx] != history[j + 16][idx])
        ]
    return dict(
        homes=sites,
        first_word_agreements=np.array(agreements).reshape(5, 8).sum(1).tolist(),
        fires=mask.sum(1).tolist(),
        unmatched_C_against_A=different,
        B_total=int(mask[1].sum()),
        A_total=int(mask[0].sum()),
        unmatched_total=sum(map(len, different.values())),
    )


def mean_fields(info, tape):
    w = sky.read.words(info)
    mesh = sky.current.layout(info)
    gain = sky.front._gains(mesh, w, tape["lab"])
    return sky.meters(tape["lo"], tape["hi"], tape["close"], gain)[:-1]


def observed_scores(letters):
    """Expected reference surprisal at each of five placements."""
    counts = Counter(letters)
    values = np.array([-log(counts[x] / len(letters)) for x in letters])
    return values.reshape(5, 8).mean(1)


def panel_scores(cases, sites):
    """Include every shift to 21, 33 or 69 for each regional reading."""
    slot, _ = regional.radial.frames(cases[0][0])
    simple, panel, complete = [], [], []
    predicted = []
    for i, t, h, w, groups in cases:
        a, b, c = regional.reports(i, t, h, w, sites, slot)
        simple.append(a)
        panel.append(b)
        complete.append(c)
        signs = regional.hands(groups, sites)
        predicted.append({(b, k): v for k, v in signs.items()})
    if len(set(panel)) != 24 or any(
        predicted[j] != predicted[16 + j % 8] for j in range(24, 40)
    ):
        raise ValueError("sign forecast changed within third class")
    joint = Counter()
    for row in predicted:
        joint.update(row)
    calibrated = np.array(
        [
            -sum(z * log(joint[k] / len(cases)) for k, z in row.items() if z > 0)
            for row in predicted
        ]
    )
    return dict(
        words=observed_scores(simple),
        panel=observed_scores(panel),
        recorded=observed_scores(complete),
        calibrated=calibrated.reshape(5, 8).mean(1),
    )


def panel():
    cases = []
    drive, opening = [], []
    for arm, (i, t, h) in reservoir.load():
        w = sky.read.words(i)[0]
        place = PLACES[int(np.argmax(w[list(PLACES), 0] // 27))]
        if place != arm[0] or arm != reservoir.ARMS[len(cases)] or len(h) < 2:
            raise ValueError("need all controlled placements through write two")
        cases.append((i, t, h, w, regional.native.opening(i, t, h)))
        # The predictor is given only first-write contacts.
        mesh = sky.current.layout(i)
        f = sky.front._gains(mesh, w[None], t["lab"][:1])
        drive.append(sky.meters(t["lo"][:1], t["hi"][:1], t["close"][:1], f)[1])
        opening.append((t["lo"][1] + t["hi"][1]) / 2)
    drive, opening = np.stack(drive), np.stack(opening)
    err = opening - drive
    delta_error = float(np.max(abs(err - err[0])))
    if delta_error > 1e-9:
        raise ValueError(
            "second opening differs from the calibrated matched prediction"
        )
    entropy = {}
    for sites in ([4, 8, 11, 12], [0, 4, 8, 11, 12, 16]):
        for key, val in panel_scores(cases, np.array(sites)).items():
            entropy[f"{len(sites)}_{key}"] = val
    return (
        cases[0][0],
        drive.reshape(5, 8, -1),
        entropy,
        delta_error,
        audit_hands(cases),
    )


def grams(y):
    """Outer products on the two copies of each real angular representation."""
    rows = y.reshape(*y.shape[:-1], 2, 8)
    return {
        name: block @ block.swapaxes(-1, -2)
        for name, block in (("dipole", rows[..., :3]), ("quadrupole", rows[..., 3:]))
    }


def projectors(info):
    D, _ = sky.balance.design(info)
    C = sky.balance.loops(info, D)
    weighted = C / np.sqrt(abs(C).sum(axis=0) / 6)
    blocks = {}
    for name, op in (("gradient", D.T), ("curl", C), ("normalized", weighted)):
        values, cols = np.linalg.eigh(op @ op.T)
        blocks[name] = []
        for value in np.unique(values.round(6)):
            if value <= 0:
                continue
            indices = abs(values - value) < 1e-6
            if np.ptp(values[indices]) > 1e-10:
                raise ValueError("unresolved angular splitting")
            blocks[name].append((float(value), cols[:, indices]))
    for name in ("curl", "normalized"):
        basis = np.column_stack(
            [v for label in ("gradient", name) for _, v in blocks[label]]
        )
        np.testing.assert_allclose(basis @ basis.T, np.eye(len(C)), atol=1e-11)
    return blocks


def spectral_scores(samples, blocks):
    return {
        key: np.array([((samples @ v) ** 2).sum(-1).mean(1) for _, v in parts])
        for key, parts in blocks.items()
    }


def compare(samples, W, blocks, scores, v, hands):
    c = v[1]
    extra = (
        hands["unmatched_total"]
        + max(c, 0) * hands["B_total"]
        + max(-c, 0) * hands["A_total"]
    )
    worst = -log(3) + (extra / 8) * log(2)
    small = grams(samples @ W)
    angular = {}
    for key, rows in small.items():
        delta = np.einsum("i,ijk->jk", v, rows.mean(1))
        angular[key] = dict(matrix=delta.tolist(), eigenvalues=eigvalsh(delta).tolist())
    bands = {}
    for key, means in spectral_scores(samples, blocks).items():
        changes = means @ v
        bands[key] = dict(
            changes=changes.tolist(),
            minimum=float(changes.min()),
            prefix_minimum=float(np.cumsum(changes).min()),
        )
    slopes = {k: float(v @ y) for k, y in scores.items()}
    return dict(
        direction=v.tolist(),
        slopes=slopes,
        angular=angular,
        bands=bands,
        maximum_binary_slope=float(worst),
    )


def fitted_control(raw, blocks, scores):
    """Four hand-picked bands can interpolate four contrasts. No validation credit."""
    spectra = spectral_scores(raw, blocks)
    chosen = [("gradient", 0), ("gradient", 6), ("gradient", 12), ("curl", 4)]
    A = np.column_stack([spectra[k][j] for k, j in chosen])
    y = scores["4_words"]
    weights = np.linalg.solve(A[1:] - A[0], y[1:] - y[0])
    return dict(
        modes=[[k, blocks[k][j][0]] for k, j in chosen],
        weights=weights.tolist(),
        maximum_error=float(np.max(abs((A - A[0]) @ weights - (y - y[0])))),
    )


def natural():
    # Retrospective contrast on ONE ordinary history. No regional slopes are imported.
    _, seed, info, t = next(sky.inputs())
    if seed != 202612919:
        raise ValueError("wrong opening")
    m = mean_fields(info, t)
    W = sky.sky.instrument(info)[0]
    low = m @ W
    rows = grams(low)
    spectra = projectors(info)
    output = {}
    for a, b in [(5, 6), (13, 36)]:
        bounds = {}
        for k, G in rows.items():
            bounds[k] = eigvalsh(G[b - 1], G[a - 1]).tolist()
        # A single omitted band can defeat a two-band prediction.
        alternatives = {}
        for k, parts in spectra.items():
            changes = np.array(
                [
                    np.sum((m[b - 1] @ U) ** 2) - np.sum((m[a - 1] @ U) ** 2)
                    for _, U in parts
                ]
            )
            alternatives[k] = [
                [parts[j][0], float(changes[j])]
                for j in (np.argmin(changes), np.argmax(changes))
            ]
        output[f"{a}_to_{b}"] = dict(bounds=bounds, extremes=alternatives)
    return dict(
        seed=seed, retained_power=float(np.sum(low**2) / np.sum(m**2)), pairs=output
    )


def report():
    info, z, scores, err, hands = panel()
    W = sky.sky.instrument(info)[0]
    blocks = projectors(info)
    trials = {"raw": z, "common": z - z.mean((0, 1)), "matched": z - z.mean(0)}
    return dict(
        receipt=sky.packet.digest(reservoir.BOOK),
        places=list(PLACES),
        hands=hands,
        matched_error=err,
        intercept_miss=float(np.max(abs(z - z[0, 0]))),
        sources={
            k: compare(x, W, blocks, scores, DIRECTIONS[k], hands)
            for k, x in trials.items()
        },
        bands={
            k: [[val, u.shape[1]] for val, u in pieces] for k, pieces in blocks.items()
        },
        slopes={k: (v - v[0]).tolist() for k, v in scores.items()},
        raw_fit=fitted_control(z, blocks, scores),
        ordinary=natural(),
    )


if __name__ == "__main__":
    report_data = report()
    OUT.write_text(json.dumps(report_data, indent=2, allow_nan=False) + "\n")
