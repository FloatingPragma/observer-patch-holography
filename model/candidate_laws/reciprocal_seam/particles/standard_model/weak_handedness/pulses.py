"""Two compensating weak tensors and an ordered, charge-balanced probe."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import pi

import numpy as np

from model.experiments.joined_seam.current_epoch import oriented_cell_frames

from ..quark_channels import sheet
from ..quark_flavour.measure import Q, require

TOL = 2e-12


def intertwiners(data):
    """Find the internally allowed maps, then read the implemented ones."""
    # K has a basis indexed by missing colour with alternating signs.
    gates = sheet()[0]
    h = (gates - gates.conj().transpose(0, 2, 1)) / (2j * np.sin(pi / 6))
    matrices = {"absorb": [], "emit": []}
    for hp in h:
        c, w = hp[:3, :3], hp[3:, 3:]
        k = np.trace(c) * np.eye(3) - c.T
        q = np.kron(k, np.eye(2)) + np.kron(np.eye(3), w)
        d = k + np.trace(w) * np.eye(3)
        out = np.kron(q, np.eye(2)) + np.kron(np.eye(6), w)
        for key, source, target in (("absorb", q, q), ("emit", d, out)):
            matrices[key].append(
                np.kron(np.eye(len(source)), target)
                - np.kron(source.T, np.eye(len(target)))
            )
    eps = np.array([0, 1, -1, 0])[:, None]
    maps = {"emit": np.kron(np.eye(3), eps), "absorb": np.eye(6)}
    results = {}
    for key, rows in matrices.items():
        m = np.vstack(rows)
        z = maps[key].ravel(order="F")
        singular = np.linalg.svd(m, compute_uv=False)
        require(
            singular[-2] > 1e-3 and singular[-1] < TOL and np.linalg.norm(m @ z) < TOL,
            "One intertwiner",
        )
        wrong = z.copy()
        wrong[np.flatnonzero(z)[0]] *= -1
        if key == "emit":
            wrong = abs(z)
        require(np.linalg.norm(m @ wrong) > 0.1, "Wrong tensor")
        results[key] = {
            "unknowns": len(z),
            "rank": 35,
            "least_nonzero_singular_value": round(float(singular[-2]), 9),
            "wrong_tensor_residual": round(float(np.linalg.norm(m @ wrong)), 9),
        }
    # Inspect every auxiliary at a single adjacent contact, resolving operations.
    entries = {}
    for stock in (0, 6):
        ops = {}
        for op in ("withhold", "exchange", "repair"):
            viable = []
            for extra in range(7):
                terms = data[op][stock][extra]
                for term in terms:
                    left, right = term["left"], term["right"]
                    if left not in (4, 5):
                        continue
                    require(
                        Q[left] - Q[stock]
                        == term["changeThirds"]
                        == Q[extra] - Q[right],
                        "Compensating stock",
                    )
                    viable.append(
                        [extra, left, right, term["amplitudeHalves"], term["coin"]]
                    )
            ops[op] = viable
        entries[str(stock)] = ops
    require(
        entries["0"]["exchange"] == [[4, 4, 0, 2, None], [5, 5, 0, 2, None]],
        "Identity uptake",
    )
    require(
        entries["6"]["exchange"] == [[4, 4, 6, 2, None], [5, 5, 6, 2, None]],
        "Determinant exported as is",
    )
    for stock in ("0", "6"):
        require(not entries[stock]["withhold"], "Idle")
        require(
            sorted(entries[stock]["repair"])
            == sorted(
                [
                    [6 - int(stock), i, 9 - i, 1 if i == 4 else -1, k]
                    for i, k in product((4, 5), (0, 1))
                ]
            ),
            "Epsilon primary",
        )
    results["entries_aux_in_left_out_right_out_halves_coin"] = entries
    return results


def odd_probability(matrices, left=6, remember=False):
    """Sum the odd arm with all retained link, terminal charge and collar records."""
    # The strict pair components have weights +1/sqrt(2) and -1/sqrt(2)
    # after factoring out either common collar coin.
    arm = {(4, 5, Q[4] - Q[left], 0, ()): 1, (5, 4, Q[5] - Q[left], 0, ()): -1}
    for u in matrices:
        after = Counter()
        for (a, b, ab, ref, tags), z in arm.items():
            for i in (4, 5):
                shift = Q[i] - Q[a]
                keep = tags + (-shift,) if remember else ()
                key = i, b, ab, ref - shift, keep
                after[key] += z * u[i - 4, a - 4]
        arm = after
    require(abs(sum(abs(z) ** 2 for z in arm.values()) - 2) < TOL, "Norm")
    out = Counter()
    for (a, b, ab, ref, tags), z in arm.items():
        require(
            Q[a] + Q[b] + ref == -3 and ab - ref == Q[a] - Q[left],
            "Charge plus reference",
        )
        out[a, b, ab, ref, tags] += z
        out[b, a, ab + Q[b] - Q[a], ref, tags] -= z
    return float(sum(abs(z) ** 2 for z in out.values()) / 8)


def directional(mouths):
    frames = [np.array(m.evalf(), float).T for m in oriented_cell_frames()]
    v, w = [f / np.linalg.norm(f, axis=1, keepdims=True) for f in frames]
    gates = sheet()[0][:, 3:, 3:]
    require(
        np.max(np.abs(np.linalg.det(gates) - np.exp(-1j * pi / 6))) < TOL,
        "Weak determinant has one common phase",
    )
    proper = np.argmin(
        np.linalg.norm(np.roll(v, 1, axis=1)[:, None, :] - v, axis=2), axis=1
    )
    opposite = np.argmin(np.linalg.norm(v[:, None, :] + v, axis=2), axis=1)
    for axes in (v, w):
        require(
            np.allclose(axes[proper], np.roll(axes, 1, axis=1))
            and np.allclose(axes[opposite], -axes),
            "Axis controls",
        )
    c, s = np.cos(pi / 12), np.sin(pi / 12)

    @cache
    def p(order, reverse_turn=False, remember=False, left=6):
        pulses = [gates[k].conj().T if reverse_turn else gates[k] for k in order]
        return odd_probability(pulses, left, remember)

    def sign(d):
        return 0 if abs(d) < TOL else (1 if d > 0 else -1)

    def determinants(order):
        return tuple(float(np.linalg.det(x[list(order)])) for x in (v, w))

    for length in range(3):
        for order in product(range(12), repeat=length):
            require(abs(p(order) - p(order[::-1])) < TOL, "Short reversal")
    counts = Counter()
    for order in permutations(range(12), 3):
        dv, dw = determinants(order)
        counts[sign(dv), sign(dw)] += 1
        dots = sum(w[i] @ w[j] for i, j in combinations(order, 2))
        scalar = c**3 - c * s**2 * dots + s**3 * dw
        turn = p(order)
        require(abs(turn - scalar**2) < TOL, "Three-axis formula")
        rotated = tuple(proper[list(order)])
        mirrored = tuple(opposite[list(order)])
        for check in [p(rotated), p(mirrored, True), p(order, left=0)]:
            require(abs(turn - check) < TOL, "Chart and service controls")
        reverse = p(order[::-1])
        require(
            sign(turn - reverse) == sign(dw) and abs(p(mirrored) - reverse) < TOL,
            "Order sign",
        )
        require(
            abs(p(order, remember=True) - p(order[::-1], remember=True)) < TOL,
            "Copied shifts",
        )
    slots = Counter()
    for _, ports in mouths.values():
        order = tuple(ports)
        dv, dw = determinants(order)
        slots[sign(dv), sign(dw)] += 1
        require(sign(p(order) - p(order[::-1])) == sign(dw), "Registered order")
    require(
        sum(counts.values()) == 1320 and sum(slots.values()) == 53, "Direction census"
    )

    def reading(order):
        dv, dw = determinants(order)
        return {
            "order": order,
            "det_v": round(dv, 9),
            "det_w": round(dw, 9),
            "odd": round(p(order), 9),
            "reverse": round(p(order[::-1]), 9),
            "shifts_copied": round(p(order, remember=True), 9),
        }

    return {
        "odd_no_pulses": p(()),
        "proper": proper.tolist(),
        "opposite": opposite.tolist(),
        "signs_v_w_all": {str(k): n for k, n in sorted(counts.items())},
        "signs_v_w_enrolled": {str(k): n for k, n in sorted(slots.items())},
        "direct_centres": {str(i): reading(tuple(mouths[i][1])) for i in (0, 4, 9)},
        "controls": [reading(order) for order in [(0, 1, 6), (0, 1, 8)]],
    }
