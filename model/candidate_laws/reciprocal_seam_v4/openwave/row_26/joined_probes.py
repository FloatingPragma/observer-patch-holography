"""Two charged diagnostics on one registered v4 tree, with joint colour inputs."""

from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
import json
from pathlib import Path

import numpy as np
from flint import fmpz_mat

from ... import dynamics
from . import flag_history as h

n = h.trials.n
OUT = Path(__file__).with_suffix(".json")
LABELS = "HGIDCFBA"
EDGES = ("CB", "CD", "GI", "DG", "GH", "BF", "BA")
FLUX = (-3, 0, -1, -3, -1, -1, -1)
PAIRS = tuple(map("".join, combinations(LABELS, 2)))
PARTITIONS = tuple(
    a for a in product(range(7), repeat=3) if sum(a) == 6 and a[0] >= a[1] >= a[2]
)
BIN = (1 / 18, -1 / 9)
STOPS = 48
MARKS = tuple(i for i in range(8, STOPS + 1) if i % 4 < 2)
HOLD = 3  # square at the ninth stopping mark
MODES = [*range(1, 41), 42]


@cache
def registration():
    raw = json.loads(n.reg.OUT.read_bytes())
    n.reg.verify(raw)
    origin = json.loads(n.OUT.read_bytes())
    assert origin["manifest_sha256"] == n.reg.DIGEST
    names = origin["holders"]
    rows = {r["offset"]: r for r in raw["records"]}
    priority = []
    for a, b in EDGES:
        row = rows[names[a]]
        i, slot = next(
            (i, s) for i, s in enumerate(row["slots"]) if s["neighbour"] == names[b]
        )
        assert row["offers"] >> i & slot["other_offers"] >> slot["reply"] & 1
        assert slot["rank"] == slot["reverse"]
        priority.append(slot["rank"])
    assert priority == [4, 5, 9, 10, 11, 15, 26]
    return names, priority


@cache
def sector(counts):
    names, _ = registration()
    colours = np.repeat([1, 2, 3], counts).tolist()
    labels = dict(
        zip([names[a] for a in LABELS], (*colours[:3], 5, 5, *colours[3:]), strict=True)
    )
    tree = dynamics.Sector([(names[a], names[b]) for a, b in EDGES], labels, FLUX)
    assert not any(tree.exterior)
    words = np.asarray(tree.words)[:, [tree.owners.index(names[a]) for a in LABELS]]
    launch = np.flatnonzero((words[:, 3] == 5) & (words[:, 4] == 5))
    code = (words[launch][:, [0, 1, 2, 5, 6, 7]] - 1) @ 3 ** np.arange(5, -1, -1)
    sort = np.argsort((words == 5) @ (-(2 ** np.arange(7, -1, -1))), kind="stable")
    assert len(words) == len(PAIRS) * len(launch)
    return tree, launch, code, sort


@cache
def singlet():
    """Reference and cosine and sine directions, prior to changing the two probes."""
    w, words, *_ = n.basis()
    (a, b), _, den = n.preparation()
    real, imag = n.powers()
    gram = w.T @ w
    inv = np.rint(np.linalg.inv(gram) * 360).astype(int)
    assert np.array_equal(gram @ inv, 360 * n.EYE)
    right = fmpz_mat(inv.tolist())
    matrices = []
    for z, t in ((a, real), (b, imag)):
        numerators = [z] + [42 * x - x.trace() * n.EYE.astype(object) for x in t[MODES]]
        matrices.append([fmpz_mat(x.tolist()) * right for x in numerators])
    scales = [42 * 360 * den] + [42**2 * 360 * n.DEN] * len(MODES)
    indices = [n.LABELS.index(x) for x in "HGIFBACDE"]
    code = words[:, indices] @ 3 ** np.arange(8, -1, -1)
    lookup = np.zeros((729 * 27, 42), dtype=int)
    lookup[code] = w
    return lookup.reshape(729, 27, 42), matrices, scales


def inputs(code):
    """Four independent coin pairs, the true six-colour marginal and 41 derivatives."""
    ca, cb = divmod(code, 27)
    ends = [h.EYE / 27 + t * h.D60 / 60 for t in BIN]
    states = [a[np.ix_(ca, ca)] * b[np.ix_(cb, cb)] for a, b in product(ends, repeat=2)]
    lookup, matrices, scales = singlet()
    blocks = [fmpz_mat(w.tolist()) for w in lookup[code].transpose(1, 0, 2) if w.any()]

    # Sum over the same discarded CDE word on both sides before conversion.
    def project(matrix, den):
        result = sum(
            (w * matrix * w.transpose() for w in blocks), fmpz_mat(len(code), len(code))
        )
        return np.array(result.tolist(), dtype=float) / float(den)

    joint = [
        project(a, den) + 1j * project(b, den)
        for a, b, den in zip(*matrices, scales, strict=True)
    ]
    return np.stack([*states, *joint])


def steps(tree, cut=False):
    """Factor each matching into two-word updates and idle link phases."""
    g = dynamics.RATE
    price = np.array(tree.fluxes, dtype=float) ** 2 / dynamics.PHASE_DENOMINATOR
    for layer in tree.layers:
        active = [k for k in layer if not (cut and EDGES[k] == "CD")]
        idle = np.exp(
            -1j * price[:, [k for k in range(len(EDGES)) if k not in active]].sum(1)
        )
        ops = []
        for k in active:
            partner = tree.swaps[k]
            e = price[:, k]
            x = (e - e[partner]) / 2
            v = np.hypot(g, x)
            phase = np.exp(-1j * (g + (e + e[partner]) / 2))
            sin = np.sin(v) / v
            ops.append(
                (
                    partner,
                    (phase * (np.cos(v) - 1j * x * sin))[:, None],
                    (phase * (1j * g * sin))[:, None],
                )
            )
        yield idle[:, None], ops


def apply(op, u):
    idle, ops = op
    u = idle * u
    for perm, a, b in ops:
        u = a * u + b * u[perm]
    return u


@cache
def block_inputs(counts):
    return inputs(sector(counts)[2])


def panel(counts, cut, stops):
    tree, launch, code, sort = sector(counts)
    q = block_inputs(counts)
    d = len(launch)
    score = q.transpose(0, 2, 1).reshape(len(q), -1).T
    order = list(steps(tree, cut))
    u = np.zeros((len(sort), d), complex)
    u[launch] = np.eye(d)
    out = []
    for mark in range(stops + 1):
        t = u[sort].reshape(len(PAIRS), d, d)
        effects = t.conj().transpose(0, 2, 1) @ t
        r = effects.reshape(len(PAIRS), -1) @ score
        assert np.max(abs(r.imag)) < 1e-13
        out.append(r.real)
        if mark < stops:
            u = apply(order[mark % len(order)], u)
    return np.array(out) * len(set(permutations(counts)))


@cache
def simulate(cut=False, stops=STOPS):
    return sum(panel(c, cut, stops) for c in PARTITIONS)


def responses(raw):
    """Columns for the blank and its G, B, mixed changes, then actual preparations."""
    transform = np.array([[2 / 3, 1 / 3], [6, -6]])
    product = raw[..., :4] @ np.kron(transform, transform).T
    return np.concatenate([product[..., [0, 2, 1, 3]], raw[..., 4:]], axis=-1)


def marginal(values, observable):
    return np.einsum(
        "sij,i->sj", values, np.array([observable(pair) for pair in PAIRS])
    )


def signal(panel):
    """T and T squared. Each is read from the same P0 field outcome."""
    m = marginal(panel, lambda p: int("H" in p) - int("I" in p))
    v = marginal(panel, lambda p: ("H" in p) != ("I" in p))
    return np.stack([m, v], axis=1)


def switches():
    t = n.powers()[0][MODES]
    q = 42 * t - t.trace(axis1=1, axis2=2)[:, None, None] * n.EYE.astype(object)
    rows = []
    for a, b in (("GH", "GI"), ("BF", "AB")):
        op = h.trials.price.changed(a, b)
        rows.append([Fraction(int(np.sum(x * op.T)), 4 * 42**2 * n.DEN) for x in q])
    return np.array(rows)


def training(panel):
    taps = signal(panel)[list(MARKS)].reshape(2 * len(MARKS), -1)
    return np.delete(taps, HOLD, axis=0), taps[HOLD]


def nulls():
    return np.array(
        [[2766515, 72002320, 17128448, 0], [1888025, -41045072, 0, 6373376]]
    ).T / [91897283, 49306473]


def report():
    names, ranks = registration()
    x = responses(simulate())
    idle = responses(simulate(True, 9))
    rates = switches()

    def cols(y):
        # Ref, Y1 to Y4 and the two directions preserving both triples.
        modes = y[5:13:2]
        return [y[0], y[4], *modes, *(modes @ nulls())]

    def results(x):
        cd = marginal(x, lambda p: 4 * (1 - sum(a in p for a in "CBFA")))
        t = signal(x)
        return {
            "C5": cols(marginal(x, lambda p: "C" in p)[5]),
            "CD6": cols(cd[6]),
            "D7": cols(marginal(x, lambda p: "D" in p)[7]),
            "T8": cols(t[8, 0]),
            "T9": cols(t[9, 0]),
            "positive_P0_at_8": cols((t[8, 1] - t[8, 0]) / 2),
        }

    mat, held = training(x)
    return dict(
        release=n.reg.RELEASE,
        manifest_sha256=n.reg.DIGEST,
        holders={s: names[s] for s in LABELS},
        links=dict(zip(EDGES, ranks, strict=True)),
        initial_flux=FLUX,
        response_columns=["product", "joint", "Y1", "Y2", "Y3", "Y4", "null1", "null2"],
        joint=results(x),
        idle_bridge=results(idle),
        marks=MARKS,
        receiver="P0, first field write. T then T squared at each stop.",
        held_index=HOLD,
        columns=["joint"]
        + [("cos" if k % 2 else "sin") + str((k + 1) // 2) for k in MODES],
        unit=10 ** (-12),
        training=np.rint(mat[:, 4:] * 10**12).astype(int).tolist(),
        held=np.rint(held[4:] * 10**12).astype(int).tolist(),
        switch_slopes=[[str(y) for y in row] for row in rates],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=float) + "\n")
