"""Certified ground and fragment work on two independently enrolled ten-owner paths."""

import argparse
import gzip
from collections import deque
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from math import lcm, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix, diags, kron
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import cg, eigsh, spsolve

from .measure import profile, require, WORDS

HERE = Path(__file__).resolve().parent
PAIRING = ((0, 2), (1, 4), (3, 5))


def tableaux(shape):
    rows = []

    def add(used, contents):
        if len(contents) == sum(shape):
            rows.append(tuple(contents))
            return
        for i, size in enumerate(shape):
            j = used[i]
            if j < size and (i == 0 or j < used[i - 1]):
                counts = used.copy()
                counts[i] += 1
                add(counts, [*contents, j - i])

    add([0] * len(shape), [])
    return rows


@lru_cache(None)
def colour_matrices(shape):
    tabs = tableaux(shape)
    n = sum(shape)
    dim = len(tabs)
    D = lcm(*(abs(tab[i + 1] - tab[i]) for tab in tabs for i in range(n - 1))) if n > 1 else 1
    whole = []
    symmetric = []
    change = np.ones(dim)
    links = []
    for i in range(n - 1):
        S = np.zeros((dim, dim), dtype=np.int64)
        T = np.zeros((dim, dim))
        for a, tab in enumerate(tabs):
            d = tab[i + 1] - tab[i]
            S[a, a] = D // d
            T[a, a] = 1 / d
            if abs(d) > 1:
                other = (*tab[:i], tab[i + 1], tab[i], *tab[i + 2 :])
                b = tabs.index(other)
                S[a, b] = D + D // d
                T[a, b] = sqrt(1 - 1 / d**2)
                links.append((a, b, sqrt((1 - 1 / d) / (1 + 1 / d))))
        require(np.array_equal(S @ S, D * D * np.eye(dim, dtype=int)), "Incorrect tableau involution")
        for j, A in enumerate(whole):
            require(
                np.array_equal(S @ A @ S, A @ S @ A) if j == i - 1 else np.array_equal(S @ A, A @ S),
                "Incorrect permutation relation",
            )
        whole.append(S)
        symmetric.append(T)
    seen = {0}
    while len(seen) < dim:
        prev = len(seen)
        for a, b, ratio in links:
            if a in seen and b not in seen:
                change[b] = change[a] * ratio
                seen.add(b)
        require(len(seen) > prev, "Disconnected colour basis")
    for S, T in zip(whole, symmetric):
        require(np.max(abs(S / D - change[:, None] * T / change[None, :])) < 1e-11, "Wrong metric")
    return whole, symmetric, change, D


def check_native_character():
    """Check the five-dimensional module on every physically permuted colour word."""
    _, _, V, *_ = profile.make_registers(False)
    idx = {w: i for i, w in enumerate(WORDS)}
    whole, _, _, D = colour_matrices((2, 2, 2))
    first = tuple(range(6))
    todo = deque([(first, np.eye(5, dtype=object), 1)])
    seen = {first}
    while todo:
        perm, m, scale = todo.popleft()
        moved = [idx[tuple(w[j] for j in perm)] for w in WORDS]
        native = int(np.sum(V * V[moved]))
        require(144 * int(np.trace(m)) == scale * native, "A native permutation character differs")
        for i, S in enumerate(whole):
            nxt = (*perm[:i], perm[i + 1], perm[i], *perm[i + 2 :])
            if nxt not in seen:
                seen.add(nxt)
                todo.append((nxt, m @ S, scale * D))
    require(len(seen) == 720, "Incomplete six-colour comparison")
    return len(seen)


def placements(width, nc, nl, nu):
    words = []
    for cs in combinations(range(width), nc):
        spare = sorted(set(range(width)) - set(cs))
        for ls in combinations(spare, nl):
            for us in combinations(sorted(set(spare) - set(ls)), nu):
                words.append(
                    tuple(1 if i in cs else 5 if i in ls else 4 if i in us else 0 for i in range(width))
                )
    return words


def rank_swap(i, j, matrices):
    m = np.eye(len(matrices[0]))
    for r in [*range(i, j), *range(j - 2, i - 1, -1)]:
        m = m @ matrices[r]
    return m


@lru_cache(None)
def ground(width, shape, nl, nu, electric, detector=False, export_ray=False):
    nc = sum(shape)
    S, T, change, D = colour_matrices(shape)
    dim = len(change)
    words = placements(width, nc, nl, nu)
    loc = {w: i for i, w in enumerate(words)}
    diag = np.zeros(len(words), dtype=np.int64)
    weights = np.zeros((len(words), max(nc - 1, 0)), dtype=np.int64)
    rr = []
    cc = []
    coeff = []
    for i, w in enumerate(words):
        q = np.array([1 if v == 1 else -3 if v == 5 else 0 for v in w])
        F = np.cumsum(q)[:-1]
        diag[i] = electric * (F @ F)
        for j, (a, b) in enumerate(zip(w, w[1:])):
            if a == b == 1:
                weights[i, w[:j].count(1)] += 1
            elif a != b:
                y = (*w[:j], b, a, *w[j + 2 :])
                rr.append(i)
                cc.append(loc[y])
                coeff.append(-9)
                diag[i] += 9
    space = coo_matrix(
        (coeff, (rr, cc)), shape=(len(words), len(words)), dtype=np.int64
    ).tocsr() + diags(diag, dtype=np.int64)
    ident = np.eye(dim, dtype=np.int64)
    integer = kron(space, D * ident, format="csr")
    orth = kron(space, ident.astype(float), format="csr")
    for k, (s, t) in enumerate(zip(S, T)):
        weights_k = diags(9 * weights[:, k], dtype=np.int64)
        integer += kron(weights_k, D * ident - s, format="csr")
        orth += kron(weights_k, ident - t, format="csr")
    integer.eliminate_zeros()
    off = integer - diags(integer.diagonal(), dtype=np.int64)
    off.eliminate_zeros()
    require(
        np.all(off.data < 0) and connected_components(off, directed=False, return_labels=False) == 1,
        "Positive ground not certified",
    )
    if len(words) * dim < 64:
        e, vec = eigh(orth.toarray(), subset_by_index=[0, 0])
    else:
        e, vec = eigsh(orth, k=1, which="SA", tol=1e-14, v0=np.ones(orth.shape[0]))
    state = vec[:, 0]
    if state.sum() < 0:
        state = -state
    pos = (state.reshape(-1, dim) * change).ravel()
    denom = 18 * D
    centre = round(float(e[0] / 18) * 10000)
    lower, upper = centre - 2, centre + 2
    ones = np.ones(orth.shape[0])
    tiled = np.tile(change, len(words))
    # Positive supersolution certifies a lower bound by diagonal similarity and
    # Gershgorin. A numerical solve only proposes the integer witness.
    shifted = (orth - diags(ones * (18 * lower / 10000), format="csr")).tocsc()
    rhs = ones / tiled
    if len(rhs) > 16000:
        start = state * (state @ rhs) / (e[0] - 18 * lower / 10000)
        solution, flag = cg(shifted, rhs, x0=start, rtol=1e-9, atol=0)
        require(flag == 0, "Positive supersolution solver failed")
    else:
        solution = spsolve(shifted, rhs)
    lower_trial = tiled * solution
    row_norm = int(np.max(np.asarray(abs(integer).sum(axis=1))))

    def integral_ray(trial):
        ray = np.rint(1e12 * trial / np.max(trial)).astype(np.int64)
        require(row_norm * int(np.max(abs(ray))) < 2**63, "Unsafe matrix product")
        return ray

    z = integral_ray(lower_trial)
    require(min(z) > 0, "Lower trial is not positive")
    hz = integer @ z
    require(
        all(10000 * int(a) >= lower * denom * int(b) for a, b in zip(hz, z)),
        "Integer supersolution misses the lower bound",
    )
    # Use the detailed-balance metric for an exact variational upper bound.
    weights_1 = [Fraction(1 / (v * v)).limit_denominator(10000) for v in change]
    scale = lcm(*(v.denominator for v in weights_1))
    metric = np.array([int(v * scale) for v in weights_1], dtype=np.int64)
    require(
        all(np.array_equal(metric[:, None] * s, (metric[:, None] * s).T) for s in S),
        "Metric does not symmetrize every colour contact",
    )
    upper_z = integral_ray(pos)
    if detector and width == 12:
        trial_path = HERE / ("neutral-ray.i64.gz" if nl == 2 else "charged-ray.i64.gz")
        if export_ray:
            trial_path.write_bytes(gzip.compress(upper_z.astype("<i8").tobytes(), mtime=0))
        else:
            upper_z = np.frombuffer(gzip.decompress(trial_path.read_bytes()), dtype="<i8")
        require(
            upper_z.shape == pos.shape and row_norm * int(np.max(abs(upper_z))) < 2**63,
            "Incorrect frozen witness size or scale",
        )
    upper_hz = integer @ upper_z
    weights_full = np.tile(metric, len(words))
    num = sum(int(g) * int(x) * int(y) for g, x, y in zip(weights_full, upper_z, upper_hz))
    den = denom * sum(int(g) * int(x) ** 2 for g, x in zip(weights_full, upper_z))
    require(den > 0 and 10000 * num <= upper * den, "Integer Rayleigh bound exceeds interval")
    result = {"basis_dimension": len(z), "certified_energy_1e4": [lower, upper]}
    if detector or (nc == 6 and nl + nu == 2 and width == 10):
        prob = (state.reshape(-1, dim) ** 2).sum(axis=1)
        compact = [
            i
            for i, w in enumerate(words)
            if max(j for j, v in enumerate(w) if v) - min(j for j, v in enumerate(w) if v)
            == nc + nl + nu - 1
        ]
        P = np.eye(dim)
        for i, j in PAIRING:
            P = P @ (np.eye(dim) - rank_swap(i, j, T)) / 2
        require(
            np.max(abs(P @ P - P)) < 1e-12 and abs(np.trace(P) - 1) < 1e-12, "Wrong three-pair effect"
        )
        cstate = state.reshape(-1, dim)
        result["computed_connected_probability_millionths"] = round(float(prob[compact].sum()) * 1e6)
        result["computed_fixed_pair_probability_millionths"] = round(
            float(np.sum((cstate @ P) ** 2)) * 1e6
        )
        result["uniform_placement_connected"] = str(Fraction(len(compact), len(words)))
        if detector:
            # Exactly the rational variational ray used in the upper energy test.
            # Compose the three parity projectors in the rational colour basis.
            ident = np.eye(dim, dtype=object)
            rational = ident.copy()
            for i, j in PAIRING:
                trans = ident.copy()
                for k in [*range(i, j), *range(j - 2, i - 1, -1)]:
                    trans = trans @ (S[k].astype(object) * Fraction(1, D))
                rational = rational @ ((ident - trans) * Fraction(1, 2))
            require(np.array_equal(rational @ rational, rational), "Bad exact pair projector")
            pd = lcm(*(Fraction(x).denominator for x in rational.flat))
            ip = np.array(pd * rational, dtype=np.int64)
            rows = upper_z.reshape(-1, dim)
            require(
                int(np.max(abs(rows))) * int(np.max(np.sum(abs(ip), axis=1))) < 2**63,
                "Pair projection may overflow",
            )
            projected = rows @ ip.T
            squared = sum(int(z) ** 2 * int(g) for row in projected for z, g in zip(row, metric))
            pass_rate = Fraction(squared * denom, pd * pd * den)
            per_million = 10**6 * pass_rate
            result["variational_ray_pair_probability_millionths"] = [
                per_million.numerator // per_million.denominator,
                -(-per_million.numerator // per_million.denominator),
            ]
            require(0 <= pass_rate <= 1, "Invalid normalized pair probability")
            if width == 12:
                result["trial_i64_sha256"] = sha256(upper_z.astype("<i8").tobytes()).hexdigest()
                from .joint import charge_and_colour

                result["joint_charge_colour"] = charge_and_colour(
                    words, rows, projected, metric, pd, nl
                )

    return result


def spectator_identity():
    """Forget the upper weak tag, with every possible home for the tag retained."""
    from collections import Counter

    full = placements(10, 6, 1, 1)
    daughter = set(placements(10, 6, 1, 0))

    def forget(w):
        return tuple(0 if a == 4 else a for a in w)

    def swap(w, k):
        return (*w[:k], w[k + 1], w[k], *w[k + 2 :])

    def prefix_flux(w):
        return tuple(np.cumsum([1 if a == 1 else -3 if a == 5 else 0 for a in w]))

    fibres = Counter(forget(w) for w in full)
    require(set(fibres) == daughter and set(fibres.values()) == {3}, "Incomplete tag fibres")
    for w in full:
        bare = forget(w)
        require(prefix_flux(w) == prefix_flux(bare), "Tagged electric work differs")
        for k in range(9):
            require(
                forget(swap(w, k)) == swap(bare, k), "Tag forgetful map does not commute with exchange"
            )
            # An adjacent colour swap has the same rank on both paths. All
            # remaining swaps permute placements with the identity colour action.
            if w[k] == w[k + 1] == 1:
                require(
                    bare[k : k + 2] == (1, 1) and w[:k].count(1) == bare[:k].count(1),
                    "Different colour representation on the tagged contact",
                )
    return {
        "charged_placements": len(full),
        "daughter_placements": len(daughter),
        "tag_homes_per_daughter": 3,
        "intertwined_contacts": 9,
        "standalone_neutral_spectator_floor": 0,
        "charged_minus_daughter_threshold_exact": 0,
    }


def acquire(archive):
    if archive is not None:
        path = profile.rings.enroll(archive)
        saved = json.loads((profile.rings.HERE / "closed-enrollment.json").read_bytes())
        require(path == saved, "Enrollment changed")
    characters = check_native_character()
    sources = {}
    for label, nl, nu in [("neutral", 2, 0), ("charged", 1, 1)]:
        full = ground(10, (2, 2, 2), nl, nu, 1)
        eight = ground(8, (2, 2, 2), nl, nu, 1)["certified_energy_1e4"]
        old = json.loads((HERE / "readings.json").read_bytes())[label]["joined_line_energy_1e4"]
        require(max(old[0], eight[0]) <= min(old[1], eight[1]), "Native eight-site check differs")
        channels = []
        for c in [0, 3]:
            l = c // 3
            if l > nl:
                continue
            for u in range(nu + 1):
                if c + l + u == 0:
                    continue
                shapes = (
                    [((), (2, 2, 2), "weak spectator")]
                    if c == 0
                    else [((1, 1, 1), (1, 1, 1), "two singlets"), ((2, 1), (2, 1), "two octets")]
                )
                for sl, sr, name in shapes:
                    left = ground(10, sl, l, u, 1)
                    right = ground(10, sr, nl - l, nu - u, 1)
                    total = [
                        x + y
                        for x, y in zip(left["certified_energy_1e4"], right["certified_energy_1e4"])
                    ]
                    channels.append(
                        {
                            "left_colours": c,
                            "left_lower": l,
                            "left_upper": u,
                            "sector": name,
                            "left": left,
                            "right": right,
                            "sum_1e4": total,
                        }
                    )
        sources[label] = {
            "complete": full,
            "electric_parked": ground(10, (2, 2, 2), nl, nu, 0),
            "eight_site_calibration_1e4": eight,
            "channels": channels,
        }
    return {
        "manifest_sha256": profile.rings.MANIFEST,
        "release": "20261203-electric-seams-v1",
        "protocol_sha256": sha256((HERE / "FREE_FRAGMENTS.md").read_bytes()).hexdigest(),
        "target": profile.rings.TARGET,
        "reference": profile.rings.REFERENCE,
        "native_permutation_characters": characters,
        "spectator_identity": spectator_identity(),
        "sources": sources,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = acquire(args.archive)
    path = HERE / "free-fragments.json"
    if args.write:
        path.write_text(json.dumps(data, indent=2) + "\n")
    else:
        require(data == json.loads(path.read_bytes()), "Free daughter energies differ")
    for name, r in data["sources"].items():
        print(name, r["complete"], [(x["sector"], x["sum_1e4"]) for x in r["channels"]])
