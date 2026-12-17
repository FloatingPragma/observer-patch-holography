"""A disjoint charge reading after a monitored source placement on a v5 guide."""

import argparse
import json
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path

import numpy as np
from flint import acb, acb_mat, arb, ctx
from model.candidate_laws.reciprocal_seam_v5 import dynamics as law

from .. import boundary, records

HERE = Path(__file__).resolve().parent
ROUTE = records.ROUTES[3]
X, B, Y, Z, D = ROUTE
ORDER = tuple(sorted(ROUTE))
FREE = tuple(sorted((B, X, Y, Z)))
EDGES = ((X, B), (Y, Z), (Y, X))
PAIRS = ((Y, D), *EDGES)
TOL = 2e-12
Q = law.Q


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def registered():
    data = records.read()
    archive = boundary.route(data, ROUTE)
    check(archive["labels"] == [1, 3, 6, 6, 0], "wrong route preparation")
    check(archive["dependency_ranks_YD_YZ_XB_YX"] == [1, 7, 6, 8], "wrong order")
    boundary.fixed_inventory([archive], data)
    return archive


def primary(seed):
    """Prepared Z vacancy and oriented Y→Z field. D is stopped after the opener."""
    labels = {X: 1, B: 3, Y: 6, Z: 0, D: 0}
    visits = tuple((ORDER.index(i), ORDER.index(j)) for i, j in PAIRS)
    return law.primary([labels[k] for k in ORDER], visits, (0, 0, seed, 0))


def condition(state, seed, lower, moved, lost=False):
    """Select public signatures only, retaining distinct private tapes through release."""
    out = {}
    for (word, flux, tape), amp in state.items():
        if flux[0] != (0 if lower else 3):
            continue
        # Incoming load on Y's side at Y-X tells who moved at Y-Z.
        if tape[3][2] != (0 if moved else 1):
            continue
        if law.LOADS[word[ORDER.index(X)]] != int(not lost):
            continue
        key = tuple(word[ORDER.index(k)] for k in FREE), flux[1:], tape
        check(key not in out, "history collision")
        out[key] = amp
    prob = sum(abs(a) ** 2 for a in out.values())
    check(abs(prob - (1 / 8 if moved else 1 / 4)) < 1e-14, "selection probability")
    states = {(w, f) for w, f, _ in out}
    check(len(states) == 1, "unresolved release preparation")
    w, f = next(iter(states))
    expected = {B: 3, X: 1, Y: 5 if lower else 4, Z: 0}
    if moved:
        expected[Y], expected[Z] = expected[Z], expected[Y]
    if lost:
        expected[Y], expected[X] = expected[X], expected[Y]
    check(
        w == tuple(expected[k] for k in FREE)
        and f == (0, seed + 3 * int(moved and lower), int(lost)),
        "selected arm",
    )
    return {k: v / prob**0.5 for k, v in out.items()}, F(prob).limit_denominator(32)


def probabilities(state, layers):
    """One fresh sharp stop per comparison. The actual receiver is B."""
    active = tuple((FREE.index(i), FREE.index(j)) for i, j in EDGES)
    result = []
    for n in layers:
        changed = law.release(state, active, n)
        out = law.distribution(changed)
        for w, links in out:
            check(links[0] == 1 - Q[w[FREE.index(B)]], "receiver electric reading")
        p = sum(v for (w, _), v in out.items() if Q[w[FREE.index(B)]] == 1)
        result.append(p)
    return np.array(result)


def local_word(state):
    w, f, _ = next(iter(state))
    return tuple(w[FREE.index(k)] for k in (B, X, Y, Z)), f


def pair_probability(d):
    g = arb.pi() / 4
    t = (g * g + (d / 2) ** 2).sqrt()
    return (g * t.sin() / t) ** 2


def second(seed, moved, lower):
    """Closed-form probability for the first source-sensitive B reading."""
    a = pair_probability(arb(1) / 108)
    b = pair_probability(arb(16 if lower else 1) / 108)
    p = pair_probability(arb((seed + 3) ** 2 - seed**2) / 108) if lower else arb(1) / 2
    return 1 - ((1 - p) * a * a + p * b * b if moved else p * a * a + (1 - p) * b * b)


def certify(seed, lower, word, parking=False, erase=False):
    """Independent interval exponential on all permutations. No simulator matrix used."""
    words = sorted(permutations((3, 1, 5 if lower else 4, 0)))
    check(len(set(words)) == 24, "labels must be distinct")
    size = len(words)
    basis = {w: i for i, w in enumerate(words)}
    # Along B--X--Y--Z, fix charge minus outward flux at every owner.
    ext = (1, 1, (-3 if lower else 0) - seed, seed)

    def operation(links):
        matrix = acb_mat(size, size)
        for j, w in enumerate(words):
            q = [Q[k] - r for k, r in zip(w, ext, strict=True)]
            check(sum(q) == 0, "boundary charge")
            potential = 0 if erase else q[0] ** 2 + (q[0] + q[1]) ** 2 + q[3] ** 2
            matrix[j, j] = acb(0, -arb(potential) / 108)
            for i in links:
                a = list(w)
                a[i], a[i + 1] = a[i + 1], a[i]
                k = basis[tuple(a)]
                matrix[j, j] -= acb(0, arb.pi() / 4)
                matrix[k, j] += acb(0, arb.pi() / 4)
        return matrix.exp()

    first = operation((0, 2))
    middle = operation(()) if parking else operation((1,))
    v = acb_mat([[int(w == word)] for w in words])
    result = []
    for n in range(5):
        v = (first if n % 2 == 0 else middle) * v
        p = sum(abs(v[j, 0]) ** 2 for j, w in enumerate(words) if Q[w[0]] == 1)
        check(p.rad() < arb("1e-32"), "loose interval")
        result.append(p)
    return result


def run_arm(seed, lower, moved):
    state, weight = condition(primary(seed), seed, lower, moved)
    word, fields = local_word(state)
    work = F(fields[1] ** 2 - seed**2, 18)
    p = probabilities(state, range(1, 6))
    exact = certify(seed, lower, word)
    for a, b in zip(exact, p, strict=True):
        check(abs(a - float(b)) < TOL, "interval and native disagreement")
    check(exact[2].overlaps(second(seed, moved, lower)), "two-step formula")
    check(
        exact[0].contains(1) and exact[1].contains(1) and exact[2].overlaps(exact[3]),
        "local contact count",
    )
    check(
        all(a.contains(1) for a in certify(seed, lower, word, parking=True)),
        "broken bridge",
    )
    sector = law.Sector(EDGES, dict(zip((B, X, Y, Z), word, strict=True)), fields)
    receipt = {
        "selection": str(weight),
        "release_BXYZ": list(word),
        "flux_XB_YZ_YX": list(fields),
        "work": str(work),
        "B_colour_probability": [round(float(exact[k]), 13) for k in (0, 2, 4)],
    }
    return receipt, exact, sector


def run_pair(seed, lower):
    a, x, f = run_arm(seed, lower, False)
    b, y, g = run_arm(seed, lower, True)
    check(
        f.exterior == g.exterior and f.layers == g.layers == ((0, 1), (2,)),
        "different generator sector",
    )
    for s in (f, g):
        check(len(s.words) == 24, "orbit")
    check(
        dict(zip(f.words, f.fluxes, strict=True))
        == dict(zip(g.words, g.fluxes, strict=True)),
        "different link sector",
    )
    state, lost_weight = condition(primary(seed), seed, lower, True, lost=True)
    check(lost_weight == F(1, 8), "lost branch")
    w, _ = local_word(state)
    lost = certify(seed, lower, w)
    for real, num in zip(lost, probabilities(state, range(1, 6)), strict=True):
        check(abs(real - float(num)) < TOL, "lost branch replay")
    full = [(y[i] + lost[i]) / 2 - x[i] for i in (0, 2, 4)]
    check(
        full[0].overlaps(-pair_probability(arb(1) / 108) / 2),
        "unscreened first arrival",
    )
    delta = [y[i] - x[i] for i in (0, 2, 4)]
    if not lower:
        check(all(v.contains(0) for v in delta), "silent label control")
    else:
        control = [
            certify(seed, True, tuple(t["release_BXYZ"]), erase=True) for t in [a, b]
        ]
        check(
            all((i - j).contains(0) for i, j in zip(*control, strict=True)),
            "field removal",
        )
    return {
        "opening_YZ": seed,
        "lower": lower,
        "hold": a,
        "exchanged": b,
        "B_change_without_X_selection": [round(float(v), 13) for v in full],
        "dP_B": [round(float(v), 13) for v in delta],
    }, delta


def result():
    archived = registered()
    with ctx.workprec(160):
        positive, d1 = run_pair(0, True)
        negative, d2 = run_pair(-3, True)
        silent, _ = run_pair(0, False)
        check(
            d1[1].overlaps(d2[1]) and arb("-0.000000574") < d1[1] < arb("-0.000000573"),
            "common early response",
        )
        check(
            arb("0.01294") < d1[2] < arb("0.01295")
            and arb("0.05367") < d2[2] < arb("0.05368"),
            "held response",
        )
        det = d1[1] * d2[2] - d2[1] * d1[2]
        check(det < arb("-2e-8"), "singular responses")
        return {
            "manifest_sha256": records.PIN,
            "archive": archived,
            "scope": "isolated matched follow-up, prepared vacancy at Z",
            "local_B_release_contacts": [1, 2, 3],
            "matched_layers": [1, 3, 5],
            "contrasts": [positive, negative, silent],
            "first_common_shift": round(float(d1[1]), 13),
            "mixed_equal_sign_weights_third_change": round(
                float((d1[2] + d2[2]) / 2), 13
            ),
            "determinant": round(float(det), 15),
            "native_tolerance": TOL,
            "independent_arb_bits": 160,
        }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(result(), indent=2, allow_nan=False) + "\n"
    if args.write:
        (HERE / "receipt.json").write_text(raw)
    else:
        check(raw == (HERE / "receipt.json").read_text(), "stale evidence")
    print("Source and remote colour responses verified.")
