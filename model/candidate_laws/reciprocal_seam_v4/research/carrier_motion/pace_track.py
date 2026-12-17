"""One charge, two disjoint sets of reporters, five individual records.

The generator gives each party only its local nonzero electric bits and
its own private appointment codes. Each panel recovers dates by
the separate clock experiment. The law, the other reporters, and the
held positions and movement probabilities are absent from the reader.
"""

import hashlib
import json
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from math import log, sqrt

import numpy as np

from . import dial_clock as dc
from . import pace_frame as f
from .registration import HERE, digest

LOG = HERE / "pace_logs.json"
N = 4096
DATES = (19, 20, 21, 22, 23)


def load(stem):
    return json.loads((HERE / (stem + ".json")).read_bytes())


def generate():
    from . import axis_tapes as t
    from . import axis_words as w

    src, sector, start, seats = w.apparatus()
    clock = load("dial_clock")
    assert json.loads(json.dumps(src)) == clock["source"]
    # Project the complete charge-position record at the end of each
    # return. The six last local readings commute forward to this cut.
    # The coherent launch and all posterior position hits lie in the
    # uniform neutral fibres. Check with all 140 amplitudes.
    U = t.native_period()
    hit = seats == 1
    fibres = hit / np.sqrt(20)
    assert np.max(abs(fibres[:, 6] - start.sum(1) / np.sqrt(20))) < 1e-14
    A = U @ fibres
    assert np.max(abs(A - fibres @ (fibres.T @ A))) < 1e-13
    p = abs(np.linalg.matrix_power(U, 19) @ fibres[:, 6]) ** 2 @ hit
    T = abs(A.T) ** 2 @ hit
    # Deterministic replay of independent simulated categorical draws.
    rng = np.random.default_rng(12351923)
    positions = np.empty((N, 5), int)
    for k in range(5):
        F0 = p if k == 0 else T[positions[:, k - 1]]
        ranks = rng.random((N, 1))
        cdf = F0.cumsum(-1)
        assert abs(cdf[..., -1] - 1).max() < 1e-12
        positions[:, k] = (ranks >= cdf).sum(-1)
    fields = np.asarray(sector.fluxes)
    location = hit.argmax(axis=1)
    bits = np.array([fields[location == i][0] for i in range(7)]) != 0
    assert np.array_equal(bits[location], fields != 0)
    markets = []
    for indices in ((0, 2, 4), (1, 3, 5, 6)):
        bank = []
        for h in indices:
            r = clock["reports"][h]
            home = r["receiver"]
            assert home == src["holders"][h]
            code = {k: t for t, k in r["offsets"].items()}
            panels = {}
            for k in rng.permutation(5):
                words = []
                for peer in r["contact_word"]:
                    e = sector.edges.index(
                        (home, peer) if (home, peer) in sector.edges else (peer, home)
                    )
                    records = bits[positions[:, k], e]
                    words.append(np.packbits(records).tobytes().hex())
                panels[code[DATES[k]]] = words
            bank.append({"home": home, "local": panels})
        markets.append(bank)
    return {
        "source": src,
        "scope": "Simulated monitored release. Each hex string records a single local nonzero bit at each of 4096 trials, most significant bit first. Private appointment labels, contact order as in dial_clock. No endpoint labels per trial.",
        "copies": N,
        "launch": src["holders"][6],
        "teams": markets,
    }


def local_dates(clock):
    answers = {k: np.array(v) for k, v in clock["counts"].items()}
    return dc.synchronize(clock["contact_word"] * dc.WIDTH, answers)


def signature(names, edges, launch):
    """Compare with the six compartments cut off from the launch."""
    if (
        len(set(names)) != 7
        or len(edges) != 6
        or len({frozenset(e) for e in edges}) != 6
    ):
        raise ValueError("Expected each of six cuts exactly once")
    G = {v: set() for v in names}
    for a, b in edges:
        if a not in names or b not in names or a == b:
            raise ValueError("Unregistered contact")
        G[a].add(b)
        G[b].add(a)

    def component(avoid):
        frontier = [launch]
        seen = set()
        while frontier:
            i = frontier.pop()
            if i in seen:
                continue
            seen.add(i)
            frontier.extend(j for j in G[i] if {i, j} != avoid)
        return seen

    if len(component(set())) != 7:
        raise ValueError("Disconnected reports")
    return np.array([[v not in component(set(e)) for e in edges] for v in names], int)


def binary_tree(code, rows=tuple(range(7))):
    """Balanced decision tree from the six cuts alone."""
    if len(rows) == 1:
        return rows[0]
    k = max(
        range(code.shape[1]),
        key=lambda j: min(sum(code[i, j] == t for i in rows) for t in (0, 1)),
    )
    parts = [tuple(i for i in rows if code[i, k] == t) for t in (0, 1)]
    if not all(parts):
        raise ValueError("Indistinguishable placements")
    return {"ask": k, "children": [binary_tree(code, q) for q in parts]}


def one_answer(row, tree):
    cost = 0
    while isinstance(tree, dict):
        tree = tree["children"][row[tree["ask"]]]
        cost += 1
    return tree, cost


def decode(bank, clocks, names, launch):
    refs = {p["receiver"]: p for p in clocks}
    tape = []
    contacts = []
    days = None
    for channel in bank:
        h = channel["home"]
        info = local_dates(refs[h])
        tags = sorted(channel["local"], key=info["offsets"].__getitem__)
        dates = [info["offsets"][t] for t in tags]
        if days is None:
            days = dates
        if days != dates or len(dates) != 5 or np.any(np.diff(dates) != 1):
            raise ValueError("Local appointments disagree")
        if any(len(channel["local"][t]) != len(info["contact_word"]) for t in tags):
            raise ValueError("A cut is missing")
        for j, peer in enumerate(info["contact_word"]):
            contacts.append((h, peer))
            y = np.stack(
                [
                    np.unpackbits(
                        np.frombuffer(
                            bytes.fromhex(channel["local"][t][j]), dtype=np.uint8
                        )
                    )
                    for t in tags
                ],
                axis=1,
            )
            if y.shape != (N, 5):
                raise ValueError("Incomplete local record")
            tape.append(y)
    table = signature(names, contacts, launch)
    data = np.stack(tape, axis=2)
    # All five times are decoded separately. No use of legal transitions.
    tree = binary_tree(table)
    answers = [one_answer(r, tree) for r in table]
    assert [i for i, n in answers] == list(range(7)) and max(n for i, n in answers) == 3
    result = np.empty((N, 5), dtype=int)

    def read_branch(mask, q):
        if isinstance(q, int):
            result[mask] = q
        else:
            for t in (0, 1):
                read_branch(mask & (data[:, :, q["ask"]] == t), q["children"][t])

    read_branch(np.ones((N, 5), bool), tree)
    # Open the other three or four bits only to check the reconstruction.
    if not np.array_equal(table[result], data):
        raise ValueError("Held electric readings disagree")
    lost = []
    for j in range(6):
        hits = [
            (i, k)
            for i, k in combinations(range(7), 2)
            if np.array_equal(np.delete(table[i], j), np.delete(table[k], j))
        ]
        assert len(hits) == 1 and {names[i] for i in hits[0]} == set(contacts[j])
        lost.append([u + 1 for u in hits[0]])
    return result, {
        "reporters": [v["home"] for v in bank],
        "inferred_dates": days,
        "contacts": contacts,
        "tree": tree,
        "ambiguous_pair_if_missing": lost,
        "query_lengths": [n for i, n in answers],
    }


def reachability(source):
    """Visit all paths allowed by the actual services. No rate cutoff."""
    out = []
    for start in range(7):
        positions = {start}
        for layer in source["layers"]:
            before = positions.copy()
            for a, b in layer:
                pair = {(a or 7) - 1, (b or 7) - 1}
                if before & pair:
                    positions.update(pair)
        out.append(positions)
    return out


def domain(source):
    reachable = reachability(source)
    rows = [
        x
        for x in product(range(7), repeat=5)
        if all(j in reachable[i] for i, j in pairwise(x))
    ]
    return np.array(rows, dtype=int)


def probability(paths, record):
    """Rational forecast from two appointments only, including common denominators."""
    u = record["unit"]
    m = [record["joint"][0][i][i] for i in range(7)]
    pair = record["joint"][1]

    def bound(path, r):
        # First factor is the joint event, then three conditional events.
        a, b = path[:2]
        q = F(pair[a][b] + r, u)
        for i, j in pairwise(path[1:]):
            q *= F(pair[i][j] + r, m[i] - r)
        return q

    return [float(sum(bound(row, r) for row in paths.tolist())) for r in (-3, 3)]


def det(y):
    """Integer determinants, vectorized also for Python big integers."""
    a, b, c = y[:, 0], y[:, 1], y[:, 2]
    return (
        a[:, 0] * (b[:, 1] * c[:, 2] - b[:, 2] * c[:, 1])
        + a[:, 1] * (b[:, 2] * c[:, 0] - b[:, 0] * c[:, 2])
        + a[:, 2] * (b[:, 0] * c[:, 1] - b[:, 1] * c[:, 0])
    )


def normals(v):
    return np.stack(
        [(-1) ** j * det(np.delete(v, j, axis=1)) for j in range(4)], axis=1
    )


def classification(words, panel):
    xyz = np.asarray(panel["grid"])
    v = np.diff(xyz[words], axis=1)
    n = normals(v)
    rank3 = (n != 0).any(1)
    equal = n.sum(1) != 0
    repeat = np.array([len(set(row)) < 5 for row in words])
    forced = equal & repeat
    one_side = ((n.min(1) >= 0) | (n.max(1) <= 0)) & rank3
    assert not np.any(repeat & rank3 & ~equal)
    assert forced.sum() == (one_side & repeat).sum()
    assert not np.any((n.min(1) * n.max(1) > 0) & ~repeat)
    return equal, forced, one_side, n


def certificates(paths, record, measure, panel):
    """Check the worst-case three-dimensional test using integer minors.
    E is rounded up, measured distances stay rational throughout."""
    eq, forced, one_side, n = classification(paths, panel)
    # Project to successive differences of displacements. A row has
    # l1 norm at most 4, so a squared-range error e costs at most 24e.
    raw = f.measured(record, measure)
    den = 128 * record["range_trials"]
    d = np.array(raw * den, dtype=object)
    d = np.asarray([[int(x) for x in row] for row in d], dtype=object)
    B = np.diff(np.eye(7, dtype=int)[paths[eq]], n=2, axis=1).astype(object)
    grams = -(B @ d @ B.transpose(0, 2, 1)) * 10**6
    cut = 900 + 24 * 73
    grams -= 2 * den * cut * np.eye(3, dtype=object)
    first = grams[:, 0, 0]
    second = first * grams[:, 1, 1] - grams[:, 0, 1] ** 2
    third = det(grams)
    if min(first) <= 0 or min(second) <= 0 or min(third) <= 0:
        raise ValueError("A movement direction is unresolved")
    # Completeness for arbitrary durations. For a five-distinct-word
    # path the zero minor can have either sign under an admissible
    # perturbation. Move a suffix so only one step changes.
    xyz = np.asarray(panel["grid"])
    G = np.asarray(panel["metric_numerator"])
    count = 0
    for i in np.flatnonzero(one_side & ~forced):
        word = paths[i]
        assert len(set(word)) == 5
        z = xyz[word]
        # Determinants are affine for a change to a single step.
        for k, j, side in product(range(1, 5), range(3), (-1, 1)):
            shifted = z.copy()
            shifted[k:, j] += side
            next_n = normals(np.diff(shifted, axis=0)[None])[0]
            around = 10**8 * n[i] + (next_n - n[i])
            if around.min() < 0 < around.max():
                break
        else:
            raise AssertionError("No allowed sign change")
        count += 1
    # Bound ALL squared-distance changes after this 10^-8 translation,
    # also for contacts outside the path.
    assert max(abs(xyz[:, None] - xyz[None, :]).sum(-1).flat) <= 20
    assert abs(G).max() <= 10 * f.UNIT
    assert (2 * 20 * 10 * 10**8 + 10) * 10**6 < 5 * 10**16
    return {
        "equal": int(eq.sum()),
        "any_positive_durations": int(forced.sum()),
        "one_sign_on_exact_grid": int(one_side.sum()),
        "admissible_sign_changes": count,
        "min_shifted_determinant_numerator": str(min(third)),
        "gram_denominator": 2 * den * 10**6,
    }


def monitored(names, bank, clocks, launch, panel, paths, forecast):
    reporters = {channel["home"] for channel in bank}
    assert panel["home"] in reporters
    private = [q for q in clocks if q["receiver"] in reporters]
    sample, report = decode(bank, private, names, launch)
    eq, forced, _, _ = classification(sample, panel)
    valid = {tuple(row) for row in paths}
    if not all(tuple(row) in valid for row in sample):
        raise ValueError("Incompatible sequence of visits")
    allowance = sqrt(log(4 / 0.001) / (2 * N))
    for flag, key in [(eq, "equal"), (forced, "any_positive_durations")]:
        a, b = forecast[key]
        if not a - allowance <= float(flag.mean()) <= b + allowance:
            raise ValueError("Measured frequency outside the predictive allowance")
    X = np.array(panel["positions"])
    example = int(np.flatnonzero(forced)[0])
    observed = X[sample[example]]
    steps = np.diff(observed, axis=0)
    report.update(
        {
            "monitor_home": panel["home"],
            "equal_count": int(eq.sum()),
            "arbitrary_count": int(forced.sum()),
            "sample_sha256": hashlib.sha256(sample.astype("u1").tobytes()).hexdigest(),
            "observed_visits": int(sample.size),
            "first_arbitrary_example": {
                "trial_one_based": example + 1,
                "sites_one_based": (sample[example] + 1).tolist(),
                "positions": observed.tolist(),
                "vectors_per_return": steps.tolist(),
                "step_gram": (steps @ steps.T).tolist(),
                "third_singular_of_differences": float(
                    np.linalg.svd(np.diff(steps, axis=0), compute_uv=False)[-1]
                ),
            },
        }
    )
    return sample, report


def run():
    data = load("pace_logs")
    clock = load("dial_clock")
    times = load("dial_return")
    reference = load("pace_frame")
    calibration = f.read()
    src = data["source"]
    assert all(d["source"] == src for d in (times, reference, clock, calibration))
    assert data["copies"] == N
    possible = domain(src)
    cert = [
        certificates(possible, calibration, q, p)
        for q, p in zip(calibration["panels"], reference["panels"], strict=True)
    ]
    interpretations = [classification(possible, p) for p in reference["panels"]]
    equal, forced, *_ = interpretations[0]
    assert all(
        np.array_equal(a, b)
        for a, b in zip(interpretations[0][:3], interpretations[1][:3], strict=True)
    )
    forecast = {
        k: probability(possible[m], times["inputs"])
        for k, m in (("equal", equal), ("any_positive_durations", forced))
    }
    records = []
    surveys = []
    for p in reference["panels"]:
        (team,) = (v for v in data["teams"] if any(x["home"] == p["home"] for x in v))
        sample, report = monitored(
            src["holders"],
            team,
            clock["reports"],
            data["launch"],
            p,
            possible,
            forecast,
        )
        records.append(sample)
        surveys.append(report)
    if not np.array_equal(*records):
        raise ValueError("The reports disagree")
    assert not set(surveys[0]["reporters"]) & set(surveys[1]["reporters"])
    h = reference["common"]
    X, Y = [
        np.array(q["positions"])[r]
        for q, r in zip(reference["panels"], records, strict=True)
    ]
    err = X @ np.array(h["orthogonal"]) + np.array(h["translation"]) - Y
    return {
        "source": src,
        "logs_sha256": digest(LOG),
        "scope": "All reachable five-visit words after repeated charge measurements. The probability intervals use the separately calculated first and second appointment comparisons. No position assignment before measurement.",
        "paths": len(possible),
        "dimension_checks": cert,
        "forecast": forecast,
        "two_frequencies_sampling_allowance_999": sqrt(log(4 / 0.001) / (2 * N)),
        "receivers": surveys,
        "max_transformed_position_difference": float(
            np.linalg.norm(err, axis=-1).max()
        ),
        "max_transformed_step_difference": float(
            np.linalg.norm(np.diff(err, axis=1), axis=-1).max()
        ),
    }


if __name__ == "__main__":
    import sys

    print(
        json.dumps(
            generate() if "--sample" in sys.argv else run(), indent=1, allow_nan=False
        )
    )
