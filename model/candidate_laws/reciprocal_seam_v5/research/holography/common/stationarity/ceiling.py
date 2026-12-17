"""Field-word ceiling and anonymous-mixture tomography at 1104, v5 Level 202."""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import exp, log
from pathlib import Path

import numpy as np
from flint import acb, acb_mat, arb, arb_mat, ctx

from ..... import dynamics as law
from ..echo import acquire, solve

HERE = Path(__file__).resolve().parent
SEED = 20261217195
G = (7, 9, 10)
SENDER = 1104
CHARGE = 4
PICKS = (10, 11, 12)
COUNT = 8192
EPS = 5e-7
N = acquire.SHOTS


def preparation():
    """Verify the two echo contact panels and obtain first sharp labels from reports."""
    reg, banks = acquire.setup()
    root = acquire.HERE
    assert acquire.seal() == json.loads((root / "seal.json").read_text())
    train = json.loads((root / "train.json").read_text())
    assert json.loads(json.dumps(reg)) == train["registration"]
    recovered = solve.solve(reg, train["cohorts"]["matched"])["recovered"]
    assert recovered == banks["matched"]
    records = acquire.stream.read_verified(
        "catalogue/central.json", reg["records"], acquire.stream.ROOT
    )
    rows = {
        (row["depth"], *(x - acquire.BASE for x in row["owners"])): row
        for row in records
        if row["depth"]
    }
    contacts = [rows[e] for e in reg["order"]]
    initial = {}
    for (_, x, y), entry in zip(reg["order"], contacts, strict=True):
        for s, a, q in zip((x, y), entry["incoming"], entry["charges_in"], strict=True):
            label = next(j for j in range(7) if law.LOADS[j] == a and law.Q[j] == q)
            initial.setdefault(s, label)
    labels = tuple(initial[s] for s in reg["sites"])
    edges = [(reg["sites"].index(a), reg["sites"].index(b)) for _, a, b in reg["order"]]
    assert [reg["order"][i][1] for i in G] == [785, 1106, 1118]
    assert set(range(16)) - set(reg["trees"][0]) == {11, 15}
    return reg, labels, edges, contacts, tuple(recovered)


def choices(a, b):
    """Direct rational enumeration, with strict sign recorded separately from its coin."""
    d = law.LOADS[a] - law.LOADS[b]
    if d == 0:
        yield a, b, None, F(1)
    elif abs(d) == 1:
        lo, hi = (a, b) if d < 0 else (b, a)
        for coin, (u, v) in enumerate(((lo, hi), (hi, lo))):
            yield u, v, (coin, d), F(1, 2)
    else:
        assert abs(d) == 2
        for coin, (u, v) in product((0, 1), ((4, 5), (5, 4))):
            yield u, v, (coin, d), F(1, 4)


def enumerate_words(labels, edges):
    """Resolve all incoming loads, recorded outcomes and final fields before coarsening."""
    raw = {(labels, (), ()): F(1)}
    for i, j in edges:
        next_raw = {}
        for (w, f, tape), p in raw.items():
            a, b = w[i], w[j]
            for u, v, collar, weight in choices(a, b):
                word = list(w)
                word[i], word[j] = u, v
                links = f + (law.Q[u] - law.Q[a],)
                receipt = (i, j, law.LOADS[a], law.LOADS[b], collar)
                key = tuple(word), links, tape + (receipt,)
                assert key not in next_raw
                next_raw[key] = p * weight
        raw = next_raw
    actual = law.primary(labels, edges, [0] * len(edges))
    assert raw.keys() == actual.keys() and sum(raw.values()) == 1
    assert all(abs(abs(actual[k]) ** 2 - float(p)) < 1e-15 for k, p in raw.items())
    return raw


def guard(tape):
    return "".join(str(tape[k][2]) for k in G)


def analyse():
    reg, labels, edges, entries, observed = preparation()
    raw = enumerate_words(labels, edges)

    def marginal(f):
        return tuple(f[k] for k in reg["trees"][0])

    weights = Counter()
    groups = defaultdict(dict)
    for (w, f, tape), p in raw.items():
        weights[f] += p
        if marginal(f) != marginal(observed):
            continue
        assert sum(1 for *_, cl in tape if cl is not None and abs(cl[1]) == 1) == 11
        assert p == F(1, 2048)
        g = guard(tape)
        assert (tape[11][3] == 1) == (g == "222")
        assert tape[10][2] == int(g[2])
        assert g == "".join(str(law.LOADS[w[tape[k][0]]]) for k in G)
        assert g not in groups[f]
        groups[f][g] = p
    assert len(groups) == 4 and len(weights) == 432
    powers = [(f, p * COUNT) for f, p in sorted(weights.items())]
    assert all(n.denominator == 1 for _, n in powers)
    variants = []
    for j, b in product((0, 1), repeat=2):
        f = list(observed)
        f[11], f[15] = -3 * j, -4 * b
        f = tuple(f)
        assert set(groups[f]) == ({"122", "212", "221"} | (set() if j else {"222"}))
        d = len(groups[f])
        assert weights[f] == F(d, 2048)
        work = F(sum(x * x for x in f), 18)
        assert work == F(19, 18) + F(j, 2) + F(8 * b, 9)
        assert work == F(sum(f[k] ** 2 for k in reg["trees"][1]), 18)
        variants.append(
            {
                "j": j,
                "b": b,
                "fields": f,
                "guards": sorted(groups[f]),
                "d": d,
                "work": str(work),
            }
        )
    # Check the archived loads, outgoing charges and fields against an actual branch.
    archive = []
    for (w, f, t), p in raw.items():
        if f != observed or [list(e[2:4]) for e in t] != [
            e["incoming"] for e in entries
        ]:
            continue
        before = list(labels)
        for (i, k), e, (_, _, a, b, c) in zip(edges, entries, t, strict=True):
            assert [law.Q[before[h]] for h in (i, k)] == e["charges_in"]
            [(u, v)] = [
                (u, v)
                for u, v, coin, _ in choices(before[i], before[k])
                if coin == c and law.Q[u] - law.Q[before[i]] == e["flux"]
            ]
            before[i], before[k] = u, v
            assert [law.Q[u], law.Q[v]] == e["charges_out"]
            assert [law.LOADS[u], law.LOADS[v]] == e["outgoing"]
        assert tuple(before) == w
        archive.append(guard(t))
    assert archive == ["212"]
    projections = Counter(marginal(f) for f in weights)
    distribution = Counter(projections.values())
    assert distribution == {1: 24, 2: 116, 4: 44}
    return reg, {
        "manifest": reg["sha256"],
        "catalogue": reg["records"],
        "order": reg["order"],
        "sites": reg["sites"],
        "trees": reg["trees"],
        "labels": labels,
        "raw_records": len(raw),
        "terminal": len({(w, f) for w, f, _ in raw}),
        "words": [[f, int(n)] for f, n in powers],
        "denominator": COUNT,
        "early_multiplicity": {str(k): v for k, v in sorted(distribution.items())},
        "observed": observed,
        "archived_guard": archive[0],
        "variants": variants,
    }


def probabilities(reg, flux):
    """Independent interval transfer at sender visits 0..13, contrast 4, late tree."""
    slots, n = solve.calendar(reg, 1)
    children, first, _ = solve.paths(reg, 1, SENDER)
    assert min(i for i in first.values() if i) == n == 5
    v = {SENDER: arb(0)}
    gates = {}
    for x, items in children.items():
        for _, y, k, sign in items:
            v[y] = v[x] + arb(CHARGE * (CHARGE + 2 * sign * flux[k])) / 108
            gates[k] = x, y
    a = reg["sites"]
    u = acb_mat([[int(i == k) for i in a] for k in a])
    g = arb.pi() / 4
    for t in range(1, n + 1):
        step = acb_mat([[acb(0, -v[i]).exp() if i == k else 0 for i in a] for k in a])
        for k, s in slots.items():
            if s != t:
                continue
            x, y = gates[k]
            i, h = a.index(x), a.index(y)
            d = (v[y] - v[x]) / 2
            z = (g * g + d * d).sqrt()
            phase = acb(0, -(v[x] + v[y]) / 2 - g).exp()
            tau = acb(0, z.sin() / z)
            step[i, i] = phase * (z.cos() + tau * d)
            step[h, h] = phase * (z.cos() - tau * d)
            step[i, h] = step[h, i] = phase * tau * g
        u = step * u
    s = a.index(SENDER)
    vec = acb_mat([[int(i == SENDER)] for i in a])
    p = []
    remote = []
    for _ in range(14):
        vec = u * vec
        p.append(abs(vec[s, 0]) ** 2)
        remote.append(abs(vec[a.index(1118), 0]) ** 2)
    return p, remote


def frame(reg, variants):
    """Identify and independently check the binary-response frame on the four fields."""
    rows = [acquire.native(reg, 1, v["fields"], SENDER, CHARGE) for v in variants]
    rates = np.array([late for _, _, late in rows])
    first = np.array([[p for _, p in hits.values()] for hits, _, _ in rows])
    echo = np.array([[e[2] for e in hits.values()] for _, hits, _ in rows])
    corr = np.array([1, -1, -1, 1])
    assert np.max(np.abs(corr @ first)) < 1e-13
    assert np.max(np.abs(corr @ echo)) < 1e-13
    location = reg["sites"].index(SENDER)
    direct = rates[:, :, location].T
    checks = {}
    with ctx.workprec(160):
        tables, remote = zip(
            *(probabilities(reg, v["fields"]) for v in variants), strict=True
        )
        for case, probs in enumerate(tables):
            for t, p in enumerate(probs[9:]):
                assert abs(p - arb(float(direct[t, case]))) < arb("1e-12")
                direct[t, case] = float(p)
            assert abs(
                remote[case][-1] - arb(float(rates[case, -1, reg["sites"].index(1118)]))
            ) < arb("1e-12")
            rates[case, -1, reg["sites"].index(1118)] = float(remote[case][-1])

        def bracket(x):
            scale = 10**20
            lo = int((x * scale).floor().unique_fmpz())
            assert arb(lo) / scale < x < arb(lo + 1) / scale
            return [lo, lo + 1, scale]

        def component(series, vec):
            return sum(col[-1] * a for col, a in zip(series, vec, strict=True))

        z = (1, -1, -1, 1)
        w = (-7, -9, 16, 0)
        contrast = component(tables, z)
        assert contrast < arb("-0.14")
        shift = -component(tables, w) / (16 * contrast)
        other = component(remote, w) / 16 + shift * component(remote, z)
        assert arb("1.81") < shift < arb("1.82") and other > arb("0.024")
        checks["fixed_return"] = {
            "shift": bracket(shift),
            "remote_slope": bracket(other),
        }
        for picks, limit in (((4, 5, 6), 5400000), (PICKS, 68)):
            mat = arb_mat([[1] * 4] + [[col[t] for col in tables] for t in picks])
            det = mat.det()
            assert not det.contains(0)
            inv = mat.inv()
            bound = max(sum(abs(inv[i, j]) for j in range(4)) for i in range(4))
            assert bound < limit
            checks["/".join(map(str, picks))] = {
                "det": bracket(det),
                "norm_upper": limit,
            }
    held = json.loads((acquire.HERE / "held.json").read_text())["matched"][1][1][
        "later"
    ]
    existing = [row[location] for row in held]
    assert np.max(abs(np.array(existing) / N - direct[:, 3])) < EPS
    data = {
        "sender": SENDER,
        "tree": 1,
        "contrast": CHARGE,
        "visits": list(range(9, 14)),
        "interval_check": checks,
        "held_sha": acquire.stream.digest(acquire.HERE / "held.json"),
        "echo_held_11": existing,
        "joint_contrast_at_13": round(float(direct[-1] @ corr), 12),
    }
    return direct, rates[:, :, reg["sites"].index(1118)].T, data


def infer(counts, readings):
    """From terminal counts alone, recover arbitrary probabilities on the known support."""
    matrix = np.vstack([np.ones(4), np.array(counts) / N])
    est = np.linalg.solve(matrix, np.array([1.0, *(np.array(readings) / N)]))
    inv = float(np.linalg.norm(np.linalg.inv(matrix), np.inf))
    assert inv < 69 and min(est) > 0
    return est


def survey(reg, variants):
    rates, remote, data = frame(reg, variants)
    rng = np.random.default_rng(SEED)

    def measure(ps):
        n = rng.binomial(N, ps)
        assert np.max(abs(n / N - ps)) < EPS
        return n.tolist()

    fit = [t - 9 for t in PICKS]
    cal = measure(rates[fit])
    # A disjoint visit at the same leaf and a second receiver.
    reserve = np.vstack([rates[-1], remote[-1]])
    held_basis = measure(reserve)
    data.update(
        seed=SEED, trials=N, epsilon=EPS, basis=cal, reserve_basis=held_basis, fit=PICKS
    )
    d = np.array([v["d"] for v in variants])
    q = d / sum(d)
    corr = np.array([1, -1, -1, 1])
    equal_work = np.array([-7, -9, 16, 0]) / 16
    shift = -(rates[-1] @ equal_work) / (rates[-1] @ corr)
    equal_return = equal_work + shift * corr
    assert abs(rates[-1] @ equal_return) < 1e-13 and remote[-1] @ equal_return > 0.024
    assert (
        sum(
            F(int(c)) * F(v["work"])
            for c, v in zip((-7, -9, 16, 0), variants, strict=True)
        )
        == 0
    )
    cohorts = {}
    # Independent cohorts of public primary load reports, using the actual conditional counts.
    singles = np.array(
        [
            [sum(g == "222" for g in v["guards"]) / v["d"] for v in variants],
            [sum(g[2] == "1" for g in v["guards"]) / v["d"] for v in variants],
        ]
    )
    load_rng = np.random.default_rng(SEED + 1)
    for name, vec in (
        ("reference", 0 * corr),
        ("plus", corr),
        ("minus", -corr),
        ("same_work_plus", equal_work),
        ("same_work_minus", -equal_work),
        ("same_return_plus", equal_return / 4),
        ("same_return_minus", -equal_return / 4),
    ):
        r = q + vec / 16
        read = measure(rates[fit] @ r)
        predicted = infer(cal, read)
        assert np.max(abs(predicted - r)) < 138 * EPS
        hold = measure(reserve @ r)
        expect = np.array(held_basis) / N @ predicted
        # Sum-zero estimation error and four probabilities tighten this by a factor two.
        assert np.max(abs(expect - np.array(hold) / N)) < (2 * 138 + 2) * EPS
        log_error = np.max(abs(np.log(predicted / q)))
        counts = load_rng.binomial(N, singles @ r)
        prob_j = predicted[2] + predicted[3]
        load_estimate = np.array([(1 - prob_j) / 4, 1 / 4 + prob_j / 12])
        assert np.max(abs(counts / N - singles @ r)) < EPS
        assert np.max(abs(load_estimate - counts / N)) < 70 * EPS
        cohorts[name] = {
            "train": read,
            "held": hold,
            "recovered": np.round(predicted, 10).tolist(),
            "predicted_held": np.round(expect, 10).tolist(),
            "log_reference_error": round(float(log_error), 10),
            "predicted_singles_796_1118": np.round(load_estimate, 10).tolist(),
            "held_singles_796_1118": counts.tolist(),
        }
    data["cohorts"] = cohorts
    data["num_bounds"] = 5 + 12 + 8 + len(cohorts) * 7
    data["union_failure_bound"] = 2 * data["num_bounds"] * exp(-2 * N * EPS**2)
    assert data["union_failure_bound"] < 8e-14
    data["reference_error_bound"] = round(-log(1 - 138 * EPS / min(q)), 12)
    data["ceiling_nats"] = round(log(14), 12)
    data["predicted_contrast_nats"] = round(log(4 / 3), 12)
    return data


def study():
    reg, data = analyse()
    data["survey"] = survey(reg, data["variants"])
    return json.loads(json.dumps(data))


def main():
    out = study()
    path = HERE / "ceiling.json"
    if sys.argv[1:] == ["--write"]:
        path.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    elif sys.argv[1:]:
        raise ValueError("use --write or no arguments")
    else:
        assert out == json.loads(path.read_text())
    print(len(out["words"]), out["survey"])


if __name__ == "__main__":
    main()
