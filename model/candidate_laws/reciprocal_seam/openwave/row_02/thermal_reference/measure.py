"""Test the sharp home prior together with a cold field on three Level 202 loops."""

import argparse
from hashlib import sha256
import json
from math import acos, exp, prod
from pathlib import Path
import subprocess

import sympy as sp

from ..coherent_reference import measure as native
from ..light_balance.support import measure as support
from ..light_balance.support.phase import incidence

OUT = Path(__file__).with_name("readings.json")
BASE = 1553752000
PATH = [998, 665, 667, 666, 689]
HIGH = [(665, 998, 999), (666, 689, 691)]
LOW = [(665, 689, 999), (666, 691, 998)]


def run(collider=None):
    raw = support.OUT.read_bytes()
    data = json.loads(raw)
    source = data["source"]
    rows = list(native.columns())
    if collider is not None:
        assert support.archive(collider) == source
        wasm = subprocess.check_output(["node", native.HERE / "columns.mjs", collider])
        assert sorted(json.loads(wasm)) == sorted(rows)
    terms = {}
    for op, a, b, *out in rows:
        terms.setdefault((op, a, b), []).append(out)
    faces = [[x - BASE for x in f] for f in source["faces"]]
    sites = sorted(set(sum(faces, [])))
    links, c = incidence(faces)
    d = sp.Matrix([[int(i == x) - int(i == y) for x, y in links] for i in sites])
    assert d.shape == (13, 15) and d.rank() == 12 and not any(d * c)
    assert all(len(f) == 6 for f in faces) and c.T * c == 7 * sp.eye(3) - sp.ones(3)
    lift = d.T * (d * d.T + sp.ones(len(sites))).inv()

    # One representative colour per fixed colour reading. Marginalize the held half.
    choi = sp.eye(5) / sp.sqrt(5)
    marginal = choi * choi.H
    prior = [
        sp.Rational(1, 7),
        *(5 * p / 7 for p in marginal.diagonal()),
        sp.Rational(1, 7),
    ]
    assert prior == [sp.Rational(1, 7)] * 7

    def prepare(word):
        for x, y in links:
            a, b = word[x], word[y]
            assert terms["repair", a, b] == [[a, b, 0, None, None, 2]]
        q = sp.Matrix([native.Q[word[x]] for x in sites])
        e = lift * q
        assert d * e == q and not any(c.T * e)
        p = prod(prior[word[x]] for x in sites)
        return e, e.dot(e) / 36, p

    # Keep the charge spectators of the archived opening. Replace D,V by singles.
    home = {x: source["load_and_thirds"][str(x + BASE)] for x in sites}
    colours = {x for x, (_, q) in home.items() if q == 1}
    assert colours == {644, 666, 691, 996, 998, 1016}
    assert [home[x] for x in (664, 688, 999, 968)] == [[1, -3], [1, 0], [1, -3], [1, 0]]
    price, odds = {}, {}
    for a in (664, 688):
        for b in (999, 968):
            word = {x: int(x in colours) for x in sites}
            word.update({x: 5 if x in (a, b) else 4 for x in (664, 688, 999, 968)})
            _, price[a, b], odds[a, b] = prepare(word)
    gaps = [price[688, b] - price[664, b] for b in (999, 968)]
    ratio = odds[688, 999] * odds[664, 968] / (odds[664, 999] * odds[688, 968])

    def word_at(lower):
        return {x: 5 if x in lower else int(x != 644) for x in sites}

    def exchange(word):
        steps = list(zip(PATH, PATH[1:]))
        out = word.copy()
        w = sp.zeros(len(links), 1)
        for x, y in steps + steps[-2::-1]:
            ((out[x], out[y], delta, _, _, amp),) = terms["exchange", out[x], out[y]]
            assert amp == 2
            w[links.index(tuple(sorted((x, y))))] += delta if x < y else -delta
        return out, w

    pairs = []
    for high, low in zip(HIGH, LOW, strict=True):
        start, end = word_at(high), word_at(low)
        e, first, p = prepare(start)
        f, last, p2 = prepare(end)
        after, kick = exchange(start)
        assert after == end and exchange(end) == (start, -kick) and p == p2
        r = e + kick - f
        assert not any(d * r)
        # The sum of the three face columns has stiffness four. Its complement has seven.
        u = c * sp.ones(3, 1)
        slow = r.dot(u) ** 2 / u.dot(u)
        powers = [slow, r.dot(r) - slow]
        pairs.append((first, last, p, powers))
    assert pairs[0][2:] == pairs[1][2:]
    for x in sites:
        assert sorted(word_at(a)[x] for a in HIGH) == sorted(word_at(a)[x] for a in LOW)
    omega = [sp.sqrt(k - sp.Rational(k * k, 36)) for k in (4, 7)]
    powers = pairs[0][3]
    occupations = [float(v / (36 * w)) for v, w in zip(powers, omega, strict=True)]
    drop = sum(a - b for a, b, _, _ in pairs)
    principal = 3 * acos(1 - 4 / 18)
    assert drop > principal > float(omega[0])
    return {
        **{k: data[k] for k in ("release", "run", "manifest_sha256", "lead")},
        "support_sha256": sha256(raw).hexdigest(),
        "scope": "Sharp home prior on fresh copies. Matched c5 ground. No acquired counts.",
        "base": BASE,
        "faces": faces,
        "per_resolved_word": str(pairs[0][2]),
        "stationary_by_lower_pair": {f"{a},{b}": str(v) for (a, b), v in price.items()},
        "H_minus_A": list(map(str, gaps)),
        "prior_cross_ratio": str(ratio),
        "gibbs_log_ratio_per_beta": str(gaps[1] - gaps[0]),
        "path": PATH,
        "high_lowers": [list(a) for a in HIGH],
        "low_lowers": [list(a) for a in LOW],
        "high_stationary": [str(a) for a, _, _, _ in pairs],
        "low_stationary": [str(b) for _, b, _, _ in pairs],
        "joint_drop": str(drop),
        "stiffness": [4, 7, 7],
        "quantum_cost_by_stiffness": list(map(str, omega)),
        "slow_principal_frequency": round(principal, 12),
        "squared_residual_by_stiffness": list(map(str, powers)),
        "one_copy_occupations_by_stiffness": [round(q, 12) for q in occupations],
        "one_slow_on_first_only_given_high_ground": round(
            occupations[0] * exp(-2 * sum(occupations)), 12
        ),
        "joint_mean_field_change_given_high_ground": str(-drop + 2 * sum(powers) / 36),
        "rest_energy": None,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    text = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert text == OUT.read_text()
    else:
        OUT.write_text(text)
