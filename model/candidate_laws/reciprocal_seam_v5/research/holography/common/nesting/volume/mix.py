"""A measured exchange shift with fixed marginal fields and exit records."""

import json
from collections import Counter
from fractions import Fraction as Q
from math import log, pi

import numpy as np
from flint import arb, ctx

from . import read

# Add t to two words, subtract t from the other two. Hold conditional histories fixed.
SHIFT = {346: -1, 340: 1, 390: -1, 396: 1}
STEP = Q(1, 512)


def change(data, observation):
    weights, delta = Counter(), Counter()
    for w, line, prob, tangent in data:
        x = observation(w, line)
        weights[x] += prob
        delta[x] += tangent
    assert sum(weights.values()) == 1 and not sum(delta.values())
    assert all(v > abs(STEP * delta[x]) for x, v in weights.items())
    return weights, {x: p for x, p in delta.items() if p}


def symbol(k, f, line):
    return (line[2 * k : 2 * k + 2], f[k])


def exact_slope(weights, delta):
    """Derivative = log(numerator / denominator) / 12 on these cuts."""
    n = Q(1)
    for x, w in delta.items():
        assert (12 * w).denominator == 1
        n *= weights[x] ** int(-12 * w)
    return str(n)


def entropy(weights, delta, t):
    p = [
        arb(u.numerator) / u.denominator
        for x, v in weights.items()
        if (u := v + t * delta.get(x, 0))
    ]
    return -sum(z * z.log() for z in p)


def table(reg, words, rows):
    eligible = [i for i, f in enumerate(words) if f[4] == 3]
    total = {i: sum(w for _, _, w in rows[i]) for i in eligible}
    norm = sum(total.values())
    assert norm == 4096 and len(total) == 208
    data = []
    for i in eligible:
        for line, _, mass in rows[i]:
            assert line[22] == "1"
            data.append(
                (words[i], line, Q(mass, norm), Q(SHIFT.get(i, 0) * mass, total[i]))
            )
    assert all(not change(data, lambda f, r, k=k: f[k])[1] for k in range(16))
    u, v = change(data, lambda f, r: (symbol(7, f, r), symbol(11, f, r)))
    assert len(u) == 8 and set(u.values()) == {Q(1, 8)} and exact_slope(u, v) == "1"
    local = {}
    for k in (7, 11):
        p, d = change(data, lambda f, r, k=k: symbol(k, f, r))
        assert p["11", 0] == Q(1, 4) and d["11", 0] == Q(1, 12)
        assert exact_slope(p, d) == "3/2"
        gain = entropy(p, d, STEP) - entropy(p, d, Q(0))
        assert gain > 0
        active, rate = change(
            data,
            lambda f, r, k=k: all(
                r[32 + reg["sites"].index(h)] == "1" for h in reg["order"][k][1:]
            ),
        )
        assert active[True] == Q(1, 4) and rate[True] == Q(1, 12)
        local[str(k)] = {
            "probability": [[list(x), str(p[x]), str(d.get(x, 0))] for x in sorted(p)],
            "entropy_gain": float(gain),
            "partner_conditional_change": float(
                entropy(u, v, STEP) - entropy(u, v, Q(0)) - gain
            ),
        }
    full = {}
    for scheme in read.compare.SCHEMES:
        rates = []
        for r in read.RADII:
            sites = read.compare.sites_at(r)
            p, d = change(
                data,
                lambda f, row, sites=sites, scheme=scheme: read.compare.read(
                    reg, f, row, sites, scheme
                ),
            )
            rates.append([len(p), str(sum(map(abs, d.values()))), exact_slope(p, d)])
        full[scheme] = rates
    assert [x[2] for x in full["joint"]] == ["3/2", "1", "1", "2", "1", "1"]
    return {
        "weight_units": norm,
        "base": {str(i): str(Q(total[i], norm)) for i in SHIFT},
        "local": local,
        "regional": full,
        "joint_gain": float(entropy(u, v, STEP) - entropy(u, v, Q(0))),
    }


def meter():
    law = read.survey.law
    # The last terminal stocks can be read on their own sharp cohort. Do not
    # insert that measurement on another coherent copy.
    s = law.Sector([(0, 1)], {0: 4, 1: 5}, [0])
    hit = abs(s.evolve(1)[s.words.index((5, 4))]) ** 2
    assert abs(s.hamiltonian[0, 0] - pi / 4) < 1e-13
    assert abs(hit - float(read.survey.probability(-3, 0))) < 1e-14
    return {
        "active_transfer": float(hit),
        "pooled_transfer_gain": float(STEP) * hit / 12,
        "exchange_slope": pi / 48,
        "entropy_slope": log(1.5) / 12,
    }


def testable(reg, words):
    info, pieces = read.settings(reg)
    a, b, c, d = list(SHIFT)
    assert words[b] == tuple(reg["observed"])
    for x, y, k in ((a, d, 7), (b, c, 7), (a, b, 11), (d, c, 11)):
        assert [i for i in range(16) if words[x][i] != words[y][i]] == [k]
    assert reg["order"][7][1:] == [785, 787]
    contacts = []
    for p in pieces:
        sites = [reg["sites"][x] for x in p]
        contacts.append(
            [
                k
                for k in info[0]["trees"][0]
                if any(x in sites for x in reg["order"][k][1:])
            ]
        )
    assert [7 in z for z in contacts] == [False] * 4 + [True] * 2
    # Compare the entire retained kernel for each arm, not just means at a stop.
    controls = {}
    for j in read.survey.LABELS:
        M = {i: abs(read.survey.physical(info, words[i], j)) ** 2 for i in SHIFT}
        for i in SHIFT:
            assert np.max(abs(M[i] - read.survey.transition(info, words[i], j))) < 1e-12
        err = 0
        for p in pieces[:4]:
            m = np.ix_(p, p)
            for i, l in ((a, d), (b, c)):
                err = max(err, float(np.max(abs(M[i][m] - M[l][m]))))
        assert err < 1e-12
        # The newly included site 785 has an incident contact 7. Check the
        # field itself while keeping the 11 arm known. Anonymous effects cancel
        # on one linear pass if the two gates have no common directed route.
        site = reg["sites"].index(785)
        watch = M[d][site, site] - M[a][site, site]
        if j == -4:
            # At this sign detunings at E=0,4 agree along the outward orientation.
            assert abs(watch) < 1e-12
        if j == 4:
            assert abs(watch) > 1e-4
        controls[str(j)] = [err, float(watch)]
    return {"incidence": contacts, "max_error_and_785_control": controls}


def proof():
    reg, words, rows, dg = read.compare.sharp.replay()
    with ctx.workprec(192):
        return {
            "files": dg,
            "derivative": {str(k): w for k, w in SHIFT.items()},
            "step": str(STEP),
            "pool": table(reg, words, rows),
            "meter": meter(),
            "exits": testable(reg, words),
        }


if __name__ == "__main__":
    out = proof()
    (read.HERE / "mix.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out["meter"], out["pool"]["local"])
