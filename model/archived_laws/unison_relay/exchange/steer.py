"""Read first departures from released probe records and test the remote-source forecast."""

import json
from math import log, sin, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.stats import norm, binom

from ...unison_reply import front, packet
from ..echo import clock
from . import acquire as a

ALPHA = 12 / 25 * (sin(1 / 9) + sin(1 / 6))
D = np.array([1.0, 0.0, -1.0])


def isolation(i):
    """Even granting both probes instant access to their neighbors,
    no neutral appointment path can put one at the other's receiver."""
    probes = set(a.SITES)
    adjacent = i["neighbors"]
    labels = [set() for _ in adjacent]
    for p in probes:
        for x in adjacent[p]:
            labels[x].add(p)
    neutral = [
        (x, y)
        for x, ns in enumerate(adjacent)
        for y in ns
        if x < y and {x, y}.isdisjoint(probes)
    ]

    def key(edge):
        return sorted((i["ballots"][x] for x in edge), reverse=True)

    for x, y in sorted(neutral, key=key, reverse=True):
        labels[x] = labels[y] = labels[x] | labels[y]
    return all(labels[x] == {p} for p in probes for x in adjacent[p])


def observed(words, visits, partners):
    for word, j in zip(words, visits, strict=True):
        if word // 9 % 3 != 1:
            raise ValueError("unexpected incoming load")
        if word // 27 != word // 3 % 3:
            return partners.index(j)
    return 3


def read(i, t, h, q, s):
    w = front._words(i)
    mesh = front.field.layout(i)
    if not isolation(i) or i["ballots"] != a.RANK:
        raise ValueError("foreign path")
    expected = np.ones(20, int)
    expected[[4, 14]] += [q, -q]
    np.testing.assert_array_equal(w[:2, :, -1] // 3 % 3, np.tile(expected, (2, 1)))
    gain = front._gains(mesh, w[:2], t["lab"][:2])
    prep = np.zeros_like(gain)
    prep[0, 0] = s
    np.testing.assert_array_equal(gain, prep)
    np.testing.assert_array_equal(h[1], 0)
    np.testing.assert_allclose(
        abs(t["lo"][0] - t["hi"][0]), sqrt(12) * 2 * np.pi, atol=1e-12, rtol=0
    )
    out = []
    for home, peers, edges, signs, charge in zip(
        a.SITES, a.NEIGHBORS, a.EDGES, a.OUT, (q, -q), strict=True
    ):
        np.testing.assert_array_equal(
            mesh.pair[edges], np.sort([[home, x] for x in peers], axis=1)
        )
        c = t["close"][1, edges] * signs
        order = np.argsort(-charge * c)
        # This is the only input to the probabilistic first-departure forecast.
        p = np.zeros(4)
        p[order] = [0.5, 0.25, 0.125]
        p[3] = 0.125
        visits = t["lab"][2, home].tolist()
        dest = observed(w[2, home], visits, peers)
        if visits != [peers[j] for j in order]:
            raise ValueError("priority mismatch")
        available = (t["lo"][2, edges] - t["hi"][2, edges]) * signs * charge < 0
        first = next((x for x in order if available[x]), 3)
        if dest != first:
            raise ValueError("bad release")
        out.append((c, dest, available, p))
    return out


def probability(amplitude=ALPHA):
    """Probability that either end of the s reversal changes the winning direction."""
    # For offered subset S, option j wins at both signs exactly when
    # its Gaussian score clears every rival k by alpha |d_j-d_k|.
    stays = 1.0
    for mask in range(1, 8):
        d = D[[bool(mask & (1 << j)) for j in range(3)]]
        for j, x in enumerate(d):
            shifts = amplitude * abs(np.delete(d, j) - x) / sqrt(3)
            stays += quad(
                lambda z: norm.pdf(z) * np.prod(norm.cdf(z - shifts)),
                -12,
                12,
                epsabs=1e-11,
            )[0]
    return 1 - stays / 8


def report():
    meta = json.loads(a.BOOK.read_bytes())["cases"]
    groups = {}
    for (name, panel, n, q, s), (key, arm) in zip(a.cases(), a.load(), strict=True):
        if (
            name != key
            or clock.commitment(*arm) != meta[key]["seals"][4]["active_sha256"]
        ):
            raise ValueError("mismatched receiver")
        groups.setdefault((panel, n, q), {})[s] = read(*arm, q, s)
    resolved = {str(q): [0.0, 0.0, 0.0] for q in (1, -1)}
    controlled = {str(q): [] for q in (1, -1)}
    fresh = {str(q): [] for q in (1, -1)}
    gaps = []
    ref = []
    likelihood = []
    for (panel, n, q), arms in groups.items():
        for j in range(2):
            base, _, coins, _ = arms[0][j]
            for s in (-1, 1):
                c, dest, mask, p = arms[s][j]
                np.testing.assert_array_equal(coins, mask)
                gaps.append(
                    float(max(abs(c - base - (s * ALPHA * D if j == 0 else 0))))
                )
                if j == 1 and dest != arms[0][j][1]:
                    raise ValueError("opposite probe first motion changed")
        directions = [int(np.r_[D, 0][arms[s][0][1]]) for s in (-1, 0, 1)]
        if min(q * np.diff(directions)) < 0:
            raise ValueError("wrong direction")
        if not panel:
            controlled[str(q)].append(directions)
            for k, d in enumerate(directions):
                resolved[str(q)][k] += d / 8
        else:
            fresh[str(q)].append(directions)
            c, dest, _, p = arms[1][0]
            mu = ALPHA * D
            ref.append(c.tolist())
            ll = [
                float((np.sum((c - b * mu) ** 2) - np.sum((c - mu) ** 2)) / 6)
                for b in (0, -1)
            ]
            likelihood.append(
                [
                    *ll,
                    log(p[dest] / ([7 / 24] * 3 + [0.125])[dest]),
                    log(
                        p[dest]
                        / (
                            np.r_[0.625 - p[:3], 0.125][dest]
                            if p[dest] != 0.25
                            else 0.25
                        )
                    ),
                ]
            )
    # Compare the measured rank with its reversal. A stay has the same mass.
    tally = {}
    for key, rows in fresh.items():
        x = np.array(rows) * int(key)
        v = x[:, 2] - x[:, 0]
        tally[key] = dict(
            trials=len(rows),
            changes=int(sum(v > 0)),
            signed_mean=x.mean(0).tolist(),
            one_step=int(sum(v == 1)),
            two_step=int(sum(v == 2)),
        )
    prob = probability()
    return dict(
        receipt=packet.digest(a.BOOK),
        runs=len(meta),
        seals=sum(len(v["seals"]) for v in meta.values()),
        distinct=len({v["seals"][0]["active_sha256"] for v in meta.values()}),
        active_writes=sum(v["writes"] for v in meta.values()),
        alpha=ALPHA,
        max_error=max(gaps),
        opposite_changes=0,
        control_means=resolved,
        tally=tally,
        changes=sum(v["changes"] for v in tally.values()),
        predicted=prob,
        mean=a.N * prob,
        interval=binom.interval(0.99, a.N, prob),
        log_vs=dict(
            zip(
                ("no_pulse", "reverse_pulse", "uniform_departure", "reverse_rank"),
                np.sum(likelihood, axis=0).tolist(),
                strict=True,
            )
        ),
        toward_source_close_mean=np.mean(ref, axis=0).tolist(),
        controlled=controlled,
        fresh=fresh,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
