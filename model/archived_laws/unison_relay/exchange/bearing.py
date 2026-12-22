"""Read signed source addresses from sealed meters and predict one unseen loop."""

import json
import numpy as np
from scipy.special import logsumexp
from scipy.stats import binom
from ...unison.round_screen import geometry
from ...unison_loom import balance
from ...unison_reply import front, packet
from ..echo import clock
from . import bearing_runs as runs, chain, remote, remote_score as ds

LOCAL = [3, 8, 9]
SETS = dict(local=LOCAL, one=LOCAL + [6], two=LOCAL + [6, 4], whole=list(range(12)))
CHANNELS = {k: c + [12 + j for j in c] + list(range(24, 30)) for k, c in SETS.items()}


def pattern(c, edge):
    """Integer intertwiner from the three amplitudes to the 12 ring traces."""
    lap = c.T @ c
    u = c[edge]
    b = 6 * u - lap @ u
    a = 4 * b - lap @ b - 2 * u
    np.testing.assert_array_equal(a % 2, 0)
    p = np.column_stack((u, b, a // 2))
    np.testing.assert_array_equal(lap @ p, p @ chain.M)
    np.testing.assert_array_equal(p.T @ p, np.diag([2, 4, 2]))
    if np.max(abs(p).sum(axis=1)) != 1:
        raise ValueError("odd functions cannot pass")
    return p


def forecasts(c):
    maps = np.array([s * pattern(c, j) for j, s in runs.GRID])
    out = (c[ds.EDGES] * np.array(ds.OUT)[:, None]) @ maps
    e = np.zeros((len(maps), 3))
    prev = np.zeros(3)
    x = np.array([1 / 3, 0, 0])
    predictions = []
    for _ in range(2, remote.WAIT + 1):
        v = maps @ x
        g = 0.48 * (np.sin(x / 3) + np.sin(x / 2))
        e -= out @ g
        predictions.append(
            np.column_stack((3 * np.sin(v / 3), -2 * np.sin(v / 2), e, e))
        )
        prev, x = x, 2 * x - prev - chain.M @ g / 3
    return np.stack(predictions, axis=1)


def antipodes(faces, mu):
    chart = geometry.chart(np.array(faces))
    xyz = chart.xyz[chart.edges].sum(axis=1)
    xyz /= np.linalg.norm(xyz, axis=1)[:, None]
    opposite = []
    for k, (e, _) in enumerate(runs.GRID):
        choices = [
            j for j, (b, _) in enumerate(runs.GRID) if xyz[e] @ xyz[b] < -1 + 1e-10
        ]
        if len(choices) != 2:
            raise ValueError("missing antipode")
        opposite.append(min(choices, key=lambda j: np.sum((mu[k] - mu[j]) ** 2)))
    return np.array(opposite)


def read(t):
    rates = t["rate"][1 : remote.WAIT]
    return np.column_stack((rates[:, :, 1], rates[:, :, 3], ds.local(t, LOCAL)[:, 6:]))


def scores(x, mu, cols):
    """The last dimension is already restricted for each decision."""
    m = mu[:, :, cols]
    return (2 * np.einsum("ij,kij->k", x[:, cols], m) - np.sum(m * m, axis=(1, 2))) / 6


def predict(x, mu):
    ll = {key: scores(x, mu, cols) for key, cols in CHANNELS.items()}
    picks = {k: int(np.argmax(np.round(v, 10))) for k, v in ll.items()}
    unused = scores(x, mu, [1, 13])

    def held(prior):
        return float(logsumexp(prior + unused) - logsumexp(prior))

    checks = [held(ll["two"]), held(ll["local"]), held(0 * ll["two"])]
    return picks, ll["two"], checks


def report():
    # No address, opening ballot, contact list or outcome sets any template.
    _, (reference, _, _) = next(remote.load())
    c = balance.loops(reference, balance.design(reference)[0]).astype(int)
    mu = forecasts(c)
    opposite = antipodes(reference["faces"], mu[:, :, CHANNELS["two"]])
    arms = json.loads(runs.BOOK.read_bytes())["cases"]
    reads = []
    sweep = []
    for name, (info, t, h) in runs.load():
        if clock.commitment(info, t, h) != arms[name]["seals"][14]["active_sha256"]:
            raise ValueError("wrong receiver")
        np.testing.assert_array_equal(balance.loops(info, balance.design(info)[0]), c)
        np.testing.assert_array_equal(info["faces"][14], LOCAL)
        for k, corner in ((13, 6), (10, 4), (19, 1)):
            if k not in info["neighbors"][14] or corner not in info["faces"][k]:
                raise ValueError("invalid additional reading")
        reads.append(read(t))
    decisions = [predict(x, mu) for x in reads[: runs.N]]
    # Score and check the actual preparation separately after decisions.
    table = []
    gains = []
    for (key, n, j), (name, (i, t, h)) in zip(runs.cases(), runs.load(), strict=True):
        if key != name:
            raise ValueError("trial order")
        f = front._gains(front.field.layout(i), front._words(i), t["lab"])
        start = np.zeros_like(f[: remote.WAIT])
        e, s = runs.GRID[j]
        start[0, e] = s
        np.testing.assert_array_equal(start, f[: remote.WAIT])
        np.testing.assert_array_equal(h[1 : remote.WAIT], 0)
        if n == runs.N:
            sweep.append(reads[n + j])
        else:
            picks, score, checks = decisions[n]
            table.append([j, *picks.values()])
            gains.append(
                [
                    score[j],
                    score[j] - score[opposite[j]],
                    checks[0],
                    checks[0] - checks[1],
                    checks[0] - checks[2],
                ]
            )
    err = np.array(sweep) - mu
    paired = float(np.max(abs(err - err[0])))
    if paired > 1e-8:
        raise ValueError("sweep")
    left, right = [runs.GRID.index((e, 1)) for e in (5, 11)]
    gap = abs(sweep[left] - sweep[right])
    outcomes = {}
    good = {}
    y, *guesses = np.array(table).T
    for (k, cols), decision in zip(CHANNELS.items(), guesses, strict=True):
        options = mu[:, :, cols].reshape(len(mu), -1)
        delta = np.linalg.norm(options[:, None, :] - options[None, :, :], axis=-1)
        unique = np.unique(options.round(10), axis=0)
        same = decision == y
        good[k] = same
        outcomes[k] = dict(
            distinct=len(unique),
            min_separation_sd=float(delta[delta > 1e-10].min() / np.sqrt(3)),
            signed=int(same.sum()),
            tail=float(binom.sf(same.sum() - 1, len(y), 1 / len(mu))),
            address=int(sum(decision // 2 == y // 2)),
            alias_gap=float(gap[:, cols].max()),
        )
    wins = int(sum(good["two"] & ~good["local"]))
    losses = int(sum(~good["two"] & good["local"]))
    keys = ["zero", "antipode", "held_vs_zero", "held_vs_local", "held_vs_prior"]
    return dict(
        receipt=packet.digest(runs.BOOK),
        runs=len(arms),
        seals=20 * len(arms),
        distinct=len({r["seals"][0]["active_sha256"] for r in arms.values()}),
        writes=sum(r["writes"] for r in arms.values()),
        n=len(y),
        sweep=len(sweep),
        paired_error=paired,
        results=outcomes,
        improvement=dict(
            wins=wins, losses=losses, tail=float(binom.sf(wins - 1, wins + losses, 0.5))
        ),
        log_ratios=dict(zip(keys, np.sum(gains, axis=0).tolist(), strict=True)),
        order=["source", *CHANNELS],
        trials=table,
        scores=np.array(gains).tolist(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
