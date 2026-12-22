"""Forecast each active B reading with three fixed turn prescriptions."""

import json

import numpy as np

from ...chime import ports
from ...unison_spindle import law as clock
from ...unison_weave.law import PLUS
from . import station_run as run, retime as fit

check = fit.check


def verify(a, h, q, send=162):
    sites = np.asarray(run.ROUTES[h])
    mesh, index = run.chart()
    labels = a["lab"]
    words = a["word"]
    n = len(words)
    check(n in (send, send + 1) and words.shape == (n, 3, 3), "duration")
    ids = index[sites[None, :, None], labels]
    check(ids.min() >= 0 and np.all(np.diff(np.sort(ids), axis=-1) > 0), "neighbours")
    lower = sites[None, :, None] < labels
    lo, hi = a["lo"], a["hi"]
    check(np.all(np.isfinite(lo - hi)) and np.all(lo != hi), "opening contrasts")
    old, peer, new, other = [words.astype(int) // k % 3 for k in (27, 9, 3, 1)]
    check(words.max() <= 80, "invalid code")
    np.testing.assert_array_equal(a["other"], 27 * peer + 9 * old + 3 * other + new)
    np.testing.assert_array_equal(old + peer, new + other)
    np.testing.assert_array_equal(new, (old + peer + ((lo > hi) == lower)) // 2)
    np.testing.assert_array_equal(new[:, :, :-1], old[:, :, 1:])
    np.testing.assert_array_equal(new[:-1, :, -1], old[1:, :, 0])
    np.testing.assert_array_equal(old[0, :, 0], [1 - q, 1, 1 + q])
    np.testing.assert_array_equal(abs(a["sign"]), run.s.law.trigger(words))
    check(np.all(new[: send - 1] == [[1 - q] * 3, [1] * 3, [1 + q] * 3]), "hold")
    # Inspect every changed load, including each contact's reverse copy.
    changes = {}
    for t, j, k in np.argwhere(new != old):
        here = sites[j]
        there = labels[t, j, k]
        b = int(np.flatnonzero(sites == there)[0])
        r = int(np.flatnonzero(labels[t, b] == here)[0])
        check(a["other"][t, j, k] == words[t, b, r], "changed contact")
        changes[int(t) + 1, int(j), b] = int(new[t, j, k] - old[t, j, k])
    check(
        changes == {(send, 0, 1): q, (send, 1, 0): -q, (n, 1, 2): q, (n, 2, 1): -q},
        "release",
    )
    check(not np.isin(words[:, 2], fit.link.SWAP).any(), "replacement")
    y = a["sign"][:, 2]
    check(np.count_nonzero(y) == 1 and abs(y[-1]) == 1, "station sign")
    z = (lo[:, 2] - hi[:, 2]) * np.where(lower[:, 2], 1, -1) / np.sqrt(12)
    return mesh.port[ids[:, 2]], z, int(y[-1])


def prediction(port, z, h):
    n = len(z)
    rates = np.ones((n, 3))
    rates[fit.FIRST - 1 : fit.LAST, 1] += np.array(fit.NUM) / fit.DEN
    rates[17:, 2] = 170 / 171
    phase = np.exp(-1j * clock.THETA * rates[:, :, None] * clock.FREQUENCIES)
    step = (clock.BASIS * phase[:, :, None, :]) @ clock.BASIS.conj().T
    c = np.expm1(1j * z)[:, :, None, None]
    pulse = np.eye(5) + ports.P[port] * c + ports.Q[port] * c.conj()
    sequence = (pulse[:, 2] @ pulse[:, 1] @ pulse[:, 0])[:, None] @ step
    state = np.broadcast_to(PLUS, (3, 5))
    for u in sequence:
        state = (u @ state[..., None])[..., 0]
    np.testing.assert_allclose(np.sum(abs(state) ** 2, axis=-1), 1, rtol=0, atol=1e-11)
    return abs(state[:, 0] + (-1j if h % 2 else 1) * state[:, 3]) ** 2 / 2


def optimal(p, q):
    """Sum the binary likelihood-ratio test by sorting the second half."""

    def paths(prob):
        weights = np.ones(1)
        for v in prob:
            weights = np.r_[weights * v, weights * (1 - v)]
        return weights

    i = len(p) // 2
    a, b = paths(p[:i]), paths(p[i:])
    x, y = paths(q[:i]), paths(q[i:])
    order = np.argsort(b / y)
    cut = np.searchsorted((b / y)[order], x / a)
    # Decide ordinary for a*b >= x*y and rival otherwise.
    return float(
        (
            a @ (1 - np.r_[0, np.cumsum(b[order])][cut])
            + x @ np.r_[0, np.cumsum(y[order])][cut]
        )
        / 2
    )


def stats(rows, name):
    p, q, y = np.array([(r["ordinary"], r[name], r["sign"]) for r in rows]).T
    a, b = np.where(y > 0, [p, q], [1 - p, 1 - q])
    eps = 3.1e-7 if name == "rival" else 1e-8
    check(min(a.min(), b.min()) > eps, "resolve smaller probabilities")
    return dict(
        n=len(p),
        positive=int((y > 0).sum()),
        expected=[float(p.sum()), float(q.sum())],
        mean_abs_difference=float(abs(p - q).mean()),
        log_lr=float(np.log(a / b).sum()),
        range=[
            float(np.log((a - 1e-8) / (b + eps)).sum()),
            float(np.log((a + 1e-8) / (b - eps)).sum()),
        ],
        optimal_equal_prior=optimal(p, q),
    )


def report(view=run.VIEW):
    fit.certificate()
    meta = json.loads((view / "manifest.json").read_bytes())
    check(
        list(meta["cases"]) == list(run.BOOK)
        and all(meta[k] == v for k, v in run.pin().items() if k != "numpy"),
        "wrong registration",
    )
    records = {}
    for key, setting in run.BOOK.items():
        receipt = meta["cases"][key]
        seals = receipt["seals"]
        path = view / (key + ".npz")
        seed, h, q = setting
        check(
            tuple(receipt["setting"]) == setting
            and receipt["strict"] == 1
            and run.s.digest(path) == receipt["file"]
            and len(receipt["full"]) == 64,
            "wrong case",
        )
        check(
            [x["receiver"] for x in seals] == [0, 1279, h]
            and len({x["active_sha256"] for x in seals}) == 1
            and all(x["last_repair"] == receipt["writes"] < x["seal"] for x in seals),
            "seal",
        )
        with np.load(path) as z:
            ports, angle, y = verify(dict(z), h, q)
        check(len(angle) == receipt["writes"], "short archive")
        p, r, b = map(float, prediction(ports, angle, h))
        records[key] = dict(
            home=h, q=q, writes=len(angle), sign=y, ordinary=p, rival=r, flat=b
        )
    panel = list(records.values())
    results = {}
    for comparison in ("rival", "flat"):
        table = {"all": stats(panel, comparison)}
        for field, values in [("home", fit.B), ("q", (-1, 1))]:
            for v in values:
                table[field + str(v)] = stats(
                    [r for r in panel if r[field] == v], comparison
                )
        results[comparison] = table
    return dict(
        manifest=run.s.digest(view / "manifest.json"), scores=results, rows=records
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
