"""Measure the downstream effect of changing a cancellation route."""

import json
import numpy as np
from .. import records, response
from ..cycles import prices
from .prepare import HERE

ROOT = HERE / "sample"


def masked(mesh, tape, current, t, settings):
    # The reader knows only the proposed paths. Replace every
    # release gain on the ring with the value on route B.
    lookup = {tuple(p): e for e, p in enumerate(mesh.pair.tolist())}
    hypothesis = np.zeros((2, len(lookup)), int)
    for h, option in zip(hypothesis, settings["paths"]):
        path = option["path"]
        for i, j in zip(path, path[1:]):
            h[lookup[min(i, j), max(i, j)]] = 1 if i > j else -1
    ring = np.any(hypothesis != 0, axis=0)
    known = current.copy()
    known[t, ring] = hypothesis[1, ring]
    template = np.zeros_like(known, dtype=float)
    template[t] = hypothesis[0] - hypothesis[1]
    observed, loops = prices.instruments(tape)
    B = prices.kick_matrix(mesh)
    residual = prices.difference(observed) + (B @ loops.T).T - known
    # The covariance / 3 is A A^T + 13/25 B B^T, A = first difference.
    eta = prices.calibrate(B, np.cumsum(template, axis=0))
    precision = prices.dot(eta, template) / 3
    return dict(
        coefficient=float(prices.dot(eta, residual) / (3 * precision)),
        se=float(1 / np.sqrt(precision)),
    )


def arm(data, settings):
    info, tape = data
    start, end, gains, mesh = response.observed(info, tape)
    order = response.schedules(info, tape, mesh, start)[1]
    batches = response.layers(mesh.pair, order, mesh.n)
    mu = response.forecast(mesh.pair, batches, start)
    t = settings["write"] - 1
    return start, end, gains, mesh, mu, masked(mesh, tape, gains, t, settings)


def first(mask, offset=0):
    found = (
        np.flatnonzero(mask[offset:].reshape(len(mask) - offset, -1).any(1))
        if len(mask) > offset
        else []
    )
    return int(found[0] + offset + 1) if len(found) else None


def compare(settings, a, b, sham):
    r = np.array(settings["ring"])
    t = settings["write"] - 1
    start, end, f, mesh, mu, reading = arm(a, settings)
    alt, finish, g, _, nu, other = arm(b, settings)
    T = min(len(f), len(g))
    x, y, z = a[1], b[1], sham[1]

    # Control the matched measurement errors through the common activity.
    def signs(u):
        return u["lo"] > u["hi"]

    even = settings["paths"][0]["control"]
    np.testing.assert_array_equal(np.argwhere(signs(x) != signs(z)), [[t, even]])
    assert a[0] == sham[0]
    for k in ["close", "lab", "rate"]:
        np.testing.assert_array_equal(x[k], z[k])
    np.testing.assert_array_equal(x["lo"] + x["hi"], z["lo"] + z["hi"])
    changed = sorted(
        set(settings["paths"][0]["swaps"]) ^ set(settings["paths"][1]["swaps"])
    )
    np.testing.assert_array_equal(
        np.argwhere(signs(x)[:T] != signs(y)[:T]), [[t, e] for e in changed]
    )
    np.testing.assert_allclose(
        (x["lo"] - x["hi"])[t + 1 : T],
        (y["lo"] - y["hi"])[t + 1 : T],
        atol=1e-12,
        rtol=0,
    )
    np.testing.assert_array_equal(start[: t + 2], alt[: t + 2])
    np.testing.assert_array_equal(end[: t + 2], finish[: t + 2])
    assert (end[t, r] == 1).all()
    df = f[:T] - g[:T]
    dc = x["close"][:T] - y["close"][:T]
    dz = x["rate"][:T] - y["rate"][:T]
    B = prices.kick_matrix(mesh)
    loop = (2 * dz[:, :, 1] - 3 * dz[:, :, 3]) / 5
    drift = prices.difference(dc) - df + (B @ loop.T).T
    residual = float(np.max(abs(drift)))
    assert residual < 1e-10
    assert first(abs(dc) > 1e-12) == t + 1 and first(abs(dz) > 1e-12) == t + 2
    np.testing.assert_allclose(dc[t], df[t], atol=1e-12, rtol=0)
    np.testing.assert_array_equal(
        df[t], -np.sign(B[:, settings["corner"]].toarray().ravel())
    )
    np.testing.assert_array_equal(df[:t], 0)
    appointment = first(x["lab"][:T] != y["lab"][:T], t + 1)
    act = first(df != 0, t + 1)
    divergence = first(end[:T] != finish[:T], t + 1)
    assert not appointment or appointment >= t + 3
    until = act or T
    np.testing.assert_array_equal(start[:until], alt[:until])
    split = mu[:until] - nu[:until]
    predicted = first(split != 0, t + 1)
    witness = None
    if predicted:
        i = predicted - 1
        e = int(np.argmax(abs(split[i])))
        witness = dict(
            write=predicted,
            pair=mesh.pair[e].tolist(),
            mean_a=float(mu[i, e]),
            mean_b=float(nu[i, e]),
            gain_a=int(f[i, e]),
            gain_b=int(g[i, e]),
            tv_floor=float(abs(split[i, e]) / 2),
        )
    outside = ~np.isin(mesh.pair, r).any(1)
    remote = first(df[:, outside] != 0, t + 1)
    return dict(
        release=t + 1,
        opening_flips=changed,
        active=[len(f), len(g)],
        max_balance_error=residual,
        first_order=appointment,
        first_gain=act,
        first_different_home=divergence,
        first_gain_off_ring=remote,
        witness=witness,
        masked_a=reading,
        masked_b=other,
    )


def run():
    settings = json.loads((HERE / "settings.json").read_bytes())
    data = {k: (i, t) for k, i, t in records.cases(ROOT)}
    cases = {}
    for name, r in settings.items():
        if r:
            cases[name] = compare(
                r, *(data["shuttle/" + name + "/" + j] for j in ["a", "b", "sham"])
            )
    return dict(manifest=records.booking.digest(ROOT / "manifest.json"), cases=cases)


if __name__ == "__main__":
    result = run()
    (HERE / "result.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
    for name, d in result["cases"].items():
        print(
            name,
            *(
                d[k]
                for k in (
                    "release",
                    "first_order",
                    "first_gain",
                    "first_different_home",
                    "first_gain_off_ring",
                )
            ),
            d["witness"],
            d["masked_a"],
            d["masked_b"],
        )
