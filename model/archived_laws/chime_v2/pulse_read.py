"""Compare clock pulses and independent light pulses in the delivered strips."""

import json
import numpy as np
from . import pulse, source
from ..chime import memory, ticks


def extract(log, raw):
    nodes = pulse.locations(log)
    keep, remote = pulse.aperture(log)
    if (
        str(raw["source_hash"]) != log["records_sha256"]
        or not np.array_equal(keep, raw["detectors"])
        or not np.array_equal(remote, raw["distant"])
        or float(raw["amplitude"]) != pulse.KICK
        or not np.array_equal(raw["jobs"], np.repeat(nodes, 4 * pulse.PAIRS))
    ):
        raise ValueError("different stimulus or detector")
    checked = ticks.verify(
        raw, memory.settings(log["level"])[1], pulse.LAG, len(log["faces"])
    )
    readings = raw["pointer"].astype(float) - raw["reference"][:, None, :]
    n = len(nodes)
    # independent sign pairs on the clock trial and the travel trial
    readings = readings.reshape(pulse.LAG + 1, len(keep), n, 2, 2, pulse.PAIRS)
    response = (readings[:, :, :, :, 0] - readings[:, :, :, :, 1]) / (2 * pulse.KICK)
    # Smear with four difference averages, compensating the leading width term.
    K = pulse.matrix(log)
    w = np.eye(len(K.indptr) - 1)[:, nodes]
    for _ in range(4):
        w = w - (K @ w) / 8
    w += 4 * (K @ w) / 8
    if not np.allclose(w[keep].sum(0), w.sum(0)):
        raise ValueError("missing receiver aperture")
    chart = pulse.chart(log)
    strip = np.array(
        [
            [v in [i for (_, row), i in chart.items() if row == d] for v in keep]
            for d in pulse.ROWS
        ]
    )
    if not np.all(np.sum(strip, axis=1) > 0):
        raise ValueError("missing strip")
    amp = np.einsum("trsp,rd->tsdp", response[:, :, :, 0], w[keep])
    front = np.einsum("trsp,dr->tsdp", response[:, :, :, 1], strip)
    return checked, nodes, amp, front


def area(trace):
    # Descriptive estimator of the area missing from the leading step.
    # Blend cutoffs 17..23 to reduce sensitivity to the ringing plateau.
    return np.mean(np.cumsum(trace, axis=0)[17:24], axis=0)


def compare(g, f):
    m = pulse.AGE
    # All amplitudes are on the clock branch only.
    g0 = g[:, 0, 0]
    scale = np.mean(g0[16:33] * np.arange(16, 33))
    stationary = np.diag(g[m])
    going = g[m, 0]
    coming = g[m, :, 0]
    rate = np.sqrt(stationary * stationary[0] / (going * coming))
    # The travel branch reads strip differences and the observed plateau.
    plateau = f[10:21, 0, 0].mean()
    outgoing = area(f[:, 0, 0, None] - f[:, 0, :]) / plateau
    incoming = area(f.diagonal(axis1=1, axis2=2) - f[:, :, 0]) / plateau
    times = np.arange(len(g))
    clock = np.cumsum(np.r_[0.0, (g0[:-1] + g0[1:]) / 2]) / scale
    if np.any(m - outgoing < 0) or np.any(m + incoming > times[-1]):
        raise ValueError("return outside the observed interval")
    echo = np.interp(m + incoming, times, clock) - np.interp(m - outgoing, times, clock)
    return dict(
        clock_q=rate,
        clock_q_launch=stationary[0] / going,
        clock_q_remote=stationary / coming,
        at_age=stationary,
        outgoing=outgoing,
        incoming=incoming,
        recorded_interval=echo,
        q_from_travel=1 / np.cosh(echo / 2),
        constant_gain_interval=(outgoing + incoming) / m,
        central_tick_ratio=g0[16] / g0[32],
        plateau=plateau,
        scale=scale,
    )


def describe(g, f):
    full = compare(g.mean(-1), f.mean(-1))
    n = g.shape[-1]
    loo = [
        compare((g.sum(-1) - g[..., i]) / (n - 1), (f.sum(-1) - f[..., i]) / (n - 1))
        for i in range(n)
    ]

    def differences(res):
        return dict(res, discrepancy=res["clock_q"] - res["q_from_travel"])

    table = differences(full)
    se = {
        k: np.std([differences(row)[k] for row in loo], axis=0) * np.sqrt(n - 1)
        for k in table
    }
    return {k: np.asarray(x).tolist() for k, x in table.items()}, {
        k: np.asarray(x).tolist() for k, x in se.items()
    }


def audit():
    log = json.loads((pulse.ROOT / "home.json").read_text())
    replay = source.audit(log)
    with np.load(pulse.ROOT / "probe.npz") as raw:
        time, nodes, g, f = extract(log, raw)
    table, err = describe(g, f)
    return dict(
        clock=time,
        observer_corners=nodes,
        release_age=pulse.AGE,
        load=replay,
        passes=log["passes"],
        strict=log["strict_repairs"],
        final_word=log["stop_flags"][-1],
        measurements=table,
        jackknife_se=err,
        finite_forecast=prediction(log),
    )


def prediction(log):
    """Finite mean transfer from one deterministic local disturbance.

    Linear amplitudes are exact before storage rounding. Ratios made from
    these means describe infinitely many matched trials.
    """
    keep, remote = pulse.aperture(log)
    nodes = pulse.locations(log)
    response = np.stack([pulse.analytic(log, v, pulse.LAG) for v in nodes], axis=-1)
    y = response[:, keep, :] - response[:, remote, :].mean(1)[:, None, :]
    K = pulse.matrix(log)
    w = np.eye(K.shape[0])[:, nodes]
    for _ in range(4):
        w = w - K @ w / 8
    w += 4 * (K @ w) / 8
    g = np.einsum("trp,rd->tpd", y, w[keep])
    chart = pulse.chart(log)
    f = np.stack(
        [
            y[
                :, np.isin(keep, [v for (_, row), v in chart.items() if row == d]), :
            ].sum(1)
            for d in pulse.ROWS
        ],
        axis=2,
    )
    return {k: np.asarray(v).tolist() for k, v in compare(g, f).items()}


if __name__ == "__main__":
    out = audit()
    for k, x in out["measurements"].items():
        print(k, np.round(x, 6), np.round(out["jackknife_se"][k], 6))
