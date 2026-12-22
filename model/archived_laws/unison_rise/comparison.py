"""Read the two spin probes, a local wave stencil and private hand signs."""

from pathlib import Path
import json

import numpy as np

from . import expansion, optical, phase, probe, receive
from .expansion import rms


def spin(counts, du):
    # All trials within each column use independent preparations.
    n = counts.shape[1] * phase.COPIES
    y = 2 * counts.mean(axis=1) / phase.COPIES - 1
    x, yfree, b, z = y.T
    if np.any((b <= 0) | (z == 1) | (yfree <= 0)):
        raise ValueError("unresolved pooled data")
    dx, dy, db, dz = np.sqrt((1 - y.T**2) / n)
    h = phase.MU * du
    a = np.arctan2(yfree, x) / h
    da = np.hypot(x * dy, yfree * dx) / (x * x + yfree * yfree) / h
    c = phase.BIAS * b / (1 - z)
    dc = np.hypot(phase.BIAS * db, c * dz) / (1 - z)
    return a, da, c, dc


def score(y, se, target):
    z = (y - target) / se
    return dict(
        n=len(y),
        rms=rms(y - target),
        max_abs_z=float(max(abs(z))),
        chi2=float(z @ z),
        signed_z=float(z.sum() / np.sqrt(len(z))),
    )


def transport(surface, waves, paths):
    _, _, held, b, d2, x = probe._analyse(surface, waves)
    v = np.column_stack(list(paths.values()))
    prev = np.zeros((b.shape[0], v.shape[1]))
    now = prev + x[1, :, :1]
    result = []
    for a in v:
        prev, now = now, np.rint(b @ now - prev - (d2 * a * a) * now)
        result.append(now[held])
    truth = x[2:, held, 0]
    rel = np.linalg.norm(
        (np.stack(result) - truth[:, :, None]).reshape(-1, len(paths)), axis=0
    )
    return dict(zip(paths, map(float, rel / np.linalg.norm(truth))))


def evaluate(name):
    log, tape, hands, receipts, lab = receive.load(name)
    surface, du, active, counts, wave = receive.laboratory(log, lab)
    cal = optical.step(tape, coverage=0.995) if tape["rate"][:, :, 3].any() else None
    m2, e2, *_ = probe._analyse(surface, wave)
    m2, e2 = m2[:, 0], e2[:, 0]
    g = m2 ** (-0.5)
    err = (m2 - e2) ** (-0.5) - g + 1e-7
    a, da, c, dc = spin(counts, du)
    half = [spin(counts[:, i::2], du) for i in range(2)]
    test = expansion.test(g, err, du)
    dust = expansion.dust(g, du)
    dscale = 1 / np.array(test["predicted"])
    dtrain = [0, len(a) // 2, len(a) - 1]
    held = np.ones(len(g), bool)
    held[dtrain] = False
    dfit = 1 / np.array(dust["predicted"])
    paths = dict(
        free=a,
        biased=c,
        reverse=a[::-1],
        constant=np.full(len(a), a.mean()),
        ds_endpoints=dscale,
        dust_three=dfit,
        detune_corrected=1.125 * c,
    )
    return dict(
        receipts=receipts,
        passes=log["passes"],
        strict=log["strict_repairs"],
        home_count=len(log["faces"]),
        load_sha256=log["records_sha256"],
        active=int(sum(active)),
        waiting=int(sum(lab[:, 0, 0] == 0)),
        exhausted=int(sum(lab[:, 0, 0] == -1)),
        du=float(du),
        optical=cal,
        trials_per_setting_per_bin=int(counts.shape[1] * phase.COPIES),
        a_free=a.tolist(),
        se_free=da.tolist(),
        a_bias=c.tolist(),
        se_bias=dc.tolist(),
        g_wave=g.tolist(),
        g_wave_error=err.tolist(),
        hands=phase.check(hands[active], counts, du),
        spin=dict(
            free=score(a, da, 1 / g),
            bias=score(c, dc, 1 / g),
            between=score(a, np.hypot(da, dc), c),
            even_free_odd_bias=score(
                half[0][0], np.hypot(half[0][1], half[1][3]), half[1][2]
            ),
            bias_corrected=score(1.125 * c, 1.125 * dc, 1 / g),
            ds=score(a[held], da[held], dscale[held]),
            dust=score(a[held], da[held], dfit[held]),
        ),
        test_wave=probe.audit(surface, wave),
        held_wave_forecasts=transport(surface, wave, paths),
        cosine=test,
        three_bin=dust,
        cosine_pin=expansion.uncertain(m2, e2, du, cal) if cal else None,
    )


if __name__ == "__main__":
    results = {}
    for n in receive.RUNS:
        row = results[n] = evaluate(n)
        print(
            n,
            *[round(row["spin"][k]["chi2"], 2) for k in ("free", "bias", "ds", "dust")],
            *[
                round(row["held_wave_forecasts"][k], 6)
                for k in ("free", "biased", "ds_endpoints", "dust_three")
            ],
            (row["cosine_pin"] or row["cosine"])["above"],
            (row["cosine_pin"] or row["cosine"])["below"],
            flush=True,
        )
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
