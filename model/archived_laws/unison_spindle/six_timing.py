"""Follow-up. Do the returning signals time the remote kick with unknown gain?"""

import json
import numpy as np

from ..chime import ports
from ..unison_loom import reader
from . import six_stations as run
from .clock import HERE


def independent(info, first):
    """Reconstruct every loop force in edge coordinates without incidence weights."""
    m = reader.layout(info)
    code = run.sphere._codes(info).reshape(m.n, -1, 3).astype(int)
    right = code[m.pair[:, 1], :, m.slot[:, 1]].T
    flux = right // 27 - right // 3 % 3
    z = first / np.sqrt(12)
    u = reader.pulses(ports.H[m.port], z)
    field = np.zeros_like(u)
    out, points = [], {}
    for t, j in enumerate(flux[:64], 1):
        stats, grad = reader.loops_and_gradient(m, u)
        out.append(stats)
        if t in (26, 32):
            points[t] = u, field, grad
        field = field + j[:, None, None] * reader.Y - reader.H * grad
        u = u @ reader.drift(field)
    return np.array(out), points, flux


def replay(info, first, p):
    """Check a late perturbation with the second gradient, drift and ring orientation."""
    m = reader.layout(info)
    nominal, points, flux = independent(info, first)
    corners = p["faces"]
    error = [np.max(abs(nominal - p["actual"]))]
    for i in (4, 5):
        home = run.HOMES[i]
        edges = np.flatnonzero((m.pair == home).any(axis=1))
        z = run.toggle(first * np.sqrt(1 / 3) / 2, edges)
        v = run.round_trip.predict(m, z, flux[:32])[0]
        error.append(np.max(abs(v - p["opposite"][i][:32])))
        for k in (26, 32):
            j = 9 - i
            if (i, j, k) not in p["bounce"]:
                continue
            delta = (v[k - 1] - nominal[k - 1]) / 2
            extra = np.zeros(len(m.pair))
            for sites, ids, rev in m.rings:
                for row, c in enumerate(sites):
                    if c in corners[j]:
                        kick = (2 * delta[c, 1] - 3 * delta[c, 3]) / 5
                        extra[ids[row]] += np.where(rev[row], -1.0, 1.0) * 6 / len(ids[row]) * kick
            for wait in (False, True):
                u, e, grad = points[k]
                correction = extra[:, None, None] * reader.Y
                e = e + flux[k - 1, :, None, None] * reader.Y - reader.H * (grad + correction)
                u = u @ reader.drift(e)
                altered = []
                for t, gain in enumerate(flux[k : 2 * k]):
                    stat, grad = reader.loops_and_gradient(m, u)
                    altered.append(stat[corners[i]])
                    if t == 0 and wait:
                        grad -= correction
                    e = e + gain[:, None, None] * reader.Y - reader.H * grad
                    u = u @ reader.drift(e)
                reference = (p["late"] if wait else p["bounce"])[i, j, k]
                error.append(np.max(abs(reference - altered)))
    return max(error)


def timing(p, y):
    out = {}
    for key, absent in p["bounce"].items():
        i, j, k = key
        r = p["faces"][i, 1:]
        b = p["faces"][j, 1:]
        offset = absent[:, 1:]
        answered = y[k : 2 * k, r] - offset
        prompt = p["actual"][k : 2 * k, r] - offset
        late = p["late"][key][:, 1:] - offset
        # Project out any multiple of the delayed response independently per direction.
        residual = prompt - late * (np.sum(prompt * late) / np.sum(late**2))
        w = (answered * residual).sum() / 3
        info = (residual**2).sum() / 3
        knock = p["kick"][key][:, 1:]
        mid = knock.mean(0)
        measured = run.relay_echo.source(y[k - 1, b])
        a = knock[0] - mid
        out[f"{run.HOMES[i]}-{run.HOMES[j]}-{k}"] = dict(
            gain_free=dict(dot=w, info=info),
            local_kick=dict(
                dot=a @ (measured - mid) / run.relay_echo.VAR, info=a @ a / run.relay_echo.VAR
            ),
            log_ratio=np.cumsum(np.sum((answered - 0.5 * prompt) * prompt, axis=(1, 2)) / 3).tolist(),
            information=np.cumsum(np.sum(prompt**2, axis=(1, 2)) / 3).tolist(),
        )
    return out


def summarize(rows, k):
    uses = {
        h: {leg: r for leg, r in s["tests"].items() if leg.endswith("-" + str(k))}
        for h, s in rows.items()
    }
    uses = {h: s for h, s in uses.items() if s}

    def pooled(entries):
        parts = [item for s in entries.values() for item in s.values()]

        def contrast(name):
            x, q = [sum(item[name][field] for item in parts) for field in ("dot", "info")]
            return dict(coefficient=x / q, se=1 / np.sqrt(q), z=x / np.sqrt(q), expected_z=np.sqrt(q))

        def clock(field):
            curve = np.sum([item[field] for item in parts], axis=0)
            hits = np.flatnonzero(curve >= np.log(20))
            return curve.tolist(), int(k + 1 + hits[0]) if len(hits) else None

        ll, first = clock("log_ratio")
        return dict(
            gain_free=contrast("gain_free"),
            local_kick=contrast("local_kick"),
            first20=first,
            log_ratio=ll,
            information=clock("information")[0],
        )

    return dict(
        all=pooled(uses), omit={h: pooled({k: v for k, v in uses.items() if k != h}) for h in uses}
    )


def report():
    result = {}
    for part, key, info, tape in run.histories():
        if part != "check" or info["passes"] < 52:
            continue
        first = tape["lo"][0] - tape["hi"][0]
        p = run.settings(info, first, False)
        error = replay(info, first, p)
        print(key, error, flush=True)
        result[key] = dict(max_difference=float(error), tests=timing(p, tape["rate"]))
    return dict(data=result, early=summarize(result, 26), longer=summarize(result, 32))


if __name__ == "__main__":
    (HERE / "six_timing.json").write_text(json.dumps(report(), allow_nan=False, indent=2) + "\n")
