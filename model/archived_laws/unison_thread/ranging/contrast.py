"""Compare the earlier relay signs on every selected duration."""

import json
import numpy as np
from . import duration as d, census

HERE = d.HERE


def phase_bound(z, sign):
    """Lower witness and a concave tangent upper bound on the best rival log score."""
    a, b = z.T
    x = 2 * np.conj(a) * b
    base = 0.5 + sign * (abs(a) ** 2 + abs(b) ** 2 - 0.5) + d.PAD
    grad = sign[:, None] * np.stack((x.real, -x.imag), axis=1)
    t = np.arange(32) * np.pi / 16
    w = np.pi / 32
    best = -np.inf
    for _ in range(28):
        u = np.stack((np.cos(t), np.sin(t)))
        p = base[:, None] + grad @ u
        if np.min(p) <= 0:
            raise ArithmeticError("invalid probability")
        score = np.log(p).sum(0)
        tang = grad.T @ (1 / p)
        slope = tang[1] * u[0] - tang[0] * u[1]
        top = score + w * abs(slope) + 0.5 * w * w * np.linalg.norm(tang, axis=0) + 1e-8
        best = max(best, score.max())
        if top.max() - best < 1e-5:
            return float(best), float(max(best, top.max()))
        t = t[top >= best]
        w /= 2
        t = np.r_[t - w, t + w]
    raise ArithmeticError("loose phase bound")


def score(rows):
    sign = np.array([r["sign"] for r in rows])
    z = np.array([np.array(r["real"][:3]) + 1j * np.array(r["imag"][:3]) for r in rows])
    if not np.all(np.abs(sign) == 1):
        raise ValueError("missing sign")
    p = abs(z.sum(2)) ** 2
    np.testing.assert_allclose(p, [r["nominal"][:3] for r in rows], atol=1e-12, rtol=0)
    obs = np.where(sign[:, None] > 0, p, 1 - p)
    if np.min(obs[:, 0]) <= d.PAD:
        raise ArithmeticError("unresolved positive")
    base = np.log(obs[:, 0] - d.PAD).sum()
    flags = {}
    for i in (1, 2):
        lower, upper = phase_bound(z[:, i], sign)
        flags[str(d.RATES[i])] = dict(
            fixed=float(base - np.log(obs[:, i] + d.PAD).sum()),
            free_lower=float(base - upper),
            free_upper=float(base - lower),
        )
    k = int(sum(sign > 0))
    pmf = np.ones(1)
    for q in p[:, 0]:
        pmf = np.convolve(pmf, [1 - q, q])
    return dict(
        n=len(rows),
        positive=k,
        expected=p.sum(0).tolist(),
        tail=min(1.0, float(2 * pmf[: k + 1].sum()), float(2 * pmf[k:].sum())),
        log=flags,
    )


def report():
    path = HERE / "duration.json"
    meta = json.loads(path.read_bytes())
    if meta["manifest"] != d.packet.pins()["manifest"] or meta[
        "plan"
    ] != d.packet.archive.digest(HERE / "DURATION_PLAN.md"):
        raise ValueError("changed data")
    old = json.loads((HERE / "calibration.json").read_bytes())["starts"]
    data = {}
    pairs = []
    for key in d.packet.keys():
        rows = meta["starts"][key]["rows"]
        events = census.events(key)
        if {d.identity(r) for r in rows} != {
            e for e in events if e[-1] <= d.END
        } or len({(r["stations"][2], r["answer"]) for r in rows}) != len(rows):
            raise ValueError("different paths")
        previous = {
            (r["stations"][2], r["answer"]): r
            for r in old[key]["forecasts"]
            if r["answer"] <= d.END
        }
        failed = min(
            (r["answer"] for r in rows if max(r["uniform"], r["error"]) > d.PAD),
            default=d.END + 1,
        )
        fresh = []
        for r in rows:
            if r["answer"] - r["reset"] == 2:
                earlier = previous.pop((r["stations"][2], r["answer"]))
                np.testing.assert_allclose(
                    earlier["native"], r["nominal"][:3], atol=1e-10, rtol=0
                )
                if earlier["sign"] != r["sign"]:
                    raise ValueError("changed sign")
            elif r["answer"] < failed:
                fresh.append(r)
            if len(r["nominal"]) == 4:
                if (
                    r["answer"] >= failed
                    or r["stations"] != d.MATCH
                    or key != "L3-1573002"
                ):
                    raise ValueError("unverified match")
                pairs.append(r)
        if previous:
            raise ValueError("lost earlier answer")
        data[key] = dict(
            n=len(rows),
            through=failed - 1,
            uniform=max(r["uniform"] for r in rows),
            new=score(fresh),
        )
    if len(pairs) != 2 or [r["group"] for r in pairs] != ["low", "high"]:
        raise ValueError("missing matched reading")
    q = np.array([r["nominal"] for r in pairs])
    sign = np.array([r["sign"] for r in pairs])
    joint = np.prod(np.where(sign[:, None] > 0, q, 1 - q), axis=0)
    return dict(
        source=d.packet.archive.digest(path),
        starts=data,
        matched=pairs,
        joint=joint.tolist(),
        log_vs_exchanged=float(np.log(joint[0] / joint[-1])),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
