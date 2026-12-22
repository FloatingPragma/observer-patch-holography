"""Use delivered binary comparisons only. Independent aggregate and terminal limits."""

import json
import numpy as np
from scipy.stats import beta
from .journal import HERE, MANIFEST, N, cases, digest, ROOT, manifest
from ..response import observed

D = np.array([3.0, 2.0])
J = 8 / 15
H = 1 / 3
ALPHA = 0.01 / 4
GUARD = 1 - ((D - 2 + J / 2) / D) ** 2
COEFF = D / (10 * H**2)


def lower(p):
    # d=3 and d=2 extremal phase gaps, including possible winding.
    a, b = p.T
    return np.column_stack(
        (
            24 * np.arcsin(np.sqrt(3 * a / (4 * (1 + np.sqrt(1 - a))))) ** 2,
            4 * np.arcsin(np.sqrt(b)) ** 2,
        )
    ) / (10 * D * H**2)


def upper(p):
    a, b = p.T
    return np.column_stack(
        (
            8 * np.arcsin(np.sqrt(np.minimum(1.0, 9 * a / 8))) ** 2,
            4 * np.arcsin(np.sqrt(b)) ** 2,
        )
    ) / (10 * D * H**2)


def radius(weights, alpha):
    return float(np.sqrt(np.sum(weights**2) * np.log(2 / alpha) / (2 * N)))


def cp(count, tail):
    lo = beta.ppf(tail, np.maximum(count, 1), N - count + 1)
    hi = beta.isf(tail, count + 1, np.maximum(N - count, 1))
    return np.where(count == 0, 0.0, lo), np.where(count == N, 1.0, hi)


def cut(info, tape, counts, steps, population):
    _, _, f, _ = observed(info, tape)
    m, dark = counts["misses"].astype(int), counts["dark"].astype(int)
    assert m.shape == (len(f), 120, 2) and dark.shape == (len(f), 42)
    # All trials from this branch can be ordered by largest observed count.
    # The exact one-sided binomial endpoint is nondecreasing in that count.
    worst = m.max(axis=(0, 1))
    tail = ALPHA / (steps * 240)
    top = np.where(worst == N, 1.0, beta.isf(tail, worst + 1, np.maximum(N - worst, 1)))
    guarded = bool((top < GUARD).all())
    # Divide the terminal allowance between all probability intervals and
    # two concentration intervals on the weighted detector totals per history.
    lo, hi = cp(m[-1], ALPHA / (4 * population * 240))
    if guarded:
        hi = np.minimum(hi, GUARD)
    lp = float((m[-1] / N * COEFF).sum())
    low = float((lower(lo) - COEFF * lo).sum())
    high = float((upper(hi) - COEFF * hi).sum()) if guarded else None
    k_weights = np.broadcast_to(COEFF, (120, 2))
    v_weights = 12 / np.bincount(np.ravel(info["faces"]))
    potential = float(dark[-1] @ v_weights / N)
    e = radius(k_weights, ALPHA / (4 * population))
    q = radius(v_weights, ALPHA / (4 * population))
    return dict(
        moves=int(np.count_nonzero(f)),
        writes=len(f),
        worst=worst.tolist(),
        guard_limit=top.tolist(),
        guarded=guarded,
        misses=m[-1].sum(0).tolist(),
        block_lower=lower(lo).sum(0).tolist(),
        linear=lp,
        remainder=[low, high],
        potential=potential,
        K=[
            max(float(lower(lo).sum()), lp - e + low),
            min(float(upper(hi).sum()), lp + e + high) if guarded else None,
        ],
        V=[max(0.0, potential - q), potential + q],
        squares=[float((k_weights**2).sum()), float(v_weights @ v_weights)],
    )


def compare(hi, lo):
    assert hi["moves"] >= lo["moves"]
    result = dict(
        extra=hi["moves"] - lo["moves"],
        linear=hi["linear"] - lo["linear"],
        potential=hi["potential"] - lo["potential"],
    )
    for key in ("K", "V", "remainder"):
        a, b = hi[key], lo[key]
        result[key] = [
            a[0] - b[1] if b[1] is not None else None,
            a[1] - b[0] if a[1] is not None else None,
        ]
    return result


def run():
    meta = manifest()
    population = len(meta["cases"])
    steps = sum(r["writes"] for r in meta["cases"].values())
    panel = {}
    for key, info, tape, counts in cases():
        _, name, side = key.split("/")
        panel.setdefault(name, {})[side] = cut(info, tape, counts, steps, population)
    assert len(panel) == 16 and population == 32
    for row in panel.values():
        a, b = row["a"], row["b"]
        row["more"] = "a" if a["moves"] >= b["moves"] else "b"
        row["comparison"] = compare(a, b) if row["more"] == "a" else compare(b, a)
    rows = [r["comparison"] for r in panel.values()]
    arms = [r[k] for r in panel.values() for k in ("a", "b")]
    n = len(rows)
    err = np.sqrt(
        np.sum([r["squares"] for r in arms], 0) * np.log(2 / ALPHA) / (2 * N * n**2)
    )
    lin, v = [np.mean([r[k] for r in rows]) for k in ("linear", "potential")]
    rem = []
    for side in (0, 1):
        x = [r["remainder"][side] for r in rows]
        rem.append(None if None in x else np.mean(x))
    a, b = rem
    kinetic = [
        None if a is None else lin + a - err[0],
        None if b is None else lin + b + err[0],
    ]
    pooled = dict(
        guarded=sum(r["guarded"] for r in arms),
        top=np.max([r["guard_limit"] for r in arms], axis=0).tolist(),
        smallest_K=min(r["K"][0] for r in arms),
        smallest_V=min(r["V"][0] for r in arms),
        error=err.tolist(),
        linear=lin,
        remainder=rem,
        K=kinetic,
        potential=v,
        V=[v - err[1], v + err[1]],
        greater_both=bool(kinetic[0] is not None and kinetic[0] > 0 and v > err[1]),
    )
    return dict(
        manifest=MANIFEST,
        receipts=digest(ROOT / "receipts.json"),
        shots=N,
        steps=steps,
        guard=GUARD.tolist(),
        pooled=pooled,
        cases=panel,
    )


if __name__ == "__main__":
    result = run()
    (HERE / "result.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
    print(result["pooled"])
