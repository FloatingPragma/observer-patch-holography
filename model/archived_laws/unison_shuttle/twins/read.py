"""Two complete histories with a shared first label. Price each arm separately."""

import json
from pathlib import Path

import numpy as np

from .. import records, response
from ..cycles import prices


HERE = Path(__file__).parent
ROOT = HERE / "sample"
PRICES = ("first", "mid")
METERS = ("opening", "loop", "joint", "difference")


def arm(info, tape):
    start, end, f, mesh = response.observed(info, tape)
    T = len(f)
    if not T or not np.all(end[-1] == 1) or not np.any(start[0] == 0):
        raise ValueError("expected a nonempty cancellation history")
    y, z = prices.instruments(tape)
    B = prices.kick_matrix(mesh)
    n = int(np.count_nonzero(f))
    reference = prices.measure(mesh, tape, f, f.astype(float))
    data = dict(writes=T, moves=n, gauss=reference["gauss"])
    shared = {}
    lag = np.zeros_like(f)
    lag[:-1] = f[1:]
    for name, w, k in (("first", lag / 6, n / 12), ("mid", (f + lag) / 12, 0.0)):
        values, errors = {}, {}
        for instrument, eta in (
            ("opening", np.zeros_like(w)),
            ("loop", prices.suffix(w)),
            ("joint", prices.calibrate(B, w)),
        ):
            alpha = w - prices.adjoint(eta)
            beta = -(B.T @ eta.T).T
            if instrument == "loop":
                np.testing.assert_allclose(alpha, 0, atol=1e-10)
                alpha.fill(0)
            values[instrument] = (
                k + prices.dot(eta, f) + prices.dot(alpha, y) + prices.dot(beta, z)
            )
            errors[instrument] = alpha, beta
        values["difference"] = values["opening"] - values["loop"]
        errors["difference"] = errors["opening"][0], -errors["loop"][1]
        rows = {}
        for m, (alpha, beta) in errors.items():
            variance = 3 * prices.sq(alpha) + prices.LOOP_VAR * prices.sq(beta)
            rows[m] = prices.reading(values[m], variance)
            # Only the first corner errors are shared, unless the first
            # close was terminal. In that case y[0] is shared as well.
            shared[name, m] = np.r_[
                np.sqrt(prices.LOOP_VAR) * beta[0],
                np.sqrt(3) * alpha[0] if T == 1 else np.empty(0),
            ]
        for m, ref in (("opening", "electric"), ("joint", "joint")):
            for key in ("value", "se"):
                np.testing.assert_allclose(
                    rows[m][key], reference[name][ref][key], atol=1e-9
                )
        data[name] = rows
    return data, shared


def compare(a, b):
    first, second = a[0], b[0]
    if (first["writes"] == 1) != (second["writes"] == 1):
        raise ValueError("inconsistent first stop")
    same = first["writes"] == 1
    if same and first != second:
        raise ValueError("different single-write readings")
    np.testing.assert_allclose(first["gauss"], second["gauss"], atol=1e-8)
    sign = 1 if first["moves"] >= second["moves"] else -1
    out = dict(
        more="a" if sign == 1 else "b",
        moves=abs(first["moves"] - second["moves"]),
        gauss=0.0,
    )
    for p in PRICES:
        out[p] = {}
        for m in METERS:
            x, y = first[p][m], second[p][m]
            cov = float(a[1][p, m] @ b[1][p, m])
            var = x["se"] ** 2 + y["se"] ** 2 - 2 * cov
            if var < -1.0e-9 or (same and abs(var) > 1.0e-9):
                raise ArithmeticError("invalid contrast variance")
            value = sign * (x["value"] - y["value"])
            out[p][m] = dict(
                **prices.reading(value, 0 if same else max(var, 0.0)), shared_cov=cov
            )
    return dict(a=first, b=second, contrast=out)


def pooled(cases):
    contrasts = [r["contrast"] for r in cases.values()]
    n = len(contrasts)
    out = dict(starts=n, ties=sum(c["moves"] == 0 for c in contrasts))
    for label, scale in (("sum", 1), ("mean", n)):
        rows = dict(moves=sum(c["moves"] for c in contrasts) / scale)
        for p in PRICES:
            rows[p] = {}
            for m in METERS:
                parts = [c[p][m] for c in contrasts]
                x = sum(d["value"] for d in parts) / scale
                variance = sum(d["se"] ** 2 for d in parts) / scale**2
                rows[p][m] = dict(
                    **prices.reading(x, variance),
                    z=float(x / np.sqrt(variance)) if variance else None,
                )
        out[label] = rows
    joint = [out["mean"][p]["joint"] for p in PRICES]
    out["clears_both"] = all(r["z"] is not None and r["z"] >= 5 for r in joint)
    out["mixture_lower"] = min(r["value"] - 5 * r["se"] for r in joint)
    return out


def run():
    arms = {}
    for key, info, tape in records.cases(ROOT):
        policy, name, side = key.split("/")
        if policy != "shuttle" or side not in {"a", "b"} or info["level"] != 1:
            raise ValueError("unexpected preparation")
        arms.setdefault(name, {})[side] = arm(info, tape)
    if len(arms) != 16 or any(set(row) != {"a", "b"} for row in arms.values()):
        raise ValueError("missing matched starts")
    cases = {name: compare(pair["a"], pair["b"]) for name, pair in arms.items()}
    return dict(
        manifest=records.booking.digest(ROOT / "manifest.json"),
        cases=cases,
        pooled=pooled(cases),
    )


if __name__ == "__main__":
    data = run()
    (HERE / "results.json").write_text(
        json.dumps(data, indent=1, allow_nan=False) + "\n"
    )
    print(json.dumps(data["pooled"], indent=1))
