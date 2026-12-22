"""Retrospective numerical balance check, with independent native work readings."""

import json
import numpy as np
from .read import HERE, meter, work, prices, evolve


def breakdown(x, i, j):
    change = x[j] - x[i]
    energy = change[0] + change[1]
    paid, remainder = x[i + 1 : j + 1, 3:].sum(0)
    np.testing.assert_allclose(change[2], paid + remainder, atol=1e-10, rtol=0)
    return np.array([energy, change[2], paid, remainder, change[2] - energy])


def price_for_arm(mesh, tape, f, i, j):
    active = np.zeros_like(f, float)
    active[i:j] = f[i:j]
    # The arms share their initial loop only. Later opening means are independent.
    B = prices.kick_matrix(mesh)
    w = active.copy()
    w[:-1] += active[1:]
    eta = prices.calibrate(B, w / 12)
    common = -np.sqrt(prices.LOOP_VAR) * (B.T @ eta[0])
    y, z = prices.instruments(tape)
    price = dict(
        joint=prices.combine(B, y, z, f, w / 12, 0),
        electric=prices.reading(prices.dot(w / 12, y), 3 * prices.sq(w / 12)),
    )
    _, _, readings = list(work.instrument(mesh, f, y, z))[1]
    v, C = readings["joint"]
    np.testing.assert_allclose(
        [v[i:j].sum(), C[i:j, i:j].sum()],
        [price["joint"]["value"], price["joint"]["se"] ** 2],
        atol=1e-10,
        rtol=0,
    )
    return price, common


def run():
    cuts = json.loads((HERE / "result.json").read_bytes())
    assert cuts["manifest"] == meter.MANIFEST
    arm, shared = {}, {}
    columns = ("raw", "modified", "work", "remainder", "correction")
    for key, info, tape, _ in meter.cases():
        row = cuts["cases"][key]
        i, j = row["i"], row["j"]
        loss, f, mesh = work.currents(info, tape)
        assert not np.any(loss[i:j]) and len(f) > 1
        d = tape["lo"][0] - tape["hi"][0]
        shifted = np.nextafter(d, np.copysign(np.inf, d))
        parts = np.array(
            [
                breakdown(evolve(info, z, f[:j], reference=ref), i, j)
                for z, ref in [(d, True), (d, False), (shifted, False)]
            ]
        )
        np.testing.assert_allclose(parts[:, 0], row["forecast"], atol=1e-9, rtol=0)
        price, coeff = price_for_arm(mesh, tape, f, i, j)
        _, seed, side = key.split("/")
        shared.setdefault(seed, {})[side] = coeff
        arm[key] = dict(
            i=i,
            j=j,
            terms=dict(zip(columns, parts[0], strict=True)),
            worst=abs(parts - parts[0]).max(),
            meter=price,
        )
    assert len(arm) == 32 and len(shared) == 16
    cov = {k: float(p["a"] @ p["b"]) for k, p in shared.items()}
    n = len(arm)
    terms = {k: np.mean([r["terms"][k] for r in arm.values()]) for k in columns}
    measured = {}
    for k in ("joint", "electric"):
        readings = [r["meter"][k] for r in arm.values()]
        v = sum(x["se"] ** 2 for x in readings) + (
            2 * sum(cov.values()) if k == "joint" else 0
        )
        measured[k] = prices.reading(sum(x["value"] for x in readings) / n, v / n**2)
    pooled = dict(
        terms=terms, worst=max(r["worst"] for r in arm.values()), meter=measured
    )
    return dict(
        cuts=meter.digest(HERE / "result.json"), cases=arm, shared=cov, pooled=pooled
    )


if __name__ == "__main__":
    result = run()
    (HERE / "correction.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
    print(result["pooled"])
