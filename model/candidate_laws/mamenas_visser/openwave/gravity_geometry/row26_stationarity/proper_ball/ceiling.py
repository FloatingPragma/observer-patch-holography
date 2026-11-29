"""Independent dual certificate and experimental repeat on maximum-entropy materials."""

from decimal import Decimal, localcontext
import hashlib
import math

from interval import Band, shape, volume_normalized
from material import REFERENCE, basis, compress, group, lengths, setting
from replay import (
    HERE,
    length_and_spectrum,
    observed_entropy,
    ordinary_derivatives,
    read,
)


def certificate(panel, edges, features):
    # Verify printed binary64 multipliers as literal rationals. High precision
    # exp/ln and a padding much larger than the sum of all rounding errors
    # give an independent bound on the dual certificate at the target moments.
    with localcontext() as ctx:
        ctx.prec = 48
        coeff = [Decimal.from_float(v) for v in setting(panel["arm"], panel["t"])[:3]]
        moments = [coeff[group(e)] / (20 if group(e) == 2 else 5) for e in edges]
        lm = list(map(Decimal.from_float, panel["multipliers"]))
        weights = [
            sum(
                (s * weight for s, weight in zip(row, lm, strict=True)), Decimal(0)
            ).exp()
            for row in features
        ]
        z = sum(weights)
        p = [w / z for w in weights]
        actual = [sum(w * s for w, s in zip(p, f, strict=True)) for f in zip(*features)]
        padding = Decimal("1e-37")
        error = max(abs(m - v) for m, v in zip(moments, actual, strict=True)) + padding
        minimum = min(p) - padding
        assert minimum > Decimal("0.00015") and sum(map(abs, lm)) < 2
        assert error < Decimal("1e-13")
        # Subtract the residual by adding an orthogonal Walsh mode per edge.
        # This gives a strictly positive feasible word law. Its relative
        # entropy from the Gibbs trial is bounded by its Pearson chi-square.
        n, k = len(p), len(moments)
        assert minimum > k * error / n
        gap = k * error**2 / (n * minimum) + padding
        dual = z.ln() - sum(weight * v for weight, v in zip(lm, moments, strict=True))
        # Hessian is the pair-statistic covariance. On the radius-r ball
        # each word keeps probability >= p_min exp(-2 sqrt(k) r).
        # Uniform Walsh orthogonality lower bounds every eigenvalue by
        # n p_min exp(-2 sqrt(k)r), so the exact optimum is within r.
        radius = Decimal("1e-9")
        hessian = n * minimum * (-2 * Decimal(k).sqrt() * radius).exp()
        assert Decimal(k).sqrt() * error < hessian * radius
        return (
            [float(w) for w in p],
            float(dual),
            float(gap),
            float(error),
            float(minimum),
        )


def check():
    from local_score import compare

    d = read("equilibrium.json.gz")
    x = read("material.json.gz")
    compare(d, x)
    assert (
        d["design"]
        == hashlib.sha256((HERE / "EQUILIBRIUM_DESIGN.md").read_bytes()).hexdigest()
    )
    edges = d["constrained_edges"]
    visible = x["visible"]
    indexed = {a: i for i, a in enumerate(visible)}

    def columns(u, i):
        return 1 - 2 * ((u >> indexed[i]) & 1)

    features = [
        tuple(columns(u, i) * columns(u, j) for i, j in edges) for u in range(2048)
    ]
    parity = [1 - 2 * (u.bit_count() % 2) for u in range(2048)]
    target = shape(*map(Band, lengths(*REFERENCE[:3])))[1]
    data = {}
    gaps = []
    errors = []
    mins = []
    for panel in d["panels"]:
        name, t = panel["arm"], panel["t"]
        q, dual, gap, error, minimum = certificate(panel, edges, features)
        gaps.append(gap)
        errors.append(error)
        mins.append(minimum)
        for variant in panel["variants"]:
            phase = variant["phase"]
            trial = [v + phase * s / 2048 for v, s in zip(q, parity, strict=True)]
            hidden = [
                sum(
                    w * columns(u, j)
                    for w, j in zip(
                        variant["hidden_weights"], d["neighbors"], strict=True
                    )
                )
                for u in range(2048)
            ]
            assert min(trial) > 0 and max(map(abs, hidden)) < 1
            coeff = panel["setting"]
            for j in d["neighbors"]:
                actual = sum(
                    p * c * columns(u, j)
                    for u, (p, c) in enumerate(zip(trial, hidden, strict=True))
                )
                k = group((4, j))
                assert abs(actual - coeff[k] / (20 if k == 2 else 5)) < 2e-13
            direct = -math.fsum(v * math.log(v) for v in trial)
            assert abs(dual - direct - variant["relative_entropy"]) < 4e-13
            if phase:
                assert variant["relative_entropy"] > 0.00049
            if variant["joint_sector"] is not None:
                obs = observed_entropy(variant["joint_sector"], trial)
                result = length_and_spectrum(variant, x)
                area = volume_normalized(result[1], target)
                assert area.covers(panel["mesh"][0]) and shape(*result[1])[1].covers(
                    target.mid()
                )
                assert obs.covers(direct)
                data[name, t, phase] = (obs, area)
    ref = d["panels"][0]
    assert ref["arm"] == "ordinary"
    # Measured finite area responses and Gibbs-envelope derivatives are
    # calculated by separate routes; only the pole response calibrates price.
    derivative = ordinary_derivatives(
        [basis(i, x["edges"], visible) for i in range(4096)],
        [compress(i, visible) for i in range(4096)],
        x["edges"],
    )
    prices = {}
    for name in ("pole", "belt"):
        dmean = (
            int(name == "pole") / 5,
            derivative[name]["lower_pole_derivative"] / 5,
            int(name == "belt") / 20,
        )
        ds = -sum(
            v * dmean[group(e)] for v, e in zip(ref["multipliers"], edges, strict=True)
        )
        prices[name] = -ds / derivative[name]["area"]
        print("Maximum-entropy ordinary", name, "dH", ds, "price", prices[name])
    assert abs(prices["pole"] - prices["belt"]) > 0.1
    a, b = (derivative[name]["area"] for name in ("pole", "belt"))
    floor = abs(prices["pole"] - prices["belt"]) * a * b / (a + b)
    assert floor > 0.0004738
    print("Minimum ordinary stationarity error over every shared price", floor)
    for t in (1 / 32, 1 / 64):
        s, sa = data["pole", t, 0]
        s0, sa0 = data["pole", -t, 0]
        b, ba = data["belt", t, 0]
        b0, ba0 = data["belt", -t, 0]
        eta = -(s - s0) / (sa - sa0)
        residual = (b - b0 + eta * (ba - ba0)) / (2 * t)
        assert eta.low > 0 and residual.high < 0
        print(
            "Held equilibrium ordinary price",
            t,
            eta.pair(),
            "belt residual",
            residual.pair(),
        )
    h0 = data["ordinary", 0, 0][0]
    for phase in (-1 / 32, 1 / 32):
        diff = h0 - data["ordinary", 0, phase][0]
        assert diff.low > 0
        print("Ordinary optimum minus parity-displaced material", phase, diff.pair())
    print(
        "Ordinary entropy ceiling",
        h0.pair(),
        "max moment error",
        max(errors),
        "largest dual gap",
        max(gaps),
        "smallest exposed-word probability",
        min(mins),
    )
    print("Finite equilibrium ceiling checks passed.")


if __name__ == "__main__":
    check()
