"""Read any element of the translated scalar span from exactly 72 incoming samples."""

import json

import sympy as sy

from .rail_caps import ACTIVE, HERE, Cut, decode, digest, encode, read
from .rail_harmonic import ORDERS, atlas, inv, simplify
from .rail_layers import positive
from .rail_power import circulation, displacements
from .rail_radiation import CHARTS, DEGREE, WIDTH, profile

RATIO_ERROR = sy.Rational(1, 10**5)
SURFACE = sy.Rational(45, 8)
INTERIOR = sy.Rational(5, 4)
OFFSET = sy.Rational(1, 16)
FIELD = sy.QQ.algebraic_field(sy.sqrt(5))


def exact(M):
    return M.to_DM(extension=True).convert_to(FIELD).to_dense()


def pulse(s):
    x = sy.Symbol("x")
    f = sy.Poly((1 - (x / WIDTH) ** 2) ** DEGREE, x)
    return [f.diff((x, i)).eval(s) for i in range(4)]


def normal(h, S):
    return sy.sqrt(h + S ** (-2))


def incoming(values, C, h):
    a, b, c = values[:3]
    return [-a, b - C * a, -c + 3 * C * b - (3 * C**2 - h) * a]


def calibrate(readings):
    """One unknown common gain. Unit inputs in the three degrees at the first centre."""
    a, b, c = readings
    if not a:
        raise ValueError("missing monopole normalization")
    C = b / a
    h = pulse(0)[2] + 3 * C**2 - c / a
    if C <= 0 or not (0 <= h < C * C):
        raise ValueError("outside the flat or static de Sitter family")
    r = 1 / C
    return h, r, sy.sqrt(1 - h * r * r)


def pilot(s):
    """Separate, broad calibration pulse supported on four visits each side of the centre."""
    if abs(s) >= 4:
        return [sy.S.Zero] * 4
    return [value / 16**j for j, value in enumerate(pulse(sy.Rational(s, 16)))]


def self_control(lags):
    """No fixed reciprocal direction has this incoming waveform on the specified dates."""
    ratio = pilot(2)[1] / pilot(1)[1]
    tests = {}
    for t in range(3, 8):
        if t < 5:
            test = ratio * (lags[t + 1] - lags[t - 1]) - (lags[t + 2] - lags[t - 2])
        else:
            test = lags[t - 4]
        margin = sy.Rational(29, 100)
        tests[str(t)] = list(map(str, positive(test - margin * sy.eye(9))))
    return {"odd_ratio": str(ratio), "positive_pivots_above_0.29": tests}


def same_probe(readings):
    """Three signed samples of one pure incoming quadrupole. The common gain is unknown."""
    left, centre, right = readings
    p, d, z, _ = pilot(1)
    q = pilot(0)[2]
    gain = (p * centre - (left + right) / 2) / (z - p * q)
    if not gain:
        raise ValueError("no pulse response")
    C = (right - left) / (6 * d * gain)
    h = 3 * C * C + q + centre / gain
    return gain, C, h


def tolerance(readings, eps=RATIO_ERROR):
    """Enclose h given errors in even and odd ratios, with a registered timing and profile."""
    left, centre, right = readings
    u, v = (left + right) / (2 * centre), (right - left) / (2 * centre)
    p, d, z, _ = pilot(1)
    q = pilot(0)[2]
    gain = sorted((p - w) / (z - p * q) for w in [u - eps, u + eps])
    if gain[0] <= 0:
        raise ValueError("normalization interval includes zero")
    cs = [a / (3 * d * g) for a in (v - eps, v + eps) for g in gain]
    assert min(cs) > 0
    return 3 * min(cs) ** 2 + q + 1 / gain[1], 3 * max(cs) ** 2 + q + 1 / gain[0]


def kernels(reg, h, S, s):
    Y, H, M, _, _ = reg
    C = normal(h, S)
    v = pulse(s)
    a = incoming(v, C, h)
    b = [y / m[0] for y, m in zip(incoming(v[1:], C, h), profile(h), strict=True)]

    def table(x):
        return Y * sy.diag(*(x[i] for i in ORDERS))

    primary = simplify(table(a) * inv(M))
    dual = simplify(table(b) * inv(H) * M.T)
    return primary, dual


def trail(alpha, lags):
    delayed = sy.zeros(15 * 9, alpha.cols)
    for k, K in enumerate(lags[1:], 1):
        for t in range(8):
            j = 9 * (k + t)
            delayed[j : j + 9, :] += K * alpha[9 * t : 9 * t + 9, :]
    return delayed


def solve(primary, dual, kept, lags, signals):
    """Subtract only recovered past slots and invert a single 9 by 9 matrix."""
    left = exact(primary[kept, :]).inv()
    sub = exact(dual[kept, :])
    keys = [exact(K) for K in lags]
    found = []
    for j, Y in enumerate(signals):
        y = Y.extract(kept, list(range(Y.shape[1])))
        if j:
            v = keys[1] * found[j - 1]
            for k in range(2, j + 1):
                v += keys[k] * found[j - k]
            y -= sub * v
        found.append(left * y)
    return sy.Matrix.vstack(*[v.to_Matrix() for v in found])


def sample(F, G, a, b, count):
    result = []
    f, g = exact(F), exact(G)
    for j in range(count):
        u, v = a[9 * j : 9 * j + 9, :], b[9 * j : 9 * j + 9, :]
        result.append(f * exact(u) + g * exact(v))
    return result


def make():
    c = Cut()
    cap = read("rail_caps")
    pool = read("rail_pool")
    full = [decode(v) for v in cap["responses"]]
    lags = [z[list(ACTIVE), list(ACTIVE)] for z in full]
    alpha = displacements(cap, full, circulation(cap))[:, [0, 1, 4]]
    # Three mean displacements plus all 72 unit inputs.
    inputs = sy.eye(72).row_join(alpha)
    a = inputs.col_join(sy.zeros(63, inputs.cols))
    b = trail(inputs, lags)
    regs = {name: atlas(c, name, cap, pool) for name in ("P", "Q")}
    charts = {}
    for tag, h in CHARTS.items():
        C = normal(h, SURFACE)
        h0, r0, n0 = calibrate([7 * v for v in incoming(pulse(0), C, h)])
        assert (h0, r0, n0) == (h, 1 / C, 1 / (C * SURFACE))
        trial = [incoming(pilot(v), C, h)[2] for v in range(-2, 3)]
        triple = trial[1:4]
        gain, cc, hh = same_probe(triple)
        assert gain == 1 and cc == C and hh == h
        assert all(
            gain * incoming(pilot(v), cc, hh)[2] == trial[v + 2] for v in (-2, 2)
        )
        assert same_probe([-3 * v for v in triple]) == (-3, C, h)
        interval = tolerance(triple)
        assert (
            h - sy.Rational(36, 10**6)
            < interval[0]
            < h
            < interval[1]
            < h + sy.Rational(36, 10**6)
        )
        F, G = kernels(regs["P"][1], h, SURFACE, 0)
        tube = sample(F, G, a, b, 8)
        I, J = kernels(regs["P"][1], h, INTERIOR, OFFSET)
        hidden = sample(I, J, a, b, 15)
        for note, reg in regs.values():
            f, g = kernels(reg, h0, SURFACE, 0)
            assert F == f and G == g
            found = solve(f, g, note["selected"], lags, tube)
            assert found == inputs
            i, j = kernels(reg, h0, INTERIOR, OFFSET)
            assert (I, J) == (i, j)
        charts[tag] = {
            "surface_S": str(SURFACE),
            "quadrupole_visits_minus_two_through_two": list(map(str, trial)),
            "curvature_interval_at_ratio_error_1e-5": list(map(str, interval)),
            "first_unit_readings": list(map(str, incoming(pulse(0), C, h))),
            "recovered_h_r_N": list(map(str, [h0, r0, n0])),
            "interior_S": str(INTERIOR),
            "interior_null_offset": str(OFFSET),
            "interior_lapse": str(1 / (normal(h, INTERIOR) * INTERIOR)),
            "AD_AC_changed_AD_at_bearing_zero": encode(
                sy.Matrix.vstack(
                    *[v.extract([0], [72, 73, 74]).to_Matrix() for v in hidden]
                ).evalf(12)
            ),
        }
    return {
        "scope": "2a to 2b. Constructed scalar value histories after a supplied radial and angular registration. Linear coordinates on the finite solution space. The two physical instruments are not measured.",
        "source": cap["source"],
        "inputs": {
            f: digest(HERE / f)
            for f in (
                "rail_caps.json",
                "rail_harmonic.json",
                "rail_power.json",
                "rail_radiation.json",
            )
        },
        "per_chart": {
            "samples": 72,
            "held_surface_samples": 24,
            "interior_samples": 180,
            "basis_size": 72,
            "additional_active_means": 3,
        },
        "charts": charts,
        "native_self_control": self_control(lags),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
