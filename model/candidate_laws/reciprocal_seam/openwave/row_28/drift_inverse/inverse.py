"""Synthetic six-drift contrast. Invert exactly on printed readings and bound all errors."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
RATES = HERE.parent/"acoustic_scale/projection.json"
# Exact redshift labels for the designed comparison. Last line withheld.
X = tuple(map(F, ("1.1", "1.5", "2.6", "4.2", "6", "3.5")))
UNIT = F("299792.458")*10**5*315576000/F("3.0856775814913673e19")


def row(x, v):
    return [2*v, x, x*x, 1/x**2, F(1)]


def dot(a, b):
    return sum(u*v for u, v in zip(a, b, strict=True))


def matrix_inverse(a):
    """Gauss–Jordan elimination with no regularization."""
    n = len(a)
    aug = [r+[F(i == j) for j in range(n)] for i, r in enumerate(a)]
    for j in range(n):
        k = next((i for i in range(j, n) if aug[i][j]), None)
        if k is None:
            raise ValueError("No unique solution")
        aug[k], aug[j] = aug[j], aug[k]
        aug[j] = [v/aug[j][j] for v in aug[j]]
        for i in range(n):
            if i != j:
                aug[i] = [u-aug[i][j]*v for u, v in zip(aug[i], aug[j], strict=True)]
    return [r[n:] for r in aug]


def solve(drifts):
    v = [F(x)/UNIT for x in drifts]
    a = [row(x, y) for x, y in zip(X, v, strict=True)]
    inv = matrix_inverse(a[:-1])
    fit = [dot(r, [z*z for z in v[:-1]]) for r in inv]
    w = [dot(a[-1], col) for col in zip(*inv, strict=True)]
    return v, fit, inv, w, v[-1]**2-dot(a[-1], fit)


def bound(drifts, tolerance):
    """Enclose the exact inverse for any simultaneous errors on all six lines."""
    v, fit, inv, w, residual = solve(drifts)
    e = F(tolerance)/UNIT
    if e < 0:
        raise ValueError("Negative tolerance")
    noise = [e*(2*abs(z-fit[0])+e) for z in v]
    den = 1-2*e*sum(map(abs, inv[0]))
    if den <= 0:
        # The new first column is a rank-one update. An error of this size,
        # opposite the signs of the first row of F, makes the determinant zero.
        eps = 1/(2*sum(map(abs, inv[0])))
        bad = [x-(eps if c > 0 else -eps) for x, c in zip(v[:-1], inv[0], strict=True)]
        assert eps <= e and dot(inv[0], [2*x for x in bad]) == 0
        return {"bounded": False, "singular_at_cm_s_per_decade": float(eps*UNIT)}
    db = dot(list(map(abs, inv[0])), noise[:-1])/den
    noise = [z+2*e*db for z in noise]
    dl = dot(list(map(abs, inv[3])), noise[:-1])
    dr = noise[-1]+dot(list(map(abs, w)), noise[:-1])
    da, drad, dc = [dot(list(map(abs, inv[j])), noise[:-1]) for j in (1, 2, 4)]
    home_min = fit[1]-da+fit[2]-drad+fit[3]-dl+fit[4]-dc+max(0, abs(fit[0])-db)**2
    k = 10**8
    lo = isqrt(int(max(0, fit[3]-dl)*k*k))
    hi = isqrt(int(max(0, fit[3]+dl)*k*k))+1
    return dict(bounded=True, dust_lower=float(fit[1]-da), radiation_lower=float(fit[2]-drad),
                home_squared_lower=float(home_min), positive_expansion_certified=min(fit[0]-z for z in v) > db+e,
                vacuum_rate_if_real=[lo/k, hi/k] if fit[3]+dl >= 0 else None,
                vacuum_square_positive=fit[3] > dl, sixth_residual_radius=float(dr),
                sixth_excludes_family=abs(residual) > dr)


def generate(rate, shift="0", exponent="-2"):
    """Nonflat controls with independently varied vacuum rate, shared offset and sign."""
    with localcontext() as ctx:
        ctx.prec = 65
        rate = Decimal(str(rate))
        home = (Decimal("1400") + Decimal(".4") - 40 + rate**2).sqrt()
        lines = []
        for f in X:
            x = Decimal(f.numerator)/f.denominator
            d = 1400*x + Decimal(".4")*x*x - 40 + rate**2*x**Decimal(exponent)
            v = (home-d.sqrt())*UNIT.numerator/UNIT.denominator+Decimal(shift)
            lines.append(format(v, ".14f"))
        return lines


def report():
    source = sha256(RATES.read_bytes()).hexdigest()
    assert source == "44b11c25b4137aaf0306898519c96142a653cd497ba5ced375f700a0e3f3ace6"
    sky = json.loads(RATES.read_text())["DR2"]
    h, other = [sky[key]["fixed_vacuum_rate_km_s_Mpc"] for key in ("screen", "Planck_reference")]
    controls = dict(screen=generate(h), shifted=generate(h, "3.25"),
                    other_rate=generate(other), changing=generate(h, exponent="-2.01"))
    out = {}
    for case, data in controls.items():
        v, fit, inv, w, residual = solve(data)
        out[case] = dict(cm_s_per_decade=data, coefficients=list(map(float, fit)),
                         held_residual=float(residual),
                         simultaneous={e: bound(data, e) for e in ("0.000001", "0.00005", "0.01")})
    a, b = solve(controls["screen"]), solve(controls["shifted"])
    assert a[1][1:4] == b[1][1:4] and a[-1] == b[-1]
    for key, rate in (("screen", h), ("other_rate", other)):
        result = out[key]["simultaneous"]["0.00005"]
        lo, hi = result["vacuum_rate_if_real"]
        assert lo < rate < hi and not result["sixth_excludes_family"]
        assert result["positive_expansion_certified"] and result["vacuum_square_positive"]
    try:
        solve(["0"]*6)
    except ValueError:
        pass
    else:
        raise AssertionError("Flat drifts have no unique inverse")
    return dict(inputs_sha256=source, redshifts=[float(x-1) for x in X],
                scope="Designed first derivatives, no observed drifts. Last line withheld.",
                coefficients=["H0 plus offset", "dust", "radiation", "vacuum", "curvature minus intercept squared"],
                controls=out)


if __name__ == "__main__":
    output = HERE/"controls.json"
    data = json.dumps(report(), indent=2, allow_nan=False)+"\n"
    if sys.argv[1:] == ["--check"]:
        if output.read_text() != data:
            raise SystemExit("Receipt mismatch")
    elif not sys.argv[1:]:
        output.write_text(data)
    else:
        raise SystemExit("usage: inverse.py [--check]")
