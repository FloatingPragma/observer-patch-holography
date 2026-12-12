"""Two local clock readings and work, with or without an oblique light ray."""

from fractions import Fraction
from hashlib import sha256
import json
from math import asin, atan, atanh, degrees, exp, log, radians, sin, sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
GAMMA = 0.5 / 137.036  # Illustrative Q=e, hbar=c=1. No measured conversion.


def regular_product(lam, z):
    """Mass-free solution parametrized by b/a and the outer to inner lapse."""
    if not lam > max(z, 1) or z <= 0:
        raise ValueError("The shell ratio must exceed both one and the clock ratio")
    if z == 1:
        return (lam - 1)**2 / lam
    k = (1 - z*z) / (lam*lam - z*z)
    v = sqrt(abs(1 - z*z) * (lam*lam - z*z)) / (lam + z*z)
    return (1 - 1/lam) * (atanh(v) if z < 1 else atan(v)) / sqrt(abs(k))


def regular(p, z):
    if p <= 0 or z <= 0:
        raise ValueError("Need positive work-duration product and lapse ratio")
    if z == 1:
        return 1 + (p + sqrt(p*p + 4*p)) / 2
    lo, hi = max(1, z), 2*max(1, z)
    while regular_product(hi, z) < p:
        hi *= 2
    return brentq(lambda t: -p if t == lo else regular_product(t, z) - p, lo, hi)


def annulus_product(lam, z, f):
    """Numerically integrate on 0 <= t <= 1 without subtracting near-equals."""
    if lam <= 1 or z <= 0 or f <= 0:
        raise ValueError("Need ordered shells and positive squared lapse")
    h = lam - 1
    d = 1 + lam + lam**2

    def integrand(t):
        x = 1 + h*t
        w = t*(1 + x + x*x)/d
        bow = h*h*t*(1-t)*(lam+x+1)/d
        return x / (bow + f*(1 - w + w*lam*z*z))

    integral, _ = quad(integrand, 0, 1, epsabs=1e-11, epsrel=1e-11, limit=200)
    return integral * h*h/lam


def annulus(p, z, lam):
    if p <= 0:
        raise ValueError("Need a positive product")
    def residual(t):
        return annulus_product(lam, z, exp(t)) - p

    lo, hi = -1, 1
    while residual(lo) < 0:
        lo *= 2
    while residual(hi) > 0:
        hi *= 2
    return exp(brentq(residual, lo, hi))


def geometry(p, z, lam, f, degrees_in=10):
    k = (lam - 1 - f*(lam*z*z - 1)) / (lam**3 - 1)
    mu = 1 - f - k
    if abs(mu) < 1e-14:
        mu = 0.0
    # The light ray must clear the maximum of F(x)/x^2 on the whole interval.
    peak = min(lam, max(1, 1.5*mu))
    critical = 1.0 if peak == 1 else sqrt(f / ((1 - mu/peak)/peak**2 - k))
    a = (1 - 1/lam) / (p*sqrt(f))  # a / T_a
    launch = sin(radians(degrees_in))
    return dict(radius_ratio=lam, inner_radius_over_half_time=a, F_inner=f,
                twice_mass_over_inner_radius=mu, Lambda_times_half_time_squared=3*k/a**2,
                critical_angle=degrees(asin(critical)),
                arrival_degrees=degrees(asin(z*launch/lam)) if launch < critical else None)


def compare(n, work, step, z, lam):
    p = n*step*work / (2*GAMMA)
    r = regular(p, z)
    f0 = (r*r-1) / (r*r-z*z)
    f = annulus(p, z, lam)
    theta = n*work*step
    return dict(round_trip_counts=n, product=p, full_phase=theta,
                offset_in_counts=n*(1-z),
                independent_standard_rotation_gap=theta*(1-z)*8/3,
                regular=geometry(p, z, r, f0), with_fixed_radius_ratio=geometry(p, z, lam, f))


def rotation_margin(trials, floor):
    # The two putative independent banks together use at most 64 settings.
    epsilon = sqrt(log(12800)/(2*trials))
    return 2*asin(8*sqrt(2)*epsilon/floor)


def rounded(value):
    if isinstance(value, dict):
        return {key: rounded(v) for key, v in value.items()}
    if isinstance(value, list):
        return [rounded(v) for v in value]
    if isinstance(value, float):
        return float(f"{value:.10g}")
    return value


def read():
    files = {"cuts": HERE.parent / "cuts/record.json",
             "modes": HERE.parents[1] / "catalogue/record.json",
             "tick": HERE.parent / "tick/record.json",
             "echo": HERE.parent / "echo/record.json"}
    inputs = {k: v.read_bytes() for k, v in files.items()}
    cuts, modes = [json.loads(inputs[k]) for k in ("cuts", "modes")]
    tick, echo = [json.loads(inputs[k]) for k in ("tick", "echo")]
    assert tick["cuts_sha256"] == sha256(inputs["cuts"]).hexdigest()
    assert echo["cut_sha256"] == cuts["sample_sha256"]
    for key in ("release", "run", "manifest_sha256"):
        assert cuts[key] == modes[key] == tick[key] == echo[key]
    pulse, blocked = [echo["sharp"][k]["sender"] for k in ("pulse", "blocked")]
    assert pulse[:2] == blocked[:2] and pulse[2] != blocked[2]
    assert Fraction(pulse[2]) - Fraction(blocked[2]) == Fraction(1, 9)
    assert all(x["inferred"]["isolated_product"] == "1/36" for x in tick["cases"])
    assert tick["cases"][0]["readings"][0]["rotation"] == ["2/27", "4/27"]
    forecast = tick["forecast"]
    margins = {str(n): rotation_margin(n, forecast["contrast_floor"])
               for n in (forecast["trials_per_bank"], modes["trials"])}
    assert {tuple(x["faces"]) for x in cuts["cases"]} == {
        tuple(x["faces"]) for x in modes["pairs"]
    }
    assert all(x["charged"]["work"] == "1/12" for x in cuts["cases"])
    work = float(Fraction(cuts["cases"][0]["charged"]["work"]))
    step = 1/3
    assert all(abs(x["means"]["from_noise"] - step) < 1e-9 for x in modes["pairs"])
    aa, bb = sorted((1-Fraction(x["means"]["cosine"]))/2 for x in modes["pairs"])
    assert (aa, bb) == (Fraction(1, 6), Fraction(7, 36))
    z, lam = sqrt((1-bb)/(1-aa)), sqrt(bb/aa)
    target = regular_product(lam, z)
    return rounded(dict(
        release=cuts["release"], run=cuts["run"], manifest_sha256=cuts["manifest_sha256"],
        sha256={k: sha256(v).hexdigest() for k, v in inputs.items()},
        free_return_count=2, calibrated_prompt_echo=False, measured_redshift=False,
        gamma_control=GAMMA,
        cut_work=work, phase_per_comparison=work*step, ratio_control=z,
        radius_ratio_control=lam, product_if_both_labels_hold=target,
        predicted_count=2*GAMMA*target/(work*step), rotation_margin_by_trials=margins,
        equal_clocks=compare(2, work, step, 1.0, lam),
        examples=[compare(n, work, step, z, lam) for n in (1, 2, 4)],
    ))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the receipt checks")
    print(json.dumps(read(), indent=2))
