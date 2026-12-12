"""Separate the two optical deficits. Read existing bursts and signed controls."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(name):
    return json.loads((HERE.parent / name).read_bytes())


def digest(name):
    return sha256((HERE.parent / name).read_bytes()).hexdigest()


def weighted_flux(a, b, x, y):
    """Areas here divided by 4 pi, so this returns mass-length units."""
    return (b * y - a * x) / (b * b - a * a)


def angular_flux(a, b, x, y):
    return (y / b**2 - x / a**2) / (2 * (1 / a - 1 / b))


def radial(R, shells, clock):
    """First variations at radial coordinate R. Divide areas/volumes by 4 pi.

    A shell at d changes the radial mass by mu and the lapse potential
    by -v/max(r,d). Integrate the two metric volume forms independently.
    """
    dV = Q(0)
    dVo = Q(0)
    nu = Q(0)
    for d, mu, v in shells:
        assert 0 < d <= R <= clock
        # Only exterior radial intervals see this shell in the spatial metric.
        radial_part = mu * (R**2 - d**2) / 2
        # The inner contribution is a constant lapse. Outside, integrate 1/r.
        inside = v * (1 / clock - 1 / d) * d**3 / 3
        outside = v * ((R**3 - d**3) / (3 * clock) - (R**2 - d**2) / 2)
        dV += radial_part
        dVo += radial_part - 3 * (inside + outside)
        nu += v * (1 / clock - 1 / R)
    # Shift the radial boundary to return each volume to its original value.
    proper_shift = -dV / R**2
    optical_shift = -dVo / R**2
    proper = -2 * R * proper_shift
    same_boundary = -2 * R * proper_shift + 2 * R**2 * nu
    optical = -2 * R * optical_shift + 2 * R**2 * nu
    return proper, same_boundary, optical


def control(name, shells, clock):
    a, b = Q(4), Q(8)
    pa, ta, oa = radial(a, shells, clock)
    pb, tb, ob = radial(b, shells, clock)
    mu = weighted_flux(a, b, pa, pb)
    clock_mass = angular_flux(a, b, ta - pa, tb - pb)
    optical_mass = weighted_flux(a, b, oa - pa, ob - pb)
    assert mu == sum(m for _, m, _ in shells)
    assert clock_mass == optical_mass == sum(v for _, _, v in shells)
    if clock_mass == mu:
        assert weighted_flux(a, b, oa, ob) == 2 * mu
        if clock >= 2 * b:
            assert ta <= 0 and tb <= 0
    return dict(
        name=name,
        reference=str(clock),
        shells=[[str(z) for z in s] for s in shells],
        inner_P_T_O=list(map(str, (pa, ta, oa))),
        outer_P_T_O=list(map(str, (pb, tb, ob))),
        proper_mass=str(mu),
        from_same_surfaces=str(clock_mass),
        from_two_volumes=str(optical_mass),
        inward_release_at_8=str(clock_mass / b**2),
    )


def controls():
    # Same positive spatial mass on every control. Change the lapse independently.
    base = [(Q(1), Q(1, 100)), (Q(3), Q(1, 50))]

    def model(name, factor, ref=24):
        return control(name, [(r, m, factor * m) for r, m in base], Q(ref))

    return [
        model("matched", 1),
        model("near_reference", 1, 8),
        model("constant_lapse", 0),
        model("reversed", -1),
        control(
            "different_interior_moments",
            [(Q(1), Q(1, 100), Q(3, 100)), (Q(3), Q(1, 50), 0)],
            Q(24),
        ),
    ]


def measured():
    flash = load("listen.json")
    offers = load("all.json")
    pulses = load("pulses.json")
    assert flash["source_sha256"] == digest("all.json")
    assert offers["pulse_sha256"] == digest("pulses.json")
    q = Q(offers["refusal"])
    k = q / (1 + q)
    factor = 1 - 2 * k
    assert factor == Q(225, 287)
    out = []
    for block, arms in zip(flash["panels"], pulses["records"], strict=True):
        assert (block["home"], block["full"]) == (arms["home"], arms["full"])
        panel = next(
            p
            for p in offers["panels"]
            if p["home"] == block["home"] and p["full"] == block["full"]
        )
        priority = panel["priorities"]
        obs = {arm["peer"]: arm["filters"] for arm in arms["arms"]}
        low, _, high = block["predictions"][:3]
        for case in (low, high):
            assert Q(case["y_absent"]) == (16 * Q(case["work"]) - 27) / 245
        dp = Q(high["y_absent"]) - Q(low["y_absent"])
        assert dp > 0 and Q(high["mean_loss"]) - Q(low["mean_loss"]) == factor * dp
        rows = []
        for i in range(3):
            y, b, c = [obs[peer][i] for peer in priority]
            assert y["z"] == b["z"] == c["z"]
            slope = y["observed"] - float(k) * (b["observed"] + c["observed"])
            delta = high["observed"][i] - low["observed"][i]
            assert slope > 0 and abs(delta - slope * float(dp)) < 3e-9
            rows.append(
                dict(z=y["z"], slope=round(slope, 10), high_minus_low=round(delta, 10))
            )
        out.append(dict(home=block["home"], full=block["full"], filters=rows))
    return dict(
        release=flash["release"],
        manifests=flash["manifests"],
        sha256={n: digest(n) for n in ("listen.json", "all.json", "pulses.json")},
        delta_p=str(dp),
        regular_slope=str(factor),
        regular_loss=str(factor * dp),
        panels=out,
    )


def calculate():
    return dict(
        units="Synthetic controls in geometric units, P T O divided by 4 pi. Measured filter losses in optical chart units only.",
        angular_chart=measured(),
        synthetic_shell_controls=controls(),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    report = calculate()
    if ap.parse_args().verify:
        assert json.loads((HERE / "readings.json").read_bytes()) == report
        print("Verified 12 optical slopes and five exact shell controls.")
    else:
        print(json.dumps(report, indent=2))
