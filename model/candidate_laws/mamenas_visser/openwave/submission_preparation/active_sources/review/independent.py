"""Evaluate all four independent reductions from a restored RER source root."""

import argparse
import json
from pathlib import Path
from math import pi
import numpy as np
from scipy.stats import binom
from cosmology import astronomy, information, timing
from laboratories import ball, recoil
from routes import all_data
from primaries import official, provenance
from deep_angular import formation_endpoints, go

HERE = Path(__file__).resolve().parent
OW = HERE.parents[2]


def rows(g, usb=None):
    local = recoil(g / "row19_overlap/stress_balance")
    geo = ball(g / "row26_stationarity/proper_ball")
    routes = all_data(g / "row27_metric/source_rays", usb)
    skydir = g / "row28_level/survey_clocks"
    clocks = timing(skydir, usb)
    probs = np.array([binom.pmf(np.arange(257), 256, p) for p in (1 / 3, 0.5)])
    full = information(probs)
    silent = {}
    for lev, degree in routes["degrees"].items():
        d = np.array(degree, dtype=np.int64)
        n = int(d.sum())
        tags = int(d @ np.array([3, 2, 1, 0]) // 2)
        silent[lev] = dict(
            count=tags,
            triangles=n,
            silent_fraction=2 * tags / (3 * n),
            full_transcript_floor_nats_per_triangle=full * tags / n,
        )
    assert abs(full - 0.6841403242) < 1e-9 and silent["6"]["count"] == 96332
    # A repeated sign counterexample has the same single-visit marginals and carries less information.
    one = information(np.array([[2 / 3, 1 / 3], [0.5, 0.5]]))
    geometry_dir = g / "row28_level/level202_gateway"
    deep = {}
    if geometry_dir.is_dir():
        first = go(geometry_dir, 172)
        second = go(geometry_dir, 215)
        assert first == second
        alternate = go(geometry_dir, 172, omit_radial=True)
        level = first["202"]
        assert level["in_ledger_order"][0] == ["silent", [0], [3]]
        assert min(level["first_gateway_port_margins"]) > 0.25
        assert level["corner_ports"] == ["silent", [1], [2]]
        assert min(level["fixed_corner_port_margins"]) > 0.25
        assert all(
            not v["archival_compared"].get("materialized_choice_outside_angular")
            for v in first.values()
        )
        deep = dict(
            two_precisions_agree=True,
            angular=first,
            unique_native_cells_checked=formation_endpoints(geometry_dir, usb),
            level202_angular_floor=1.5
            * full
            * level["minimum_silent_fraction_one_sided_99"],
            when_radial_is_dropped=alternate["202"]["random_counts"],
        )
    sky = astronomy(skydir)
    vacuum = {}
    if deep:
        kernel = 3 * pi * 1e122 / (20 * 4**202)
        cap = kernel / deep["level202_angular_floor"]
        low = kernel / clocks["upper_first_click"]
        sky95 = sky["direct_joint"]["central95"]
        assert cap < sky95[0] < sky95[1] < low
        vacuum = dict(
            kernel=kernel,
            complete_signed_horizon_99_sampling_upper=cap,
            pure_first_departure_horizon_lower=low,
            released_joint_central95=sky95,
            sky_price_interval=[kernel / sky95[1], kernel / sky95[0]],
        )
    return dict(
        level202=deep,
        conditional_vacuum_in_1e_minus122=vacuum,
        recoils=local,
        material_ball=geo,
        receiving_stations=routes,
        survey=sky,
        native_clocks=clocks,
        silent_gates=dict(
            fair_independent_256=full,
            one_duplicated_256=one,
            single_global_sector_bit_upper_nats=np.log(2),
            uniform_level202_one_global_bit_price_ceiling=np.log(2) / (20 * 4**202),
            screens=silent,
        ),
        changed_readouts=dict(
            negative_energy_extra_isotropic_pressure=[-1, 1],
            pricing_sign_flipped=True,
            alternate_attenuation_at_fixed_outlet_share=[0.4, 0.2],
            common_share=2 / 3,
        ),
    )


def serialize(out):
    return json.dumps(out, indent=2, sort_keys=True, default=lambda x: x.item())


def main():
    c = argparse.ArgumentParser()
    c.add_argument("--gravity", type=Path, default=OW / "gravity_geometry")
    c.add_argument("--usb", type=Path)
    c.add_argument("--check-originals", action="store_true")
    c.add_argument("--joint-cache", type=Path)
    c.add_argument("--cmb-cache", type=Path)
    c.add_argument("--survey-cache", type=Path)
    c.add_argument("--official-git", type=Path)
    a = c.parse_args()
    if a.check_originals:
        v = dict(
            upstream=official(a.official_git),
            sky=provenance(
                a.gravity / "row28_level/survey_clocks",
                a.joint_cache,
                a.cmb_cache,
                a.survey_cache,
            ),
        )
    else:
        v = rows(a.gravity, a.usb)
    print(serialize(v))


if __name__ == "__main__":
    main()
