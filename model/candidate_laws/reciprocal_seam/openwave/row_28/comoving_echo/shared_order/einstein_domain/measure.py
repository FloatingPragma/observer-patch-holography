"""Certify the optical-distance bounds and observer controls for a common Einstein domain."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import sympy as sp

from .. import measure as native
from ..calibration import measure as clock
from ..embedding.thickening import graph_distances

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "readings.json"
INNER, OUTER = 32, 33
MASS_LIMIT = 1
DOMAIN_MIN_RADIUS = 30
RANK_UNIT = Fraction(9, 8)
TUBE_ERROR = Fraction(1, 4)


def verify_einstein_solution():
    r, R, m = sp.symbols("r R m", positive=True)
    # Static, spherical vacuum in areal radius R.
    f = 1 - 2 * m / R
    radial = (R * sp.diff(f, R) + f - 1) / R**2
    angular = sp.diff(f, R, 2) / 2 + sp.diff(f, R) / R
    tidal = (
        sp.diff(f, R, 2) ** 2 + (2 * sp.diff(f, R) / R) ** 2 + (2 * (1 - f) / R**2) ** 2
    )
    assert sp.simplify(radial) == sp.simplify(angular) == 0
    assert sp.simplify(tidal - 48 * m**2 / R**6) == 0
    k = m / (2 * r)
    areal = r * (1 + k) ** 2
    lapse = (1 - k) / (1 + k)
    f_iso = f.subs(R, areal)
    assert sp.simplify(f_iso - lapse**2) == 0
    assert sp.simplify(sp.diff(areal, r) ** 2 / f_iso - (1 + k) ** 4) == 0


def lapse(radius, mass):
    k = Fraction(mass, 2 * radius)
    return (1 - k) / (1 + k)


def optical_index(radius, mass):
    k = Fraction(mass, 2 * radius)
    return (1 + k) ** 3 / (1 - k)


def clock_and_release(mass):
    ratio = lapse(INNER, mass) / lapse(OUTER, mass)
    speed2 = 1 - ratio**2
    return dict(
        mass_length=str(mass),
        inner_elapsed_over_outer_elapsed=str(ratio),
        release_reaches_inner=mass > 0,
        inner_passage_speed_squared=str(speed2) if mass else None,
        tidal_invariant_is_positive=mass > 0,
    )


def fit_clock_worldlines(direct, nmax):
    """Check every observed elapsed target against a uniform proper-time budget."""
    clock_report = json.loads(clock.OUT.read_bytes())
    panel = json.loads(clock.CLOCK.read_bytes())["passive_instrument"]
    assert (
        clock_report["inputs_sha256"][clock.CLOCK.name]
        == sha256(clock.CLOCK.read_bytes()).hexdigest()
    )
    metric_scale = 32
    minimum_lapse = lapse(DOMAIN_MIN_RADIUS, MASS_LIMIT)
    budget = metric_scale * minimum_lapse * (RANK_UNIT - nmax)
    readers = []
    for owner in clock.STATIONS:
        duty = 2 if owner == clock.O else 1
        (hand,) = [
            row
            for row in panel["clock_panels"]
            if (row["key_offset"], row["pulses_per_commit"]) == (owner, duty)
        ]
        marks = clock.unwrap_clicks(
            hand["clicks"][:9], panel["independent_copies_per_quadrature"]
        )
        gain = clock_report["gains"][str(owner)]
        increments = [gain * (b - a) for a, b in zip(marks, marks[1:])]
        assert len(increments) == 8
        assert all((owner, v) in direct[(owner, v + 1)] for v in range(8))
        err = 2 * gain * clock_report["joint_99_percent_native_phase_error"]
        assert min(increments) - err > 0 and max(increments) + err < float(budget)
        readers.append(
            dict(
                owner=owner,
                minimum_increment=min(increments),
                maximum_increment=max(increments),
                increment_phase_box_radius=err,
            )
        )
    return dict(
        scale_in_calibrated_phase_units=metric_scale,
        uniform_proper_time_budget=str(budget),
        calibration_sha256=sha256(clock.OUT.read_bytes()).hexdigest(),
        observed_stamps=36,
        elapsed_intervals=32,
        readers=readers,
    )


def run(sample):
    assert sample["manifests_sha256"] == native.st.MANIFESTS
    graph, parents = native.history(sample)
    tips = [(o, 8) for o in (native.CENTRAL, *graph[native.CENTRAL].values())]
    views = [native.past(t, "credited", parents) for t in tips]
    direct, order = native.merged(views)
    inner_event, outer_event = (native.CENTRAL, 0), (1597151106, 1)
    assert inner_event in direct[outer_event]
    dist = graph_distances(direct)
    nmax = optical_index(DOMAIN_MIN_RADIUS, MASS_LIMIT)
    assert 1 < nmax < RANK_UNIT
    counts = dict(timelike=0, spacelike=0)
    min_gap = {}
    shortcuts = []
    for pair in combinations(sorted(direct), 2):
        a, b = sorted(pair, key=lambda e: (e[1], e[0]))
        rank = b[1] - a[1]
        d = dist[a][b]
        assert 0 <= rank <= 8
        if a in order[b]:
            assert d == rank
            kind, margin = "timelike", rank * (RANK_UNIT - nmax)
        else:
            assert b not in order[a] and d >= rank + 2
            kind, margin = "spacelike", d - TUBE_ERROR - rank * RANK_UNIT
            # After restoring the whole surrounding ball, each straight chord
            # has Euclidean length <2 and optical flight time <2*nmax.
            if rank * RANK_UNIT > 2 * nmax:
                shortcuts.append([a, b])
        assert margin > 0
        counts[kind] += 1
        min_gap[kind] = min(margin, min_gap.get(kind, margin))
    assert counts == dict(timelike=10131, spacelike=61500) and shortcuts
    verify_einstein_solution()
    controls = [clock_and_release(mass) for mass in [0, Fraction(1, 2), 1]]
    assert len({c["inner_elapsed_over_outer_elapsed"] for c in controls}) == 3
    return dict(
        release=sample["release"],
        manifests_sha256=sample["manifests_sha256"],
        material_sha256=sha256(native.SAMPLE.read_bytes()).hexdigest(),
        observer_tips=tips,
        local_events=[len(v) for v in views],
        union_events=len(direct),
        witnessed_pairs=counts,
        optical_index_upper_bound=str(nmax),
        time_per_rank=str(RANK_UNIT),
        uniform_tube_error=str(TUBE_ERROR),
        certified_margin_bounds={k: str(v) for k, v in sorted(min_gap.items())},
        exterior_shortcut_control=dict(
            guaranteed_extra_timelike_pairs=len(shortcuts),
            first_witness=shortcuts[0],
            vertex_ball_diameter_upper_bound=2,
        ),
        stationary_reference_sites=dict(
            isotropic_radii=[INNER, OUTER],
            marked_edge_events=[inner_event, outer_event],
        ),
        metric_controls=controls,
        clock_worldline_existence=fit_clock_worldlines(direct, nmax),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    receipt = json.dumps(run(json.loads(native.SAMPLE.read_bytes())), indent=2) + "\n"
    if args.write:
        OUTPUT.write_text(receipt)
    elif receipt != OUTPUT.read_text():
        raise SystemExit("Einstein-domain comparison changed")
    print(
        "Verified vacuum equations, every native pair, exterior shortcuts and three distinct clock forecasts."
    )
