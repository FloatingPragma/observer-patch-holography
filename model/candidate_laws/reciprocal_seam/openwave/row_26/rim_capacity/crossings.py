"""A short-displacement area reader, with an independent calibration and native endpoint controls."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import cos, log, pi, sin, sqrt
from pathlib import Path
import struct

from scipy.integrate import quad
from scipy.optimize import brentq

from ...row_19.late_collar_readout import HOME
from .receipt_verification import verify_receipt
from .acquire import (
    ARCHIVE,
    MANIFESTS,
    agreement_book,
    coarse_rule,
    enrolled_graph,
    inventory,
    mounted_rows,
    relay,
    require,
)

HERE = Path(__file__).resolve().parent

# These are quadrature, root-finding and geometric readouts. Booked displacements,
# curvature, axes, archive records and exact exit probabilities compare exactly.
MEASURED_FIELDS = {
    "reference_controls[].volume",
    "reference_controls[].exit_fractions[]",
    "reference_controls[].crossing_area",
    "reference_controls[].independent_area",
    "equal_volume_round_balls[].proper_radius",
    "equal_volume_round_balls[].independent_area",
    "equal_volume_round_balls[].crossing_area",
    "equal_volume_round_balls[].short_displacements[].exit_fraction",
    "equal_volume_round_balls[].short_displacements[].estimated_area",
}


def verify(result, path=HERE / "crossings.json"):
    verify_receipt(path, result, MEASURED_FIELDS, abs_tol=1e-14)


def geometric_control(a, c):
    """Control on a spheroid with semiaxes (a,a,c), using physical isotropic displacement."""
    volume = 4 * pi * a * a * c / 3

    # Independently integrate the area element of its physical boundary.
    surface = (
        2
        * pi
        * a
        * quad(
            lambda t: sin(t) * sqrt(a * a * cos(t) ** 2 + c * c * sin(t) ** 2), 0, pi
        )[0]
    )

    def exit_fraction(h):
        # Transform starts to the unit ball. A physical displacement h along
        # a random direction has transformed length d. Two unit balls with
        # centres d apart overlap in two caps of height 1-d/2.
        def loss(z):
            d = h * sqrt((1 - z * z) / (a * a) + z * z / (c * c))
            require(0 <= d < 2, "Control displacement outside cap formula")
            cap = 1 - d / 2
            return 1 - (3 / 2) * cap**2 * (1 - cap / 3)

        return quad(loss, 0, 1, epsabs=1e-13, epsrel=1e-13)[0]

    h = 1 / 16
    losses = [exit_fraction(h), exit_fraction(2 * h)]
    slope = (4 * losses[0] / h - losses[1] / (2 * h)) / 3
    estimate = 4 * volume * slope
    require(
        abs(estimate - surface) < 1e-10, "Crossing reader missed the independent area"
    )
    return dict(
        semiaxes=[a, a, c],
        volume=volume,
        displacements=[h, 2 * h],
        exit_fractions=losses,
        crossing_area=estimate,
        independent_area=surface,
    )


def round_ball_control(curvature):
    """Same enclosed volume on two supplied smooth three-dimensional spatial geometries."""
    volume = 4 * pi / 3
    k = sqrt(curvature)

    def shell_area(r):
        return 4 * pi * (sin(k * r) / k if k else r) ** 2

    radius = brentq(lambda r: quad(shell_area, 0, r)[0] - volume, 0, 2)

    def exit_fraction(h):
        def exits(r):
            # Isotropic launch directions have uniform outward cosine in [-1,1].
            if k:
                threshold = (cos(k * r) * cos(k * h) - cos(k * radius)) / (
                    sin(k * r) * sin(k * h)
                )
            else:
                threshold = (radius**2 - r**2 - h**2) / (2 * r * h)
            return shell_area(r) * (1 - min(1, max(-1, threshold))) / 2

        return quad(exits, radius - h, radius, epsabs=1e-13)[0] / volume

    levels = []
    for h in (1 / 16, 1 / 32, 1 / 64, 1 / 128):
        p = exit_fraction(h)
        levels.append(
            dict(displacement=h, exit_fraction=p, estimated_area=4 * volume * p / h)
        )
    a1, a2 = [row["estimated_area"] for row in levels[-2:]]
    extrapolated = (4 * a2 - a1) / 3
    require(
        abs(extrapolated - shell_area(radius)) < 1e-7,
        "Curved-ball reconstruction failed",
    )
    return dict(
        curvature=curvature,
        matched_proper_volume=volume,
        proper_radius=radius,
        independent_area=shell_area(radius),
        crossing_area=extrapolated,
        short_displacements=levels,
    )


def central_readings(archive, run, selected):
    manifest = json.loads((archive / run / "manifest.json").read_bytes())

    def document(name):
        raw = (archive / name).read_bytes()
        require(
            sha256(raw).hexdigest() == manifest["files"][name]["sha256"],
            "Archive index changed",
        )
        return json.loads(raw)

    source = document(manifest["receipt"])
    require(
        int(source["observer_native_address"]) - int(source["key_offset_base"]) == HOME,
        "Wrong central observer",
    )
    index = document(f"api/{run}/versions.json")
    key = f"api/{run}/version-entries.bin"
    require(
        index["observer"] == source["observer_native_address"]
        and index["entry_bytes"] == 9
        and index["entries_sha256"] == manifest["files"][key]["sha256"]
        and (archive / key).stat().st_size == manifest["files"][key]["bytes"],
        "Journal index differs",
    )
    results = {}
    with (archive / key).open("rb") as f:
        offsets = index["offsets"]
        for version, (start, stop) in enumerate(zip(offsets, offsets[1:])):
            require(
                version <= 200,
                "Selected reporters outside bounded central journal prefix",
            )
            for tag, code in struct.iter_unpack("<QB", f.read(9 * (stop - start))):
                if tag in selected:
                    require(tag not in results, "Duplicate archived origin")
                    port, load = divmod(code, 4)
                    results[tag] = [version, port, load]
            if set(results) == selected:
                break
    require(set(results) == selected, "Missing central first-origin reports")
    return results


def cut(archive, radius):
    row = mounted_rows(archive, radius)
    neighbours = enrolled_graph(row)
    owners, words, _, _ = agreement_book(row, coarse_rule())
    region = set(owners)
    paths = {1: [], 2: []}
    for a in owners:
        first = list(neighbours(a).values())
        for b in first:
            weight = Fraction(1, len(owners) * len(first))
            paths[1].append(((a, b), weight))
            onward = [c for c in neighbours(b).values() if c != a]
            require(onward, "A second step has no continuation")
            for c in onward:
                paths[2].append(((a, b, c), weight / len(onward)))
    ends = {path[-1] for bank in paths.values() for path, _ in bank}
    neighbourhood = {e: inventory(e, neighbours, stop=2) for e in ends}

    def journals(prepared):
        return {
            e: relay(e, depths, prepared, neighbours, lambda a, b: 0, stop=2)[0]
            for e, depths in neighbourhood.items()
        }

    baseline = journals(row)
    endpoint_sets = {k: {(p[0], p[-1]) for p, w in bank} for k, bank in paths.items()}
    for k, bank in paths.items():
        require(sum(w for p, w in bank) == 1, "Route lottery lost probability")
        require(
            all(baseline[b][a][0] <= k for a, b in endpoint_sets[k]),
            "Endpoint has no identified origin",
        )
    for word in words:
        change = dict(zip(owners, word, strict=True))

        def source_arm(a):
            neighbours_at_a, data = row(a)
            if a in change:
                data = data.copy()
                data[0] = change[a]
            return neighbours_at_a, data

        arm = journals(source_arm)
        for comparisons in endpoint_sets.values():
            for a, b in comparisons:
                require(
                    arm[b][a][:2] == baseline[b][a][:2] and arm[b][a][2] == change[a],
                    "Unstable endpoint comparison or unread source",
                )
    run = f"level202-r{radius}"
    centre = central_readings(archive, run, ends | region)
    require(
        all(rec[2] == int(row(a)[1][0]) for a, rec in centre.items()),
        "Central load differs from identified home",
    )
    # Sensitivity control: change only the declared boundary by adding a
    # named adjacent station, using the same starts, paths and endpoint data.
    extra = 1597173359
    require(extra in ends - region, "Control boundary is unavailable")

    def observations(bank):
        original = sum(w for p, w in bank if p[-1] not in region)
        wider = sum(w for p, w in bank if p[-1] not in region | {extra})
        require(wider < original, "Reader insensitive to changed membership")
        return dict(
            paths=len(bank),
            outside_paths=sum(p[-1] not in region for p, w in bank),
            endpoint_pairs=len({(p[0], p[-1]) for p, w in bank}),
            equal_home_exit_fraction=str(original),
            extra_member_exit_fraction=str(wider),
        )

    return dict(
        owners=owners,
        central_observer=HOME,
        central_first_reports=centre,
        aperture_word_count=len(words),
        degrees={a: len(neighbours(a)) for a in owners},
        extra_member=extra,
        paths={k: observations(v) for k, v in paths.items()},
    )


def measure(archive):
    sphere = geometric_control(1, 1)
    ellipsoid = geometric_control(1 / sqrt(2), 2)
    require(
        abs(sphere["volume"] - ellipsoid["volume"]) < 1e-13
        and ellipsoid["crossing_area"] > sphere["crossing_area"],
        "Equal-volume control failed",
    )
    round_balls = [round_ball_control(k) for k in (0, 0.5)]
    require(
        round_balls[0]["crossing_area"] > round_balls[1]["crossing_area"],
        "Missed the curved area deficit",
    )
    readings = [cut(archive, radius) for radius in (3000, 7904)]
    require(readings[0] == readings[1], "Nested cut changes readout")
    return dict(
        manifest_sha256=MANIFESTS,
        reference_controls=[sphere, ellipsoid],
        equal_volume_round_balls=round_balls,
        observed=readings[0],
        ordinary_entropy_slope_nats=log(5) / 6,
        scope="Uniform named starts, then uniform enrolled ports. Archived central custody is from the ordinary run. Source switches use matched local journal replays. Neither proper volume, isotropy nor proper step length is calibrated by selecting these ports.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = measure(args.archive)
    if args.verify:
        verify(result)
        print(
            "Verified both Level 202 cuts, named endpoints, observer 0 custody and equal-volume surface controls."
        )
    else:
        print(json.dumps(result, indent=2))
