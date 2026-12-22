"""Apply the same four-station straight-distance check to two local archives."""

from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path


CANDIDATES = Path(__file__).resolve().parents[5]
PAIRS = tuple(combinations(range(4), 2))


def interval_echo_distances(panel, targets):
    echoes = [panel["echo"][port - 1] for port in targets]
    result = [Fraction(duration, 2) for duration in echoes]
    for i, j in combinations(range(3), 2):
        a, b = targets[i], targets[j]
        duration = panel["tours"][a - 1][b - 1]
        assert duration == panel["tours"][b - 1][a - 1]
        result.append(duration - result[i] - result[j])
    return result


def mamenas_visser_distances(cohort):
    result = []
    for i, j in PAIRS:
        returns = set()
        for station in cohort["stations"]:
            for a, b in ((i, j), (j, i)):
                reading = station[f"{a}{b}"]
                assert reading["correct"] > 0 and reading["wrong"] == 0
                returns.add(reading["roundtrip_ticks"])
        (duration,) = returns
        result.append(Fraction(duration, 2))
    return result


def geometry(distances):
    a, b, c, d, e, f = distances
    assert min(distances) > 0
    products = sorted((a * f, b * e, c * d))
    x = (a**2 + b**2 - d**2) / 2
    y = (a**2 + c**2 - e**2) / 2
    z = (b**2 + c**2 - f**2) / 2
    determinant = (a * b * c)**2 + 2 * x * y * z - (a * z)**2 - (b * y)**2 - (c * x)**2
    return {
        "ranges": [str(length) for length in distances],
        "opposite_pair_products": [str(product) for product in products],
        "ptolemy_excess": str(products[2] - products[0] - products[1]),
        "gram_leading_two_minor": str((a * b)**2 - x**2),
        "gram_determinant": str(determinant),
    }


def main():
    ie = json.loads((CANDIDATES / "interval_echo/openwave/row_28_acceleration/volume.json").read_bytes())
    mv = json.loads((CANDIDATES / "mamenas_visser/openwave/row_20/independent_rod/records.json").read_bytes())
    panel = next(panel for panel in ie["panels"] if panel["seed"] == 280210)
    targets = [int(port) for port in ie["selected_blank_tetra"].split(",")]
    ie_reads = [geometry(interval_echo_distances(cut, targets)) for cut in panel["tetrahedra"]]
    assert all(row == ie_reads[0] for row in ie_reads)
    mv_small = geometry(mamenas_visser_distances(mv["cohorts"]["0"]))
    mv_level202 = geometry(mamenas_visser_distances(mv["cohorts"]["202"]))
    control = geometry(mamenas_visser_distances(mv["supplied_equilateral_chord_control"]))
    print(json.dumps({
        "interval_echo_selected_quartet_all_ten_cuts": ie_reads[0],
        "mamenas_visser_20_cell_surface_routes": mv_small,
        "mamenas_visser_level202_surface_routes": mv_level202,
        "mamenas_visser_supplied_euclidean_control": control,
    }, indent=2))


if __name__ == "__main__":
    main()
