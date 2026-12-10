"""Row 28 mechanism record: the radius of the closed screen that observer 0 reads with light.

Observer 0 of a complete sphere adds one unit to its first nonbridge seam and records that seam at each of its
ticks under the registered face step of the declared construction (c2, c3, c6 of the specification). The three
lowest lines of that record give the radius R of the closed screen in ticks, R/c = sqrt(2) / phi. The script
compares R squared with the number of owners in observer 0's archived journal on Levels 1 to 4, forecasts
Level 4 from Levels 1 to 3 and runs the controls. Criteria and thresholds are read from prereg.json, which was
written before any reading.

    python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.mechanism_record.screen_radius --verify

`--verify` recomputes every number and compares it with screen-radius.json. It writes nothing. `--write` writes
the receipt.
"""

import argparse
from fractions import Fraction
import hashlib
import json
from math import asin, log, pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy import sparse
from scipy.signal import windows

from ...row_29.forced_step import forced_step as charts

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
PREREG = HERE / "prereg.json"
OUT = HERE / "screen-radius.json"
RUNS = "model/candidate_laws/reciprocal_seam/runs"
RELEASE = "20261203-electric-seams-v1"
SEED = charts.SEED
LEVELS = (1, 2, 3, 4)
OWNER_TRIANGLE = 3 * sqrt(3) / 2          # analytic owner area in (c tick)^2 at h = 1/3, fully enrolled chart
P_STAR = 1.6309682414                     # declared cell factor of the papers, in Planck areas
UNHEARD = 65535                           # sentinel of first_receipts: no receipt
INPUTS = (
    f"{RUNS}/manifest.json",
    *(f"{RUNS}/level{level}-seed{SEED}.npz" for level in LEVELS),
    "model/candidate_laws/reciprocal_seam/openwave/row_29/forced_step/forced_step.py",
    "model/candidate_laws/reciprocal_seam/openwave/row_29/forced_step/level1-cohort.json",
)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def thresholds():
    return json.loads(PREREG.read_text())["thresholds"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def inside(value, interval):
    return bool(interval[0] <= value <= interval[1])


# ---------- Charts as matrices ----------

class Screen:
    """Seam-by-face curl C, face areas A, the kicked seam and the owner count of one chart."""

    def __init__(self, name, curl, areas, seam, owners):
        self.name, self.curl, self.seam, self.owners = name, curl.tocsr(), int(seam), int(owners)
        self.areas = np.asarray(areas, dtype=float)
        require(self.curl.shape[1] == len(self.areas), "Every face has an area")
        require(self.curl[self.seam].nnz == 2, "The kicked seam borders two faces")


def first_nonbridge_seam(chart, graph, observer=0):
    """The seam of the observer with the lowest slot that is a seam of the chart and no bridge."""
    for slot in range(3):
        peer = int(graph[observer, slot])
        key = (observer, peer) if observer < peer else (peer, observer)
        if key in chart.index and not chart.bridge(chart.index[key]):
            return chart.index[key]
    raise ValueError("The observer has no nonbridge seam")


def screen_of(chart, graph):
    rows, columns, values = [], [], []
    for face, column in enumerate(chart.curl):
        for seam, sign in column.items():
            rows.append(seam)
            columns.append(face)
            values.append(float(sign))
    curl = sparse.coo_matrix((values, (rows, columns)), shape=(len(chart.seams), chart.faces))
    return Screen(chart.name, curl, [float(area) for area in chart.areas],
                  first_nonbridge_seam(chart, graph), len(chart.owners))


def sphere(level, enrollment="registered"):
    """The declared chart of observer 0 on the complete sphere of a level, with its catalogue count."""
    graph, reverse, enrolled = charts.archive(level)
    if enrollment == "full":
        chart = charts.sphere_chart(f"level{level}-full", "declared chart, every gateway enrolled", graph, reverse,
                                    np.ones(graph.shape, dtype=bool))
        catalogue = len(graph)
    else:
        chart = charts.sphere_chart(f"level{level}-seed{SEED}", "declared chart, registered seed", graph, reverse,
                                    enrolled)
        catalogue = journal_count(level)
        require(catalogue == len(chart.owners), "Observer 0's journal and its chart hold different owners")
    return chart, graph, screen_of(chart, graph), catalogue


def journal_count(level):
    """Origins in observer 0's archived journal row."""
    with np.load(ROOT / RUNS / f"level{level}-seed{SEED}.npz", allow_pickle=False) as data:
        return int(np.count_nonzero(data["first_receipts"][0] != UNHEARD))


def cohort_screens():
    """The declared Level 1 charts of the sixteen cohort seeds of the row 29 record."""
    graph, reverse, _ = charts.archive(1)
    for seed, entry in charts.cohort()["seeds"].items():
        enrolled = np.array([[int(digit) >> slot & 1 for slot in range(3)] for digit in entry["enrolled"]],
                            dtype=bool)
        chart = charts.sphere_chart(f"level1-seed{seed}", "declared chart, cohort seed", graph, reverse, enrolled)
        yield seed, screen_of(chart, graph)


def torus(n):
    """A flat closed carrier: n by n faces of a triangular lattice on a torus, unit areas, 2 n^2 owners.

    A seam crosses one edge of the lattice and borders the two faces at its ends. Seam 0 is kicked.
    """
    face = lambda i, j: (i % n) * n + j % n
    rows, columns, values = [], [], []
    seam = 0
    for i in range(n):
        for j in range(n):
            for di, dj in ((1, 0), (0, 1), (1, 1)):
                rows += [seam, seam]
                columns += [face(i, j), face(i + di, j + dj)]
                values += [1.0, -1.0]
                seam += 1
    curl = sparse.coo_matrix((values, (rows, columns)), shape=(3 * n * n, n * n))
    return Screen(f"torus-{n}", curl, np.ones(n * n), 0, 2 * n * n)


# ---------- The reader ----------

def lines(screen, h):
    """Step angles and weights of the lines of observer 0's record of its kicked seam."""
    scale = 1 / np.sqrt(screen.areas)
    scaled = screen.curl @ sparse.diags(scale)                    # C A^(-1/2)
    values, vectors = np.linalg.eigh((scaled.T @ scaled).toarray())
    require(abs(values[0]) < 1e-9 * values[-1] and values[1] > 1e-9 * values[-1], "The chart has one constant mode")
    require(h * h * values[-1] < 4, "The step is unstable on this chart")
    values, vectors = values[1:], vectors[:, 1:]
    angles = 2 * np.arcsin(h * np.sqrt(values) / 2)
    own = np.asarray(scaled[screen.seam].todense()).ravel() @ vectors
    return values, angles, own * own / values


def line_sum(angles, weights, ticks):
    """E(t) = w_0 + sum of w_k cos(phi_k (t + 1/2)) / cos(phi_k / 2)."""
    t = np.arange(ticks)[:, None] + 0.5
    return 1 - weights.sum() + (np.cos(t * angles[None, :]) / np.cos(angles / 2)[None, :]) @ weights


def stepped_record(screen, h, ticks, field=False):
    """Observer 0's record of its kicked seam under the registered step b' = b - (h/A) C^T E, E' = E + h C b'."""
    read = sparse.csr_matrix(sparse.diags(h / screen.areas) @ screen.curl.T)
    write = sparse.csr_matrix(h * screen.curl)
    electric, magnetic = np.zeros(screen.curl.shape[0]), np.zeros(screen.curl.shape[1])
    electric[screen.seam] = 1.0
    record = np.empty(ticks)
    history = [electric.copy()] if field else None
    for tick in range(ticks):
        record[tick] = electric[screen.seam]
        magnetic -= read @ electric
        electric += write @ magnetic
        if field:
            history.append(electric.copy())
    return (record, history) if field else record


def reading(screen, h, owners=None, ticks=0, tolerance=None, weights_of="none"):
    """Radius in ticks, owner area and curvature of the lift, from the three lowest lines.

    `weights_of` is "each" where the three lines are distinct (registered charts), "cluster" where the three
    lowest modes are one degenerate line (fully enrolled charts: the single weights depend on the basis that the
    eigensolver returns, their sum does not) and "none" for a control whose weights enter no criterion.
    """
    values, angles, weights = lines(screen, h)
    owners = screen.owners if owners is None else owners
    mean_square = float(np.mean(angles[:3] ** 2))
    radius = sqrt(2 / mean_square)
    out = {
        "chart": screen.name,
        "owners": owners,
        "faces": int(len(screen.areas)),
        "step_angles_of_the_three_lowest_lines": [float(a) for a in angles[:3]],
        "radius_over_c_in_ticks": radius,
        "owner_area": 4 * pi * radius ** 2 / owners,
        "owner_area_without_time_discretization": 4 * pi * 2 / (h * h * float(np.mean(values[:3]))) / owners,
        "curvature_of_the_lift": 3 / radius ** 2,
        "rho": float(np.mean(angles[3:8] ** 2) / mean_square),
        "gap": float(angles[3] ** 2 / angles[2] ** 2),
    }
    if weights_of != "none":
        require(angles[3] - angles[2] > 1e-6 * angles[0], "The three lowest modes are no cluster of their own")
        out["weight_of_the_three_lowest_lines_together"] = float(weights[:3].sum())
    if weights_of == "each":
        require(bool(np.all(np.diff(angles[:3]) > 1e-9 * angles[0])), "Two of the three lowest lines coincide")
        out["weights_of_the_three_lowest_lines"] = [float(w) for w in weights[:3]]
    if ticks:
        difference = float(np.max(np.abs(stepped_record(screen, h, ticks) - line_sum(angles, weights, ticks))))
        out["largest_difference_of_stepped_record_and_line_sum"] = difference
        out["stepped_record_equals_line_sum"] = bool(difference <= tolerance)
    return out, (values, angles, weights)


def blind_scan(screen, h, angles, rule):
    """Peaks of observer 0's long record below the second cluster, read without the lines."""
    ticks = rule["ticks"]
    record = stepped_record(screen, h, ticks)
    amplitude = np.abs(np.fft.rfft((record - record.mean()) * windows.blackmanharris(ticks, sym=False)))
    bin_width = 2 * pi / ticks
    last = int(((angles[2] + angles[3]) / 2) / bin_width)
    band = amplitude[: last + 2]
    floor = rule["peak_floor"] * band[1: last + 1].max()
    peaks = []
    for k in range(1, last + 1):
        if band[k] >= floor and band[k] > band[k - 1] and band[k] >= band[k + 1]:
            below, here, above = (log(band[k + d]) for d in (-1, 0, 1))
            shift = 0.5 * (below - above) / (below - 2 * here + above)
            peaks.append((k + shift) * bin_width)
    nearest = [float(min(abs(peak - line) for line in angles[:3]) / bin_width) for peak in peaks]
    out = {
        "ticks": ticks,
        "bin_width": bin_width,
        "last_bin_of_the_band": last,
        "peak_angles": [float(peak) for peak in peaks],
        "distance_to_the_nearest_line_in_bins": nearest,
        "every_peak_within_the_registered_bins": bool(peaks) and all(d <= rule["bins"] for d in nearest),
    }
    if len(peaks) == 3:
        radius = sqrt(2 / float(np.mean(np.square(peaks))))
        lined = sqrt(2 / float(np.mean(angles[:3] ** 2)))
        out["radius_over_c_from_the_peaks"] = radius
        out["relative_difference_from_the_lines"] = abs(radius / lined - 1)
    out["passes"] = bool(out["every_peak_within_the_registered_bins"] and len(peaks) >= 1 and (
        len(peaks) != 3 or out["relative_difference_from_the_lines"] <= rule["radius_tolerance"]))
    return out


def registered_step_agreement(rule):
    """The float step against the exact rational registered step on the registered Level 1 chart."""
    chart, graph, screen, _ = sphere(1)
    law = charts.face_step(chart)
    electric = [Fraction(0)] * len(chart.seams)
    electric[screen.seam] = Fraction(1)
    magnetic = [Fraction(0)] * chart.faces
    _, history = stepped_record(screen, float(charts.STEP), rule["ticks"], field=True)
    worst = 0.0
    for tick in range(rule["ticks"] + 1):
        worst = max(worst, max(abs(float(exact) - approximate)
                               for exact, approximate in zip(electric, history[tick], strict=True)))
        electric, magnetic = charts.advance(law, electric, magnetic)
    return {"ticks": rule["ticks"], "largest_difference_at_any_seam": float(worst),
            "passes": bool(worst <= rule["tolerance"])}


def upper_cluster_split(values):
    """Modes 9 to 15: the largest gap between neighbours and the sizes of the two groups it separates."""
    cluster = np.sort(values[8:15])
    gaps = np.diff(cluster)
    cut = int(np.argmax(gaps))
    low, high = cluster[: cut + 1], cluster[cut + 1:]
    return {"group_sizes": [int(len(low)), int(len(high))],
            "relative_split": float((high.mean() - low.mean()) / cluster.mean())}


# ---------- The record ----------

def result():
    rule = thresholds()
    h = float(Fraction(rule["step"]))
    require(Fraction(rule["step"]) == charts.STEP, "The pre-registration names another step")
    k5 = rule["K5"]
    spheres, spectra, screens = {}, {}, {}
    for level in LEVELS:
        for enrollment in ("registered", "full"):
            _, _, screen, catalogue = sphere(level, enrollment)
            entry, spectrum = reading(screen, h, owners=catalogue, ticks=k5["ticks"], tolerance=k5["record_tolerance"],
                                      weights_of="each" if enrollment == "registered" else "cluster")
            entry["level"], entry["enrollment"] = level, enrollment
            entry["owners_of_the_carrier"] = 20 * 4 ** level
            entry["owner_area_with_the_carrier_count"] = 4 * pi * entry["radius_over_c_in_ticks"] ** 2 / (20 * 4 ** level)
            entry["owner_area_over_P_star"] = entry["owner_area"] / P_STAR
            spheres[level, enrollment], spectra[level, enrollment], screens[level, enrollment] = entry, spectrum, screen
    registered = {level: spheres[level, "registered"] for level in LEVELS}
    full = {level: spheres[level, "full"] for level in LEVELS}
    square = {level: registered[level]["radius_over_c_in_ticks"] ** 2 for level in LEVELS}
    count = {level: registered[level]["owners"] for level in LEVELS}

    # K1, control Q1: the fully enrolled charts against the analytic owner triangle.
    k1 = {str(level): {"owner_area_over_analytic": full[level]["owner_area"] / OWNER_TRIANGLE,
                       "interval": rule["K1"][str(level)],
                       "passes": inside(full[level]["owner_area"] / OWNER_TRIANGLE, rule["K1"][str(level)])}
          for level in (3, 4)}
    k1_passes = all(entry["passes"] for entry in k1.values())

    # K2: Level 4 from Levels 1 to 3.
    pooled = 4 * pi * sum(square[level] for level in (1, 2, 3)) / sum(count[level] for level in (1, 2, 3))
    forecast = pooled * count[4] / (4 * pi)
    k2 = {"pooled_owner_area_of_levels_1_to_3": pooled,
          "forecast_radius_over_c_in_ticks": sqrt(forecast),
          "read_radius_over_c_in_ticks": registered[4]["radius_over_c_in_ticks"],
          "read_over_forecast_of_the_squared_radius": square[4] / forecast,
          "interval": rule["K2"],
          "passes": inside(square[4] / forecast, rule["K2"]),
          "from_level_3_alone_read_over_forecast": square[4] / (square[3] * count[4] / count[3])}

    # K3: exponent of the squared radius against the owner count.
    exponent = lambda low, high, squares: log(squares[high] / squares[low]) / log(count[high] / count[low])
    k3 = {"exponent_levels_2_to_4": exponent(2, 4, square), "interval": rule["K3"],
          "passes": inside(exponent(2, 4, square), rule["K3"]),
          "exponent_levels_1_to_4": exponent(1, 4, square)}

    # K4: a round closed screen at the two lowest clusters.
    k4 = {"rho": registered[4]["rho"], "interval": rule["K4"]["rho"], "gap": registered[4]["gap"],
          "gap_at_least": rule["K4"]["gap_at_least"],
          "passes": inside(registered[4]["rho"], rule["K4"]["rho"]) and registered[4]["gap"] >= rule["K4"]["gap_at_least"]}

    # K5: the record holds the lines.
    floor = k5["weight_floor"]
    weights_pass = all(min(registered[level]["weights_of_the_three_lowest_lines"]) > floor
                       and full[level]["weight_of_the_three_lowest_lines_together"] > floor for level in LEVELS)
    records_pass = all(entry["stepped_record_equals_line_sum"] for entry in spheres.values())
    k5_out = {"ticks": k5["ticks"], "record_tolerance": k5["record_tolerance"], "weight_floor": floor,
              "largest_difference_on_any_chart": max(entry["largest_difference_of_stepped_record_and_line_sum"]
                                                     for entry in spheres.values()),
              "least_weight_of_a_registered_line": min(min(registered[level]["weights_of_the_three_lowest_lines"])
                                                       for level in LEVELS),
              "passes": bool(weights_pass and records_pass)}

    # K6: the lines read from the record alone.
    k6 = blind_scan(screens[4, "registered"], h, spectra[4, "registered"][1], rule["K6"])

    # Q2: a flat closed carrier.
    flat, _ = reading(torus(rule["Q2"]["n"]), h)
    q2 = {"faces": flat["faces"], "owners": flat["owners"],
          "owner_area_over_analytic": flat["owner_area"] / OWNER_TRIANGLE, "analytic_limit": sqrt(3) / pi,
          "interval": rule["Q2"]["area_ratio"], "rho": flat["rho"], "rho_interval_of_K4": rule["K4"]["rho"],
          "passes": inside(flat["owner_area"] / OWNER_TRIANGLE, rule["Q2"]["area_ratio"])
          and not inside(flat["rho"], rule["K4"]["rho"])}

    # Q3: a changed step on registered Level 4.
    other = float(Fraction(rule["Q3"]["step"]))
    changed, _ = reading(screens[4, "registered"], other)
    ratio = changed["radius_over_c_in_ticks"] / registered[4]["radius_over_c_in_ticks"]
    q3 = {"step": rule["Q3"]["step"], "radius_over_c_in_ticks": changed["radius_over_c_in_ticks"],
          "owner_area": changed["owner_area"], "radius_ratio": ratio, "expected_ratio": h / other,
          "relative": rule["Q3"]["relative"], "passes": bool(abs(ratio / (h / other) - 1) <= rule["Q3"]["relative"])}

    # Q4: a step that doubles with the level.
    family = {int(level): reading(screens[int(level), "registered"], float(Fraction(step)))[0]["radius_over_c_in_ticks"] ** 2
              for level, step in rule["Q4"]["steps"].items()}
    q4 = {"steps": rule["Q4"]["steps"], "exponent_levels_2_to_4": exponent(2, 4, family), "interval_of_K3": rule["K3"],
          "passes": not inside(exponent(2, 4, family), rule["K3"])}

    q5 = registered_step_agreement(rule["Q5"])

    cohort = [reading(screen, h)[0]["owner_area"] for _, screen in cohort_screens()]
    level_law = {f"{level}-{enrollment}": 4 ** level * (pooled if enrollment == "registered" else OWNER_TRIANGLE)
                 / spheres[level, enrollment]["radius_over_c_in_ticks"] ** 2
                 for level in LEVELS for enrollment in ("registered", "full")}
    criteria = {"K1_reader_calibration": {"levels": k1, "passes": k1_passes},
                "K2_held_out_level": k2, "K3_exponent": k3, "K4_round_closed_screen": k4,
                "K5_record_holds_the_lines": k5_out, "K6_read_from_the_record_alone": k6}
    controls = {"Q1_full_enrollment": {"passes": k1_passes}, "Q2_flat_closed_carrier": q2, "Q3_changed_step": q3,
                "Q4_step_that_doubles_with_the_level": q4, "Q5_registered_step": q5}
    return {
        "record": "row 28 mechanism record: the radius of the closed screen read by light against the owner count",
        "release": RELEASE,
        "seed": SEED,
        "prereg_sha256": digest(PREREG),
        "inputs_sha256": {path: digest(ROOT / path) for path in INPUTS},
        "step": rule["step"],
        "units": "radius over c in ticks of observer 0, areas in (c tick)^2, curvature in (c tick)^-2",
        "analytic_owner_triangle": OWNER_TRIANGLE,
        "declared_cell_factor_P_star": P_STAR,
        "spheres": [spheres[level, enrollment] for level in LEVELS for enrollment in ("registered", "full")],
        "criteria": criteria,
        "controls": controls,
        "all_criteria_pass": all(entry["passes"] for entry in criteria.values()),
        "all_controls_pass": all(entry["passes"] for entry in controls.values()),
        "recorded_without_criterion": {
            "level_law_number_beside_pi_over_5": {"pi_over_5": pi / 5, **level_law},
            "modes_9_to_15_of_the_fully_enrolled_level_4_chart": upper_cluster_split(spectra[4, "full"][0]),
            "modes_9_to_15_of_the_registered_level_4_chart": upper_cluster_split(spectra[4, "registered"][0]),
            "level_1_cohort_owner_area": {"seeds": len(cohort), "mean": float(np.mean(cohort)),
                                          "standard_deviation": float(np.std(cohort, ddof=1)),
                                          "least": float(min(cohort)), "largest": float(max(cohort)),
                                          "registered_seed": registered[1]["owner_area"]},
        },
    }


# ---------- Receipt ----------

def differences(recomputed, stored, relative=1e-6, absolute=1e-7, path=""):
    """Paths at which the recomputed record leaves the stored one: structure, exact values, floats beyond the tolerance.

    The eigensolver and the compiled sparse products round differently on different machines, so a distance of a
    thousandth of a bin or a weight of a millionth agrees across machines to fewer digits than a radius does."""
    if isinstance(stored, dict):
        if not isinstance(recomputed, dict) or recomputed.keys() != stored.keys():
            return [path or "/"]
        return [found for key in stored
                for found in differences(recomputed[key], stored[key], relative, absolute, f"{path}/{key}")]
    if isinstance(stored, list):
        if not isinstance(recomputed, list) or len(recomputed) != len(stored):
            return [path or "/"]
        return [found for index, (a, b) in enumerate(zip(recomputed, stored))
                for found in differences(a, b, relative, absolute, f"{path}[{index}]")]
    if isinstance(stored, bool) or isinstance(recomputed, bool) or not isinstance(stored, (int, float)):
        return [] if type(recomputed) is type(stored) and recomputed == stored else [f"{path}: {recomputed!r} against {stored!r}"]
    if isinstance(stored, int) and isinstance(recomputed, int):
        return [] if recomputed == stored else [f"{path}: {recomputed!r} against {stored!r}"]
    if abs(recomputed - stored) <= absolute + relative * abs(stored):
        return []
    return [f"{path}: {recomputed!r} against {stored!r}"]


def same(recomputed, stored, relative=1e-6, absolute=1e-7):
    """Equal structure, equal exact values, floats within the tolerance."""
    return not differences(recomputed, stored, relative, absolute)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    actions = parser.add_mutually_exclusive_group(required=True)
    actions.add_argument("--verify", action="store_true", help="recompute and compare with screen-radius.json")
    actions.add_argument("--write", action="store_true", help="write screen-radius.json")
    args = parser.parse_args()
    record = result()
    if args.verify:
        stored = json.loads(OUT.read_text())
        found = differences(record, stored)
        if found:
            print("The recomputed record differs from screen-radius.json:\n" + "\n".join(found), file=sys.stderr)
            return 1
        print(f"screen-radius.json verified: criteria pass {record['all_criteria_pass']}, "
              f"controls pass {record['all_controls_pass']}")
        return 0
    OUT.write_text(json.dumps(record, indent=1) + "\n")
    print(json.dumps({"all_criteria_pass": record["all_criteria_pass"],
                      "all_controls_pass": record["all_controls_pass"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
