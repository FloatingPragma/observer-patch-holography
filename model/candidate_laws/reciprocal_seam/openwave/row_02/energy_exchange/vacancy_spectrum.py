"""Weigh the unreshaped birth-mouth charge against a registered vacant chamber."""

from collections import defaultdict
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA
from ..measurement_audit.field_proxy import cut_ball
from .orbital_charge_phase import RUN, source_records
from .staged_echo import CAMERAS, HERE, PARTNER, RECEIVER, SOURCE, graph_for
from .tag_phase import chamber


SECOND, SECOND_PARTNER = 1597173462, 1597173463
SHOTS = 1 << 19
SEED = 2026120381
# The simultaneous event covers line probabilities, spectral means and the
# five-component local-parity survey. Fewer than 64 comparisons are used.
BOUND_LOG = log(2 * 64 / .01)
FREQUENCY_ERROR = sqrt(BOUND_LOG / (2 * SHOTS))


def preparations(archive):
    first = source_records(archive)
    rows, graph = graph_for(CAMERAS, "face")
    second, reference, vacuum = (rows[site] for site in (SECOND, SECOND_PARTNER, RECEIVER))
    slot = second[4].index(SECOND_PARTNER)
    back = reference[4].index(SECOND)
    assert (second[6][slot], reference[6][back]) == (24, 18)
    assert second[7][slot] == reference[7][back] == 10
    assert (second[8][6], reference[8][6], vacuum[8][6]) == (-3, 0, 0)
    assert set((SECOND, SECOND_PARTNER)).isdisjoint((SOURCE, PARTNER, RECEIVER))
    aperture = json.loads((HERE / "staged-clock-aperture.json").read_bytes())
    record, = [entry for entry in aperture["runs"] if entry["run"] == RUN]
    blank, = [s for s in record["primary_contacts"]["staged_service"] if s["offset"] == RECEIVER]
    assert record["manifest_sha256"] == first["manifest_sha256"]
    assert blank["home_loads"] == [0, 0] and blank["settled_charge_thirds"] == 0
    if archive is not None:
        root = Path(archive)
        files = json.loads((root / RUN / "manifest.json").read_bytes())["files"]
        verified = json.loads((root.parent / "verification.json").read_bytes())["files"]
        for name, width in (("rows.u8", 48), ("ports.u8", 3), ("electric.i8", 8),
                            ("core-mask.u8", 1), ("keys.u64", 8)):
            key = f"{RUN}/material/{name}"
            path = root / key
            assert verified[key] == {"bytes": path.stat().st_size, "sha256": files[key]["sha256"]}
            with path.open("rb") as stream:
                for row in (second, reference, vacuum):
                    stream.seek(row[2] * width)
                    raw = stream.read(width)
                    if name == "rows.u8":
                        assert list(raw[4:7]) == row[6]
                        if row[0] == RECEIVER:
                            assert list(raw[:2]) == [0, 0]
                    elif name == "ports.u8":
                        assert list(raw) == row[3]
                    elif name == "electric.i8":
                        assert list(np.frombuffer(raw, dtype="i1")) == row[8]
                    else:
                        assert int.from_bytes(raw, "little") == (row[0] if name == "keys.u64" else 1)
    return {"source": first, "blank_owner": RECEIVER, "blank_start_end_load": blank["home_loads"],
            "second_source_partner": [SECOND, SECOND_PARTNER], "second_formation_rank": 10,
            "second_mouths": [second[3][slot], reference[3][back]],
            "two_source_graph_distance_in_enrolled_camera": cut_ball(graph, SOURCE, len(rows))[SECOND]}


def local_survey(mouth, rng):
    # Different preparations for different seam operators. On the point
    # launch the squared load contrast is one on each of five incident
    # seams and zero on the others. Exchange parity on the incident pair
    # reads odd with probability 1/2. Both vanish on the vacant chamber.
    incident = [edge for edge in CELL_SEAMS if mouth in edge]
    assert len(incident) == 5
    odd = rng.binomial(SHOTS, .5, len(incident))
    mean = KAPPA * len(incident) + odd.sum() / SHOTS
    halfwidth = sqrt(len(incident) * BOUND_LOG / (2 * SHOTS))
    return {"incident_seams": incident, "squared_contrast_one_counts": [SHOTS] * 5,
            "odd_counts": odd.tolist(), "remaining_zero_seams": 25,
            "vacant_chamber_all_thirty_seams_counts": [0, 0],
            "blank_subtracted_mean": float(mean), "simultaneous_99pc_halfwidth": halfwidth}


def project_spectrum(generator, point, rng):
    energies, modes = np.linalg.eigh(generator)
    # Group by separation so a round-to-decimal boundary cannot split a
    # degenerate eigenspace. The minimum physical line spacing exceeds .2.
    index = np.cumsum(np.r_[0, np.diff(energies) > 1e-7])
    levels = np.bincount(index, weights=energies) / np.bincount(index)
    weights = np.bincount(index, weights=abs(modes[point]) ** 2)
    counts = rng.multinomial(SHOTS, weights / weights.sum())
    frequencies = counts / SHOTS
    assert np.max(abs(frequencies - weights)) < FREQUENCY_ERROR
    variance = float(np.linalg.norm(generator[:, point]) ** 2 - generator[point, point] ** 2)
    return {"line_energies": levels.tolist(), "ideal_weights": weights.tolist(),
            "line_counts": counts.tolist(), "measured_mean": float(levels @ frequencies),
            "spectral_mean_halfwidth": float(np.ptp(levels) * FREQUENCY_ERROR),
            "exact_point_mean": float(generator[point, point]), "exact_point_variance": variance}


def predicted_pair(single):
    prediction = defaultdict(float)
    for a, na in zip(single["line_energies"], single["line_counts"], strict=True):
        for b, nb in zip(single["line_energies"], single["line_counts"], strict=True):
            prediction[round(a + b, 8)] += na * nb / SHOTS ** 2
    return prediction


def spectrum_study(archive=None):
    native = preparations(archive)
    mouth = native["source"]["formation_mouths"][0]
    second_mouth = native["second_mouths"][0]
    rng = np.random.default_rng(SEED)
    survey = local_survey(mouth, rng)
    generator = chamber(CELL_SEAMS)
    single = project_spectrum(generator, mouth, rng)
    assert abs(survey["blank_subtracted_mean"] - single["measured_mean"]) < (
        survey["simultaneous_99pc_halfwidth"] + single["spectral_mean_halfwidth"])
    np.testing.assert_allclose(single["ideal_weights"], [1/12, 1/4, 5/12, 1/4], atol=1e-12)
    assert single["exact_point_mean"] == 42.5 and abs(single["exact_point_variance"] - 1.25) < 1e-12
    # Freeze the complete prediction from A alone before generating the joint
    # bank. The independent reader diagonalizes the two-chamber generator.
    expected = predicted_pair(single)
    identity = np.eye(12)
    combined = np.kron(generator, identity) + np.kron(identity, generator)
    pair = project_spectrum(combined, 12 * mouth + second_mouth, rng)
    bins = [expected[round(value, 8)] for value in pair["line_energies"]]
    discrepancies = np.asarray(pair["line_counts"]) / SHOTS - bins
    # For probability vectors p,q, TV(p*p,q*q) <= 2 TV(p,q). Each of
    # the four measured single probabilities lies within the simultaneous
    # bound, hence each joint line differs from its prediction by <= 5 eps.
    assert abs(discrepancies).max() <= 5 * FREQUENCY_ERROR
    assert abs(pair["measured_mean"] - 2 * single["measured_mean"]) <= (
        pair["spectral_mean_halfwidth"] + 2 * single["spectral_mean_halfwidth"])
    blank = project_spectrum(np.zeros((1, 1)), 0, rng)
    parked = project_spectrum(chamber(()), mouth, rng)
    return {"preparations": native, "seed": SEED, "trials_per_bank_conditional_on_sharp_input": SHOTS,
            "single_line_probability_halfwidth_99pc_simultaneous": FREQUENCY_ERROR,
            "scope": "Independent simulated seam surveys and spectral analyzers on the unreshaped "
                     "birth-mouth lower charge, the registered vacant control and two isolated occupied "
                     "chambers at distinct births. External material couplings are closed. The "
                     "registered contact operator fixes the chamber energy scale and vacant reading. "
                     "The apparatus does not read an additional sector-wide matter energy.",
            "local_seam_survey": survey, "single_spectrum": single, "vacant_spectrum": blank,
            "parked_occupied_spectrum": parked, "reserved_joint_spectrum": pair,
            "joint_frequencies_predicted_from_single": bins,
            "largest_reserved_probability_residual": float(abs(discrepancies).max()),
            "joint_prediction_probability_halfwidth": 5 * FREQUENCY_ERROR}
