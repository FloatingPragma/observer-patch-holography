"""Read a phase developing between two orbitals of the same tagged lower stock."""

from hashlib import sha256
import json
from math import asin, atan2, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA, WEAK_DOWN, WEAK_UP
from ....electric import ElectricField, repair_terms
from .staged_echo import CAMERAS, CLOCK, PARTNER, SOURCE, closed_loop, decode_clock, form, graph_for


RELEASE = "20261203-electric-seams-v1"
RUN = "level202-r3000"
MANIFEST_SHA = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
PORTS_SHA = "5f07ac87c246cc62f26a0b125177d05d791979f4dbe4ed4598cd91efe39578a9"
SEED, SHOTS = 2026120371, 1 << 19
EXPOSURE = pi / 6
STOPS = tuple(range(10))
FIT_END = 4
PARKED_STOPS = (0, 4, 9)


def source_records(archive):
    rows, graph = graph_for(CAMERAS, "face")
    source, partner = rows[SOURCE], rows[PARTNER]
    source_slot, partner_slot = source[4].index(PARTNER), partner[4].index(SOURCE)
    assert (source[6][source_slot], partner[6][partner_slot]) == (18, 24)
    assert source[7][source_slot] == partner[7][partner_slot] == 1
    assert all(b in graph[a] for a, b in closed_loop(CLOCK))
    assert {SOURCE, PARTNER}.isdisjoint(CLOCK)
    camera = (CAMERAS / "face.json").read_bytes()
    packet = json.loads(camera)
    assert (packet["run"], packet["release"]) == (RUN, RELEASE)
    mouth = source[3][source_slot]
    assert (mouth, partner[3][partner_slot]) == (10, 8)
    if archive is not None:
        archive = Path(archive)
        manifest = (archive / RUN / "manifest.json").read_bytes()
        assert sha256(manifest).hexdigest() == MANIFEST_SHA
        files = json.loads(manifest)["files"]
        verified = json.loads((archive.parent / "verification.json").read_bytes())["files"]
        for name, width in (("ports.u8", 3), ("keys.u64", 8), ("core-mask.u8", 1)):
            key = f"{RUN}/material/{name}"
            entry = files[key]
            path = archive / key
            assert verified[key] == {"bytes": entry["bytes"], "sha256": entry["sha256"]}
            assert path.stat().st_size == entry["bytes"]
            if name == "ports.u8":
                assert entry["sha256"] == PORTS_SHA
            with path.open("rb") as stream:
                for row in (source, partner):
                    stream.seek(row[2] * width)
                    word = stream.read(width)
                    if name == "ports.u8":
                        assert list(word) == row[3]
                    else:
                        assert int.from_bytes(word, "little") == (row[0] if name == "keys.u64" else 1)
    edges, initial, stocks = form(0)
    field = ElectricField(edges, initial)
    assert (stocks[SOURCE], stocks[PARTNER]) == (WEAK_DOWN, WEAK_UP)
    assert (field.enclosed([SOURCE]), field.enclosed([PARTNER])) == (-3, 0)
    quiet, = repair_terms(stocks[SOURCE], stocks[PARTNER], field.read(SOURCE, PARTNER))
    assert (quiet.left, quiet.right, quiet.amplitude, quiet.flux) == (WEAK_DOWN, WEAK_UP, 1, quiet.prior_flux)
    return {"release": RELEASE, "run": RUN, "manifest_sha256": MANIFEST_SHA,
            "camera_sha256": sha256(camera).hexdigest(), "native_ports_sha256": PORTS_SHA,
            "source_partner": [SOURCE, PARTNER], "archive_rows": [source[2], partner[2]],
            "formation_slots": [source_slot, partner_slot], "formation_mouths": [mouth, partner[3][partner_slot]],
            "formation_coin": 0, "conditional_lower_weight_given_coin": "1/2",
            "weight_of_coin_and_herald_per_strict_birth": "1/4",
            "enclosed_charge_thirds": [-3, 0]}


def free_guide(mouth):
    # Each joined seam contributes (I-S)/2 plus kappa times the squared load
    # contrast. In the one-load sector only its two endpoints carry contrast.
    identity = np.eye(12)
    generator = np.zeros((12, 12))
    adjacency = np.zeros_like(generator)
    for a, b in CELL_SEAMS:
        interchange = identity.copy()
        interchange[[a, b]] = interchange[[b, a]]
        generator += (identity - interchange) / 2
        generator[a, a] += KAPPA
        generator[b, b] += KAPPA
        adjacency[a, b] = adjacency[b, a] = 1
    scalar = 5 * KAPPA
    laplacian = 5 * identity - adjacency
    np.testing.assert_allclose(generator, scalar * identity + laplacian / 2)
    values, modes = np.linalg.eigh(generator)
    gap = (5 - sqrt(5)) / 2
    slow_space = modes[:, np.isclose(values, scalar + gap)]
    bright = slow_space @ slow_space[mouth, :]
    bright /= np.linalg.norm(bright)
    uniform = np.ones(12) / sqrt(12)
    np.testing.assert_allclose(generator @ bright, (scalar + gap) * bright, atol=1e-12)
    np.testing.assert_allclose([uniform @ bright, bright[mouth]], [0, .5], atol=1e-12)
    return generator, uniform, bright


def detector(wave, uniform, bright):
    # The Y-port labels assign a positive angle to the phase advance of v.
    projected = [np.vdot(uniform, wave), np.vdot(bright, wave)]
    a, b = projected
    outside = 1 - abs(a) ** 2 - abs(b) ** 2
    return np.array([[abs(a + sign * turn * b) ** 2 / 2 for sign in (1, -1)] + [outside]
                     for turn in (1, 1j)])


def acquisition(generator, uniform, bright, mouth, rng, *, parked=False):
    clock_edges = closed_loop(CLOCK)
    clock = ElectricField(clock_edges, dict.fromkeys(clock_edges, 1), faces=[CLOCK])
    magnetic = 0
    launch = np.eye(12, dtype=complex)[:, mouth]
    wave = launch.copy()
    step = np.eye(12) if parked else expm(-1j * EXPOSURE * generator)
    records = []
    for stop in STOPS:
        if not parked or stop in PARKED_STOPS:
            electric = clock.read(*clock_edges[0])
            clock_word = [str(electric), str(magnetic)]
            probabilities = detector(wave, uniform, bright)
            # A common drive on all occupied orbitals gives exactly the same
            # three local outcomes. Its scalar shift includes the reference.
            shifted = expm(-1j * stop * EXPOSURE * (generator + 7 * np.eye(12))) @ launch
            if not parked:
                np.testing.assert_allclose(detector(shifted, uniform, bright), probabilities, atol=8e-13)
                gap = (5 - sqrt(5)) / 2
                analytic = np.array([np.cos(gap * stop * EXPOSURE), np.sin(gap * stop * EXPOSURE)]) / sqrt(12)
                np.testing.assert_allclose(probabilities[:, 0] - probabilities[:, 1], analytic, atol=8e-13)
            np.testing.assert_allclose(probabilities[:, 2], 2/3, atol=8e-13)
            counts = [rng.multinomial(SHOTS, p).tolist() for p in probabilities]
            records.append({"field_clock_word": clock_word, "clock_read": decode_clock(clock_word),
                            "counts_X_Y_plus_minus_outside": counts})
        wave = step @ wave
        old = clock.read(*clock_edges[0])
        clock.step()
        magnetic = 3 * (clock.read(*clock_edges[0]) - old)
    return records


def read_angles(records, sign_bound):
    for row in records:
        readings = [(plus - minus) / SHOTS for plus, minus, outside in row["counts_X_Y_plus_minus_outside"]]
        x, y = readings
        radius = sqrt(2) * sign_bound
        row["signed_xy"] = readings
        row["principal_phase_rad"] = atan2(y, x)
        row["phase_99pc_halfwidth_rad"] = asin(radius / abs(complex(x, y)))
    return np.unwrap([row["principal_phase_rad"] for row in records])


def orbital_study(archive=None):
    """Compute and sample fresh local pointer records. Optional archive is the observations directory."""
    source = source_records(archive)
    mouth = source["formation_mouths"][0]
    generator, uniform, bright = free_guide(mouth)
    rng = np.random.default_rng(SEED)
    running = acquisition(generator, uniform, bright, mouth, rng)
    parked = acquisition(generator, uniform, bright, mouth, rng, parked=True)
    # A signed outcome is in [-1,1], including zero outside the two modes.
    signed_banks = 2 * (len(running) + len(parked))
    sign_bound = sqrt(2 * log(2 * signed_banks / .01) / SHOTS)
    unwrap = read_angles(running, sign_bound)
    read_angles(parked, sign_bound)
    readings = np.array([row["clock_read"] for row in running])
    np.testing.assert_array_equal(np.diff(readings), 1)
    half = np.array([row["phase_99pc_halfwidth_rad"] for row in running])
    # The finite one-cell spectral diameter bounds the phase per adjacent
    # appointment. Its upper bound plus the two endpoint errors excludes a wrap.
    width = np.ptp(np.linalg.eigvalsh(generator))
    assert width * EXPOSURE + 2 * max(half) < pi
    separation = (readings[FIT_END] - readings[0]) * EXPOSURE
    slope = (unwrap[FIT_END] - unwrap[0]) / separation
    slope_half = (half[FIT_END] + half[0]) / separation
    held = []
    for idx in range(FIT_END + 1, len(running)):
        elapsed = (readings[idx] - readings[FIT_END]) * EXPOSURE
        expected = unwrap[FIT_END] + slope * elapsed
        residual = abs(unwrap[idx] - expected)
        allowed = half[idx] + half[FIT_END] + elapsed * slope_half
        assert residual < allowed
        held.append({"clock_read": int(readings[idx]), "predicted_rad": float(expected),
                     "measured_unwrapped_rad": float(unwrap[idx]),
                     "absolute_residual": float(residual), "simultaneous_tolerance_rad": float(allowed)})
    assert abs(slope - (5 - sqrt(5)) / 2) <= slope_half
    assert all(abs(row["principal_phase_rad"]) < row["phase_99pc_halfwidth_rad"] for row in parked)
    return {"source": source, "scope": "Matched heralded births with the original lower stock at "
            "its formation mouth in a commissioned isolated all-open guide. The same stock supplies both "
            "orbital components. No addressed code or path phase pulse during the hold. Terminal "
            "X/Y analyzers and disjoint field-clock appointments are supplied. Counts are simulated.",
            "clock_observer": CLOCK[0], "clock_face": CLOCK, "guide_exposure_per_field_appointment": "pi/6",
            "occupied_generator": "40 I + (5 I - A)/2 on the 12 ports, times identity on code",
            "modal_populations_at_raw_mouth": ["1/12 uniform", "1/4 bright slow", "2/3 other"],
            "seed": SEED, "shots_per_analyzer_given_birth_herald": SHOTS,
            "simultaneous_99pc_sign_halfwidth": sign_bound, "running_guide_records": running,
            "parked_guide_records": parked, "first_fit_clock_labels": [0, FIT_END],
            "observed_rad_per_guide_exposure": float(slope),
            "simultaneous_99pc_rate_interval": [float(slope-slope_half), float(slope+slope_half)],
            "nine_appointment_phase_advance_rad": float(unwrap[-1] - unwrap[0]),
            "nine_appointment_advance_halfwidth_rad": float(half[-1] + half[0]),
            "held_out": held, "expected_orbital_gap": "(5-sqrt(5))/2",
            "invariant_shift_control": "Adding 7 I to the full occupied generator preserves each "
            "X/Y/outside probability to 8e-13 at all ten stops."}
