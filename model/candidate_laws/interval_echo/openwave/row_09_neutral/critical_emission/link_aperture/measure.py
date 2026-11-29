"""Compare full ordinary first-link release with the inherited weak links."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
import json
from math import cos, log, pi, sin, sqrt
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.linalg import expm, schur

from model.executable_model import federation

from ...passive_decay.measure import compare_records
from .. import emitter
from ..apparatus import Guide, aperture
from ..charge_open_tag import measure as opened
from ..cycle_energy import measure as calorimeter


HERE = Path(__file__).resolve().parent
DRIVES = {"native": 2 / 65, "half": 1 / 65}
PAULI = {"I": np.eye(2), "X": opened.X, "Y": opened.Y, "Z": opened.Z}
LENGTHS = (23, 45)


def pauli_expectation(contraction, word):
    # A Gaussian parity eigenstate has no odd Majorana moments.
    if sum(kind in ("Y", "Z") for _, kind in word) % 2:
        return 0.0
    phase, indices = 1j**0, []
    for j, kind in word:
        if kind == "I":
            continue
        if kind == "X":
            phase *= 1j
            rows = (2 * j, 2 * j + 1)
        else:
            phase *= 1j**j
            rows = (*range(2 * j), 2 * j + (kind == "Y"))
        for row in rows:
            place = int(np.searchsorted(indices, row))
            repeated = place < len(indices) and indices[place] == row
            if (len(indices) - place - repeated) % 2:
                phase *= -1
            if repeated:
                indices.pop(place)
            else:
                indices.insert(place, row)
    value = phase * opened.wick(contraction, indices)
    np.testing.assert_allclose(value.imag, 0, atol=3e-12, rtol=0)
    return value.real


def tail_stock(covariance, width, charge_sign):
    n = len(covariance) // 2
    predecessor, affected = n - width - 1, n - width
    left, right = ((predecessor, "Z"),), ((affected, "Z"),)
    inner = range(affected + 1, n)
    out = np.zeros((2 ** len(inner), 2 ** len(inner)), dtype=complex)
    w = opened.contract(covariance)
    for kinds in product(PAULI, repeat=len(inner)):
        suffix = tuple(zip(inner, kinds, strict=True))
        p = (
            pauli_expectation(w, suffix)
            + charge_sign * pauli_expectation(w, left + suffix)
            + charge_sign * pauli_expectation(w, right + suffix)
            + pauli_expectation(w, left + right + suffix)
        ) / 4
        tx = np.ones((1, 1))
        for label in kinds:
            tx = np.kron(tx, PAULI[label])
        out += p * tx / (2 ** len(inner))
    a, b = 2 * predecessor + 1, 2 * affected
    np.testing.assert_allclose(np.trace(out), (1 + covariance[a, b]) / 4, atol=2e-12)
    assert np.linalg.eigvalsh(out)[0] >= -2e-12
    return out


def local_pauli(n, at, letter):
    result = np.ones((1, 1))
    for i in range(n):
        result = np.kron(result, PAULI[letter if i == at else "I"])
    return result


def frozen_neighbor_clock(width, polarity, dwell, theta):
    """The same terminal phase in the intact tail of a signed aperture."""
    n = width - 1
    x = sum(local_pauli(n, j, "X") for j in range(n))
    z = [local_pauli(n, j, "Z") for j in range(n)]
    # The inner affected dimer is 00 or 22, making the first link a local Z phase.
    links = polarity * z[0] + sum(a @ b for a, b in zip(z[:-1], z[1:], strict=True))
    u = expm(-1j * (65 / 4) * dwell * links) @ expm(1j * opened.DELTA * x / 2)
    tri, frame = schur(u, output="complex")
    np.testing.assert_allclose(tri, np.diag(tri.diagonal()), atol=2e-14)
    phases = -np.angle(tri.diagonal())
    order = np.argsort(phases)
    phases, frame = phases[order], frame[:, order]
    phase_probe = frame.conj().T @ z[-1] @ frame
    possible = [j for j in range(1, len(phases)) if abs(phase_probe[0, j]) > 1e-8]
    first = possible[0]
    gap = float(phases[first] - phases[0])
    loss = phases[None, :] - phases[:, None]
    registered = phase_probe * aperture(theta - loss, opened.CLOCK_LABELS)
    on_line = phase_probe * aperture(gap - loss, opened.CLOCK_LABELS)
    return frame @ registered @ frame.conj().T, {
        "positive_signed_line": gap / (opened.DELTA + dwell),
        "on_line_acceptance": float(np.linalg.norm(on_line[:, first]) ** 2),
        "inherited_light_label_acceptance": float(
            np.linalg.norm(registered[:, first]) ** 2
        ),
    }


def shifted_neutral_tag(covariance, vector, width, half_dwell_cosine):
    # The original two-Majorana formula is covariant under relabeling its indices.
    n = len(vector) // 2
    previous = [2 * n - 5, 2 * n - 4]
    current = [2 * n - 2 * width - 1, 2 * n - 2 * width]
    order = np.arange(2 * n)
    if width != 2:
        order[previous], order[current] = current, previous
    return opened.neutral_tag(
        covariance[np.ix_(order, order)], vector[order], half_dwell_cosine
    )[0]


def evolved_source(length, drive, source_duty, kind, wait, stock_drive=None):
    guide = Guide(length, drive, source_duty)
    start = emitter.launch(Guide(length, stock_drive or drive, 0), kind)
    rotation = np.linalg.matrix_power(guide.r, wait)
    return guide, rotation @ start @ rotation.T


def arm(length, width, drive, source_duty, kind, target, cutoff, stock_drive=None):
    guide, evolved = evolved_source(
        length, drive, source_duty, kind, 4 * length, stock_drive
    )
    vector, bright, light, energies = opened.clock_row(guide, target, cutoff)
    dwell = guide.period - opened.DELTA
    c, s = cos(dwell / 2), sin(dwell / 2)
    charges = {
        -2 * polarity: frozen_neighbor_clock(
            width, polarity, dwell, target * guide.period
        )
        for polarity in (1, -1)
    }
    native_perturbation = bright + light * (1 - c)
    visits = []
    for parent in (1, -1, None):
        p, post = (
            emitter.selected_parent(evolved, parent)
            if parent is not None
            else (1.0, evolved)
        )
        law = np.zeros((3, 2), dtype=float)
        if post is not None:
            law[1, 0] = p * shifted_neutral_tag(post, vector, width, c)
            for index, charge in ((0, -2), (2, 2)):
                u, _ = charges[charge]
                stock = p * s * s * tail_stock(post, width, -charge // 2)
                yes = np.trace(u @ stock @ u.conj().T).real
                law[index] = (yes, np.trace(stock).real - yes)
            law[1, 1] = p - law.sum()
        assert law.min() > -2e-12
        np.testing.assert_allclose(law.sum(), p, atol=3e-12)
        absent = p * native_perturbation**2
        if len(energies):
            before = opened.overlap_interval(law[1, 0], sqrt(absent))
            after = opened.overlap_interval(
                law[1, 0], sqrt(max(0, law[1].sum())) * bright
            )
        else:
            assert law[1, 0] <= absent + 2e-13
            before = after = [0.0, 0.0]
        visits.append(
            {
                "parent_exchange": parent,
                "charge_then_clock_per_original_launch": law.tolist(),
                "light_before_opening": before,
                "light_in_measured_zero_branch": after,
                "no_preopening_light_tag_upper": absent,
            }
        )
    full = np.asarray([p["charge_then_clock_per_original_launch"] for p in visits])
    np.testing.assert_allclose(full[:2].sum(), 1, atol=1e-12)
    return {
        "source": kind,
        "common_drive": drive,
        "source_stock_drive": stock_drive or drive,
        "first_link_fraction": source_duty,
        "positive_mode_energies_below_cutoff": energies.tolist(),
        "signed_companion_clock": {str(q): c[1] for q, c in charges.items()},
        "record_banks": visits,
        "opening_switch_work": opened.native_switch(dwell),
    }


def saved_contact_draws(rows):
    """Keep the independent count bank fixed when replaying rounded probabilities."""
    draws = iter(bank for row in rows for bank in row["daughter_and_cold_bins"])
    family = 7 * 2 * len(rows)

    def checked_draw(shots, proportions):
        bank = np.asarray(next(draws))
        assert shots == calorimeter.SHOTS
        assert bank.shape == (7,) and bank.dtype.kind in "iu"
        assert bank.min() >= 0 and bank.sum() == shots
        deviation = sqrt(log(2 * family / 1e-6) / (2 * shots))
        np.testing.assert_allclose(bank / shots, proportions, atol=deviation, rtol=0)
        return bank

    return SimpleNamespace(multinomial=checked_draw)


def ordinary_full_link_energy(board, ports, length, rng, archive=None):
    g = Guide(length, "native", 1)
    a, b, da, db = calorimeter.layers(length, DRIVES["native"], 1)
    slope, allowance = calorimeter.slope_and_error(g, a, b, da, db)
    mode, admissions = calorimeter.enroll(g)
    source = (mode, g.c, a @ mode @ a.T, a @ g.c @ a.T)
    draws = (
        rng if archive is None else saved_contact_draws(archive["native_contact_rows"])
    )
    rows = calorimeter.records(ports, board, source, admissions, draws)
    duty = DRIVES["native"]
    intra = [int(i % 2 == 0) for i in range(len(rows))]
    inter = [1 - i for i in intra]
    coefficients = [
        (x + duty * y) / (1 + duty) for x, y in zip(intra, inter, strict=True)
    ]
    summary = calorimeter.summary(rows, coefficients, allowance)
    np.testing.assert_allclose(summary["calculated"], slope, atol=3e-11, rtol=0)
    return {
        "native_contact_rows": rows,
        "original_admission_or_refusal_probabilities": admissions.tolist(),
        "cycle_average_contact_energy": summary,
        "held_scale_phase_derivative_energy": slope,
        "first_switch_work_relative_to_matched_vacuum": calorimeter.summary(
            rows, [y - x for x, y in zip(intra, inter, strict=True)], allowance
        ),
    }


def apertures(board, rails, width):
    split = len(rails) - 2 * width
    assert tuple(sorted(rails[split - 1 : split + 1])) in set(board.seams)
    # Supply the parent and charge-open pair to the original three-meter compiler.
    # Its final two dimers identify the pointer targets. Include the last rotors
    # in the protected owner list independently as part of the full path.
    protected = {p // 12 for p in rails}
    pointers = {}
    for name, pair in (
        ("parent", rails[:2]),
        ("outside", rails[split - 2 : split]),
        ("inside", rails[split : split + 2]),
    ):
        route = opened.routes(board, protected)
        source = [route["source_park"], route["source_cross"]]
        paths = [
            route["endpoint_transposition_paths"][route["target_ports"].index(v)]
            for v in pair
        ]
        pointers[name] = {
            "data_ports": list(pair),
            "pointer_ports": source,
            "routes": paths,
            "round_trip_swaps": [
                2 * opened.physical.validate_route(board, path, *source)
                for path in paths
            ],
        }
        protected.add(source[0] // 12)
    return {
        "opened_link": list(rails[split - 1 : split + 1]),
        "aperture_ports": list(rails[split:]),
        "pointer_routes": pointers,
    }


def motion_check(length, drive):
    """True downstream orientation signal with the same active detuned receiver."""
    result = []
    for wait in (0, 4 * length, 9 * length, 18 * length, 36 * length):
        values = []
        for kind in ("parent", "sham"):
            _, c = evolved_source(length, drive, 1, kind, wait)
            values.append((1 + c[-2, -1]) / 2)
        result.append(
            {
                "waits": wait,
                "end_exchange_plus": values,
                "pulse_excess": values[0] - values[1],
            }
        )
    assert abs(result[0]["pulse_excess"]) < 1e-12
    assert any(abs(row["pulse_excess"]) > 1e-10 for row in result[1:])
    return result


def compare_to_controls(decay, cold, cut):
    result = []
    for selected in (0, 2):
        d, a, b = [case["record_banks"][selected] for case in (decay, cold, cut)]
        result.append(
            {
                label: d[label][0] - max(a[label][1], b[label][1])
                for label in ("light_before_opening", "light_in_measured_zero_branch")
            }
        )
    return result


def maximum_chart(level, cutoff, calibration):
    board = federation(level)
    _, path, _ = opened.prior.guide(board)
    n = (len(path) - 2) // 2
    label = round(256 * pi / ((2 * n + 1) * (1 + DRIVES["native"]))) / 256
    decay, cold, cut = [
        arm(n, 2, "native", dwell, kind, label, cutoff)
        for dwell, kind in ((1, "parent"), (1, "sham"), (0, "parent"))
    ]
    return {
        "owners": board.cells,
        "maximum_complete_dimers": n,
        "inherited_label_below_cutoff": bool(label < cutoff),
        "nominal_frequency_label": label,
        "geometry": apertures(board, path[1 : 1 + 2 * n], 2),
        "independent_charge_columns": opened.charge_support(n, calibration),
        "parent_cold_cut": [decay, cold, cut],
        "excess_lower": compare_to_controls(decay, cold, cut),
    }


def run(archive=None):
    original = opened.SOURCE / "emitter.json"
    saved = json.loads(original.read_text())
    board = federation(2)
    _, path, _ = opened.prior.guide(board)
    calibration = opened.pointer_columns()
    panels = {}
    rng = np.random.default_rng(90135)
    period = Guide(LENGTHS[-1], "native", 1).period
    cutoff = (
        0.1 * (saved["clock"]["energy"] - saved["clock"]["simultaneous_error"]) / period
    )
    for length in LENGTHS:
        rails = path[1 : 1 + 2 * length]
        info = next(
            p
            for p in saved["panels"]
            if p["dimers"] == length and p["source_link_fraction"] == 0.5
        )
        target = info["target"]
        cut = arm(length, 2, "native", 0, "parent", target, cutoff)
        arms = []
        for width, drive, dwell, stock in [
            (2, "native", q, "native") for q in (0, 0.25, 0.5, 1)
        ] + [
            (2, "half", 1, "half"),
            (2, "half", 1, "native"),
            (3, "native", 1, "native"),
            (3, "half", 1, "half"),
            (3, "half", 1, "native"),
        ]:
            decay, cold = [
                arm(length, width, drive, dwell, kind, target, cutoff, stock)
                for kind in ("parent", "sham")
            ]
            cut_here = (
                cut
                if width == 2 and drive == "native"
                else arm(length, width, drive, 0, "parent", target, cutoff, stock)
            )
            excess = compare_to_controls(decay, cold, cut_here)
            holds = dict(
                geometry=apertures(board, rails, width),
                independent_charge_columns=opened.charge_support(length, calibration),
            )
            arms.append(
                {
                    **holds,
                    "dimers_in_aperture": width,
                    "decay": decay,
                    "cold": cold,
                    "cut_parent": cut_here,
                    "excess_lower": excess,
                }
            )
        bank = (
            None
            if archive is None
            else archive["panels"][str(length)]["ordinary_full_link_energy"]
        )
        ordinary = ordinary_full_link_energy(board, rails, length, rng, bank)
        lo, hi = ordinary["cycle_average_contact_energy"]["simultaneous_99pct_interval"]
        assert 0 < lo < hi < cutoff
        for row in arms:
            d = row["decay"]
            if d["common_drive"] == "half":
                assert not d["positive_mode_energies_below_cutoff"]
                assert all(
                    bank["light_before_opening"][0] == 0 for bank in d["record_banks"]
                )
            elif d["first_link_fraction"] != 0:
                assert len(d["positive_mode_energies_below_cutoff"]) == 1
                assert all(min(values.values()) > 0 for values in row["excess_lower"])
                bank = np.asarray(
                    d["record_banks"][0]["charge_then_clock_per_original_launch"]
                )
                assert min(bank[[0, 2]].sum(axis=1)) > 0
        panels[str(length)] = {
            "target_and_cutoff": [target, cutoff],
            "ordinary_full_link_energy": ordinary,
            "first_link_and_aperture_arms": arms,
            "injected_packet_with_closed_source_link": arm(
                length, 2, "native", 0, "packet", target, cutoff
            ),
            "motion_under_half_common_duty": motion_check(length, "half"),
        }
    return {
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "original_emitter_sha256": sha256(original.read_bytes()).hexdigest(),
        "ordinary_energy_draw_seed": 90135,
        "ordinary_energy_draws_per_contact_and_arm": calorimeter.SHOTS,
        "joint_clock_outcomes": ["frequency_port", "complement"],
        "receiver_charge_order": list(opened.SIGNS),
        "physical_read_order": [
            "parent_exchange",
            "parent_and_signed_charge_pointers",
            "last_dimer_clock",
        ],
        "maximum_shorter_charts": [
            maximum_chart(level, cutoff, calibration) for level in (0, 1)
        ],
        "panels": panels,
    }


def main():
    args = ArgumentParser(description=__doc__)
    args.add_argument("--write", type=Path)
    parsed = args.parse_args()
    if parsed.write:
        result = run()
        with parsed.write.open("x") as stream:
            json.dump(result, stream, allow_nan=False, indent=1)
            stream.write("\n")
    else:
        saved = json.loads((HERE / "results.json").read_text())
        result = run(saved)
        compare_records(saved, result)
    for n, panel in result["panels"].items():
        for arm_record in panel["first_link_and_aperture_arms"]:
            t = arm_record["decay"]
            if t["common_drive"] == "native" and t["first_link_fraction"] == 1:
                print(
                    n + " dimers",
                    "aperture",
                    arm_record["dimers_in_aperture"],
                    "full ordinary link excess",
                    arm_record["excess_lower"],
                )


if __name__ == "__main__":
    main()
