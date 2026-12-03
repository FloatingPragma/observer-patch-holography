"""Compare spatial and material records on different pair sectors at the first blind fractional booking."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import ceil
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, expm, schur

from ...electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ...particles.standard_model.quark_channels import ANGLE, sheet
from .unselected_colour_exchange import acquire_reader, instruments


HERE = Path(__file__).resolve().parent
COHORT = "2fd3ac7d6e6b2e59bb1eb7dd7ad42e94bfb73a077bd3e941aed06d74231f4a4c"
PREDICTION = "5a3f8adcc58c97a26b421d1dc589257cac07cbc917ac3cbbe568a2920b76a874"
FIELD = "b159e8827f7ee48074b675552b75b889a040a27a3f76050be7c696f2bf94e4ea"
OUTPUT = HERE / "transported-colour-control.json"


def verified(name, digest):
    content = (HERE / name).read_bytes()
    if sha256(content).hexdigest() != digest:
        raise ValueError("Unexpected addressed input: " + name)
    return json.loads(content)


def check_field(face_groups, apertures, a, b, colour):
    """The only moving pair constituent is on home b; the resulting field uses the actual booked term."""
    sent = swap_term(4, colour, 0)
    assert (sent.left, sent.right, sent.amplitude, sent.flux) == (colour, 4, 1, 1)
    counts = []
    for faces, chart in zip(face_groups, apertures, strict=True):
        edges = [tuple(e) for e in chart["edges"]]
        for treatment in chart["settings"]:
            h = F(treatment["step"])
            field = ElectricField(edges, faces=faces)
            field.apply_term(a, b, sent)
            assert tuple(field.read(*e) for e in edges) == tuple(
                chart["opening_field_thirds"]
            )
            ticks = F(treatment["held_out_time"]) / h
            assert ticks.denominator == 1
            for _ in range(int(ticks)):
                field.step(h)
            readings = [str(field.read(*e)) for e in edges]
            assert readings == treatment["all_seams_thirds"]
            assert all(field.read(x, y) == -field.read(y, x) for x, y in edges)
            counts.append(len(readings))
    undo = swap_term(sent.left, sent.right, sent.flux)
    assert (undo.left, undo.right, undo.flux, undo.amplitude) == (4, colour, 0, 1)
    return counts


def compiled_instruments():
    """Realize the four local colour basis readouts with the registered adjustable port exposures."""
    gates, _, _, _ = sheet()
    generators = (gates - gates.conj().transpose(0, 2, 1)) / (2j * np.sin(ANGLE))
    columns = np.concatenate(
        (generators.real.reshape(12, -1), generators.imag.reshape(12, -1)), axis=1
    ).T
    z = np.arange(3)
    phase = np.exp(2j * np.pi / 3)
    bases = [np.eye(3)] + [
        phase ** ((k * z * z)[:, None] + np.outer(z, z)) / np.sqrt(3) for k in range(3)
    ]
    steps = 256
    operators, errors, recipes = [], [], []
    for basis in bases:
        diagonal, frame = schur(basis.conj().T, output="complex")
        angles = np.angle(diagonal.diagonal())
        angles[np.isclose(abs(angles), np.pi, rtol=0, atol=1e-10)] = np.pi
        # Removing a common phase gives a traceless colour generator. No weak pulse is requested.
        h = frame @ np.diag(angles - angles.mean()) @ frame.conj().T
        desired = block_diag(h, np.zeros((2, 2)))
        weights, *_ = np.linalg.lstsq(
            columns, np.r_[desired.real.ravel(), desired.imag.ravel()], rcond=None
        )
        assert (
            np.max(np.abs(np.einsum("p,pij->ij", weights, generators) - desired))
            < 1e-12
        )
        factors = [
            expm(1j * w * g / (2 * steps))
            for w, g in zip(weights, generators, strict=True)
        ]
        one = np.eye(5, dtype=complex)
        for factor in factors + factors[::-1]:
            one = one @ factor
        compiled = np.linalg.matrix_power(one, steps)
        target = block_diag(basis.conj().T * np.exp(-1j * angles.mean()), np.eye(2))
        error = float(np.linalg.norm(compiled - target, 2))
        assert error < 0.001
        assert np.max(np.abs(compiled[3:, :3])) < 1e-12
        operators.append(np.kron(compiled[:3, :3], compiled[:3, :3]))
        errors.append(error)
        recipes.append([round(float(x), 12) for x in weights])
    eye = np.eye(9)
    sources = {
        "antisymmetric": [(eye[1] - eye[3]) / np.sqrt(2)],
        "symmetric": [(eye[1] + eye[3]) / np.sqrt(2)],
        "independent": eye,
    }
    inst = instruments()
    for name, words in sources.items():
        joint = np.array([abs(np.asarray(words) @ op.T) ** 2 for op in operators])
        assert np.max(np.abs(joint.sum(axis=-1) - 1)) < 1e-10
        odd, low, ideal_joint = inst[name]
        # Conservative bound for two local rotations and one joint event probability.
        assert np.max(np.abs(joint - ideal_joint)) <= 4 * max(errors) + 1e-12
        inst[name] = odd, low, joint
    return inst, dict(
        symmetric_product_steps=steps,
        weights_by_local_basis=recipes,
        maximum_single_code_operator_error=round(max(errors), 12),
        conservative_odd_systematic_allowance=ceil(8 * max(errors) * 1e10) / 1e10,
    )


def run():
    selection = verified("blind-endpoint-predictions.json", COHORT)
    witness = verified("blind-winding-prediction.json", PREDICTION)["witnesses"][
        "fractional"
    ]
    apertures = verified("blind-winding-field.json", FIELD)["cases"]["fractional"][
        "apertures"
    ]
    a, b = witness["source_row"], witness["receiver_row"]
    row = next(w for w in selection["admissions"] if w["source"]["row"] == a)
    p, q = row["source"]["gate_port"], row["receiver"]["gate_port"]
    assert (a, b, p, q) == (48006002, 48006004, 8, 10)
    assert row["receiver"]["row"] == b and row["gate_charges_thirds"] == [0, 1]
    stay = 0
    assert {stay, q} <= set(row["receiver"]["colour_ports"])
    assert sorted((stay, q)) in selection["local_icosahedron_edges"]

    # With the internal ordering (stationary colour, moving colour), the native
    # map is the identity on all nine label pairs between the two address layouts.
    # Their common seam update leaves no label or relative-phase information there.
    for spectator, colour in product((1, 2, 3), repeat=2):
        (quiet,) = repair_terms(4, colour, 0)
        assert (quiet.left, quiet.right, quiet.flux, quiet.amplitude) == (
            4,
            colour,
            0,
            1,
        )
        (internal,) = repair_terms(spectator, colour, 0)
        assert (internal.left, internal.right, internal.flux, internal.amplitude) == (
            spectator,
            colour,
            0,
            1,
        )
        sent = swap_term(quiet.left, quiet.right, quiet.flux)
        assert (spectator, sent.left, sent.right, sent.flux, sent.amplitude) == (
            spectator,
            colour,
            4,
            1,
            1,
        )
        assert CHARGE_THIRDS[sent.left] == 1
    counts = [
        check_field(witness["face_apertures"], apertures, a, b, c) for c in (1, 2, 3)
    ]
    assert counts[0] == counts[1] == counts[2]

    # Separate fresh copies. The two local observers select the same one of
    # four calibrated qutrit bases and later compare their addressed outcomes.
    # The three launch sectors keep both mouth charges and the opening field fixed.
    inst, calibration = compiled_instruments()
    protocol = dict(
        shot_count_per_arm_per_reader=65536, detector_seed=2026120353, family_error=0.01
    )
    readings = {}
    for sector, ideal_odd in (
        ("antisymmetric", 1),
        ("symmetric", 0),
        ("independent", 1 / 3),
    ):
        reading = acquire_reader(
            "transported/" + sector,
            sector,
            "three_code",
            "local_coincidence",
            inst,
            protocol,
            6,
        )
        systematic = calibration["conservative_odd_systematic_allowance"]
        lo, hi = reading["odd_99"]
        reading["odd_99_including_compilation"] = [
            max(0, lo - systematic),
            min(1, hi + systematic),
        ]
        assert reading["odd_99"][0] <= ideal_odd <= reading["odd_99"][1]
        readings[sector] = reading
    assert readings["antisymmetric"]["odd_99"][0] > readings["symmetric"]["odd_99"][1]
    assert readings["antisymmetric"]["odd_99"][0] > 0.5
    return dict(
        run=selection["run"],
        release=selection["release"],
        native_manifest_sha256=selection["native_manifest_sha256"],
        matter_forecast_sha256=COHORT,
        destination_witness_sha256=PREDICTION,
        exterior_field_receipt_sha256=FIELD,
        stationary_site=[b, stay],
        carried_site_before=[b, q],
        carried_site_after=[a, p],
        opening_owner_charge_change_in_thirds={str(a): 1, str(b): -1},
        pair_sector_casimir={"antisymmetric": "4/3", "symmetric": "10/3"},
        field_settings_per_colour=len(counts[0]),
        exterior_pointer_values_per_colour=sum(counts[0]),
        protocol=protocol,
        family_of_intervals=6,
        port_calibration=calibration,
        readings_after_transport=readings,
        scope="Commissioned matched pair sectors at the blinded gateway, using common calibrated colour frames. One constituent moves; each sector has its original total +2e/3, with the same +e/3 transfer, local marginal on each RG constituent in the two symmetry controls, and exterior flux history. Local coincidence is compared between the separated constituents. These settings do not measure an autonomous pair preparation, a colour-valued seam force or physical spin.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    modes = cli.add_mutually_exclusive_group(required=True)
    modes.add_argument("--write", action="store_true")
    modes.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run()
    text = json.dumps(result, indent=2) + "\n"
    if args.write:
        OUTPUT.write_text(text)
    elif text != OUTPUT.read_text():
        raise ValueError("Colour and seam controls differ from the recorded replay")
    for name, r in result["readings_after_transport"].items():
        print(name, r["equal_clicks"], r["admitted"], r["odd_99"])
    print(
        result["field_settings_per_colour"],
        result["exterior_pointer_values_per_colour"],
    )
