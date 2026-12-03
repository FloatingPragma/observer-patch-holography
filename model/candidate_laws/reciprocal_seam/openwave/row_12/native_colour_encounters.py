"""Compare the two original retained stocks brought together by a native reservation."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...electric import CHARGE_THIRDS, repair_terms, swap_term
from . import archived_gate_comparison as archive_reader
from .blind_winding import Chart
from .observer_reservations import read_panel
from .transported_colour_control import compiled_instruments
from .unselected_colour_exchange import acquire_reader, rng_for


OUTPUT = Path(__file__).with_name("native-colour-encounters.json")
PROTOCOL = dict(
    selection="Take every native reservation with two retained singles in the registered 512-row midpoint window. Count the original two-colour sharp readings. Use the first such initiating row for fresh five-level copies and the full set of controls.",
    charge_herald="On fresh copies, each owner compares its incoming single to the +e/3 charge projector, leaving its colour and held reference unread. Save all refusals. Perform the full idle exchange only on this joint herald for the conditional colour reading.",
    reader="Compare the two local outcomes in the same one of four calibrated colour bases after the idle exchange. Retain the source owner, native slot, material mouth and reversed position of the two original stocks.",
    custody_control="On separate five-level copies, read each held reference in the native computational basis and compare both data ends to the references after a full swap, a withheld swap and the inverse. A correct crossing and a retained single are distinguishable when the two held labels differ.",
    shot_count_per_arm_per_reader=65536,
    detector_seed=2026120384,
    family_error=0.01,
)


def require(test, message):
    if not test:
        raise ValueError(message)


def select_encounters(archive, ldc):
    deposited = archive_reader.run(archive, ldc)
    reservations = read_panel(archive)
    folder = archive / archive_reader.RUN
    manifest = json.loads((folder / "manifest.json").read_bytes())
    chart = Chart(folder, archive_reader.EXPECTED_MANIFEST)
    rows = np.memmap(folder / "material/rows.u8", mode="r", dtype="u1").reshape(-1, 48)
    ports = np.memmap(folder / "material/ports.u8", mode="r", dtype="u1").reshape(-1, 3)
    grants = {v["source"]: v for v in reservations["offers"] if v["disposition"] == 1}
    require(
        set(grants) == {c["source"] for c in deposited["cases"]},
        "Grant and exchange panels differ",
    )
    encounters = []
    for c in deposited["cases"]:
        if (c["source_charge_thirds"], c["receiver_charge_thirds"]) != (1, 1):
            continue
        a, b = c["source"], c["receiver"]
        s, t = c["source_slot"], c["receiver_slot"]
        offer = grants[a]
        require(
            (offer["receiver"], offer["slot"], offer["return_slot"]) == (b, s, t)
            and chart.follow(a, s) == (b, t),
            "Address or facing slot differs",
        )
        require(
            all(rows[v, :4].tolist() == [1, 1, 1, 255] for v in (a, b)),
            "Stocks did not start with separate references",
        )
        for v in (a, b):
            require(
                all(int(x) >> 4 in (0, 3) for x in rows[v, 4:7]),
                "A stock's primary history contains a birth",
            )
        p, q = int(ports[a, s]), int(ports[b, t])
        require(
            rows[a, 25:29].tolist() == [p, q, p, q]
            and int(rows[b, 37 + t]) == 8 + 2 * int(rows[a, 31]) + int(rows[a, 32]),
            "Receiver pointer or material mouth differs",
        )
        require(
            c["read_forward_thirds"] == c["read_return_thirds"] == [0, 0],
            "Equal-charge exchange changed a seam reading",
        )
        encounters.append(
            dict(
                source=a,
                peer=b,
                source_offset_key=int(chart.arrays["keys.u64"][a, 0]),
                peer_offset_key=int(chart.arrays["keys.u64"][b, 0]),
                slots=[s, t],
                mouths=[p, q],
                native_chart=int(rows[a, 24]),
                joint_charge_thirds=[1, 1],
                forward_and_inverse_seam_changes_thirds=[
                    c["read_forward_thirds"],
                    c["read_return_thirds"],
                ],
            )
        )
    require(
        encounters and all(w["source"] >= encounters[0]["source"] for w in encounters),
        "Empty or reordered panel",
    )
    return manifest, deposited, encounters


def exchange_table():
    """Follow every incoming data word through the primary service, exchange and inverse."""
    outgoing = {}
    colour_swap = np.zeros((9, 9))
    for i, j in product(range(1, 6), repeat=2):
        (settled,) = repair_terms(i, j)
        require(
            (
                settled.left,
                settled.right,
                settled.amplitude,
                settled.flux,
                settled.collar,
            )
            == (i, j, 1, 0, None),
            "Primary changed retained stocks",
        )
        forward = swap_term(settled.left, settled.right, settled.flux)
        inverse = swap_term(forward.left, forward.right, forward.flux)
        require(
            (forward.left, forward.right, forward.amplitude, forward.flux)
            == (j, i, 1, CHARGE_THIRDS[j] - CHARGE_THIRDS[i]),
            "Full exchange differs",
        )
        require(
            (inverse.left, inverse.right, inverse.amplitude, inverse.flux)
            == (i, j, 1, 0),
            "Inverse differs",
        )
        outgoing[i, j] = (forward.left, forward.right)
        admitted = CHARGE_THIRDS[i] == CHARGE_THIRDS[j] == 1
        require(
            admitted == (i <= 3 and j <= 3),
            "Charge herald and reader calibration differ",
        )
        require(
            admitted
            == (CHARGE_THIRDS[forward.left] == CHARGE_THIRDS[forward.right] == 1),
            "Exchange changed joint admission",
        )
        if admitted:
            colour_swap[
                3 * (forward.left - 1) + forward.right - 1, 3 * (i - 1) + j - 1
            ] = forward.amplitude
    require(
        np.array_equal(colour_swap.T @ colour_swap, np.eye(9)),
        "Colour transfer lost a word",
    )
    blank = outgoing[4, 1]
    require(
        tuple(CHARGE_THIRDS[v] for v in blank) == (1, 0),
        "Neutral/colour blank could pass the joint herald",
    )
    return outgoing, colour_swap


def custody(outgoing, w):
    # Reading the two held references on fresh copies makes both origin labels accessible.
    rng = rng_for(
        f"native-encounter/{w['source']}/{w['peer']}/custody", PROTOCOL["detector_seed"]
    )
    before = rng.integers(1, 6, size=(PROTOCOL["shot_count_per_arm_per_reader"], 2))
    forward = np.array([outgoing[i, j] for i, j in before])
    inverse = np.array([outgoing[i, j] for i, j in forward])
    herald = (before <= 3).all(axis=1)
    distinct = herald & (before[:, 0] != before[:, 1])
    n = int(distinct.sum())
    require(
        n > 0
        and np.array_equal(forward, before[:, ::-1])
        and np.array_equal(inverse, before),
        "Origin labels lost",
    )

    def cross_count(data):
        return int((data[distinct] == before[distinct, ::-1]).all(axis=1).sum())

    return dict(
        offered=len(before),
        colour_heralded=int(herald.sum()),
        distinct_colour_references=n,
        crossed_origin_agreements_on_distinct=dict(
            forward=cross_count(forward),
            withheld=cross_count(before),
            inverse=cross_count(inverse),
        ),
        home_origin_agreements_after_inverse=n,
    )


def readings(w, colour_swap):
    inst, calibration = compiled_instruments()
    permutation = np.argmax(colour_swap, axis=0)
    require(
        np.array_equal(colour_swap[:, permutation], np.eye(9)),
        "Exchange is not its own inverse",
    )
    odd = (np.eye(9) - colour_swap) / 2
    require(
        np.trace(odd) == 3 and np.array_equal(odd @ odd, odd),
        "Wrong rank of exchange-odd projector",
    )
    eye = np.eye(9)
    for sign in (-1, 1):
        word = (eye[1] + sign * eye[3]) / np.sqrt(2)
        require(
            np.allclose(colour_swap @ word, sign * word),
            "Calibration lost its exchange sector",
        )
    # The nine independent colour inputs arrive at the opposite addresses.
    # The controls above acquire a common phase, which cancels in a local probability.
    parity, low, joint = inst["independent"]
    inst["independent"] = (
        parity[permutation],
        low[permutation],
        joint[:, permutation, :],
    )
    records = {}
    for source in ("independent", "antisymmetric", "symmetric", "blank"):
        r = acquire_reader(
            f"native-encounter/{w['source']}/{w['peer']}/{source}",
            source,
            "five_code",
            "local_coincidence",
            inst,
            PROTOCOL,
            8,
        )
        if r["admitted"]:
            lo, hi = r["odd_99"]
            eps = calibration["conservative_odd_systematic_allowance"]
            r["odd_99_including_compilation"] = [max(0, lo - eps), min(1, hi + eps)]
        records[source] = r
    native = records["independent"]
    require(
        native["admission_99"][0] <= 9 / 25 <= native["admission_99"][1]
        and native["odd_99_including_compilation"][0]
        <= 1 / 3
        <= native["odd_99_including_compilation"][1],
        "Independent source prediction lies outside the registered interval",
    )
    require(
        records["antisymmetric"]["odd_99_including_compilation"][0] > 0.5
        and records["symmetric"]["odd_99_including_compilation"][1] < 0.5,
        "Controls failed to resolve the two sectors",
    )
    return calibration, records


def run(archive, ldc):
    manifest, archived, visits = select_encounters(archive, ldc)
    w = visits[0]
    table, matrix = exchange_table()
    calibration, observed = readings(w, matrix)
    return dict(
        schema="oph.ow12.native-retained-colour-encounters.v1",
        run=archived["run"],
        release=archived["release"],
        native_manifest_sha256=archived["native_manifest_sha256"],
        native_kernel_sha256=manifest["native_kernel_sha256"],
        electric_kernel_sha256=manifest["electric_kernel_sha256"],
        electric_archive_sha256=archived["original_electric_sha256"],
        protocol=PROTOCOL,
        window_start=archived["window_start"],
        window_size=archived["window_size"],
        retained_single_bookings=archived["retained_single_bookings"],
        archived_two_colour_encounters=len(visits),
        encounters=visits,
        replay_witness=w,
        incoming_single_pair_words_checked=len(table),
        incoming_two_colour_words_checked=len(matrix),
        exact_joint_colour_admission="9/25",
        exact_odd_given_joint_colour="1/3",
        exact_even_given_joint_colour="2/3",
        custody_control=custody(table, w),
        port_calibration=calibration,
        readings_after_exchange=observed,
        scope="Original sharp charges and reciprocal bookings select real encounters of two pre-existing, separately referenced singles. The colour counts and the held-reference custody control use fresh replicas of their native preparations. The original archive contains no two-stock colour-symmetry or distinct-reference click in mid-exchange. Equal charges leave the two electric pointers unchanged. These controls test this source and idle operation; the register of strict pair births is a different cohort.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=archive_reader.ARCHIVE)
    cli.add_argument(
        "--ldc", type=Path, default=archive_reader.RER.parent / "large-defect-collider"
    )
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    output = run(args.archive, args.ldc)
    data = (json.dumps(output, indent=2) + "\n").encode()
    if args.write:
        OUTPUT.write_bytes(data)
    else:
        require(
            data == OUTPUT.read_bytes(), "Actual readings differ from the saved result"
        )
    print(
        output["archived_two_colour_encounters"],
        "original encounters;",
        output["custody_control"],
    )
    for name, row in output["readings_after_exchange"].items():
        print(
            name,
            row["admitted"],
            row.get("equal_clicks"),
            row.get("odd_99_including_compilation"),
        )
    print(sha256(data).hexdigest())
