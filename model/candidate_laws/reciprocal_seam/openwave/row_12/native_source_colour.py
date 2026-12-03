"""Follow both outputs of every booked strict formation in the established midpoint window."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...electric import CHARGE_THIRDS, repair_terms, swap_term
from ...particles.standard_model.quark_channels import ANGLE, sheet
from .archived_gate_comparison import EXPECTED_MANIFEST, RELEASE, RUN, check
from .blind_winding import ARCHIVE, Chart
from .unselected_colour_exchange import probability_interval, rng_for

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "native-source-colour.json"
CALIBRATION = "1ba02f4b02bb760589de9cc13a05df57871fdd1e15f6d1d861cc99e70350d681"
SHOTS_PER_BASIS = 16384
DETECTOR_SEED = 2026120361


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def port_bases():
    """Build the actual five-level commands from the previous frozen twelve-port recipes."""
    receipt = HERE / "transported-colour-control.json"
    check(sha(receipt) == CALIBRATION, "Colour calibration changed")
    calibration = json.loads(receipt.read_bytes())["port_calibration"]
    gates, _, _, _ = sheet()
    generators = (gates - gates.conj().transpose(0, 2, 1)) / (2j * np.sin(ANGLE))
    check(
        np.max(abs(generators[:, :3, 3:])) == 0,
        "Native pulses couple weak and colour codes",
    )
    steps = calibration["symmetric_product_steps"]
    z = np.arange(3)
    omega = np.exp(2j * np.pi / 3)
    targets = [np.eye(3)] + [
        omega ** ((k * z * z)[:, None] + np.outer(z, z)) / np.sqrt(3) for k in range(3)
    ]
    rotations = []
    errors = []
    for weights, target in zip(
        calibration["weights_by_local_basis"], targets, strict=True
    ):
        factors = [
            expm(1j * w * g / (2 * steps))
            for w, g in zip(weights, generators, strict=True)
        ]
        one = np.eye(5)
        for factor in factors + factors[::-1]:
            one = one @ factor
        rotation = np.linalg.matrix_power(one, steps)
        check(
            np.max(abs(rotation.conj().T @ rotation - np.eye(5))) < 5e-10,
            "Nonunitary port reader",
        )
        check(
            np.max(abs(rotation[:3, 3:])) == np.max(abs(rotation[3:, :3])) == 0,
            "Sector leakage",
        )
        relative = rotation[:3, :3] @ target
        phase = np.trace(relative) / abs(np.trace(relative))
        errors.append(float(np.linalg.norm(relative - phase * np.eye(3), 2)))
        rotations.append(rotation)
    systematic = 8 * max(errors)
    check(
        systematic < 0.00007 and np.max(abs(rotations[0] - np.eye(5))) < 1e-10,
        "Published detector calibration failed",
    )
    return rotations, round(float(np.ceil(systematic * 1e10)) / 1e10, 10)


def strict_image(stock_a, stock_h):
    """Trace distinct collar and flux records; keep the weak words and their signed amplitudes."""
    terms = repair_terms(stock_a, stock_h, 0)
    grouped = defaultdict(lambda: np.zeros((5, 5), complex))
    branches = []
    for term in terms:
        check(
            term.collar is not None and (term.left, term.right) in ((4, 5), (5, 4)),
            "Unexpected native birth",
        )
        grouped[(term.collar, term.flux)][term.left - 1, term.right - 1] += float(
            term.amplitude
        )
        branches.append(
            dict(
                moving=term.left,
                partner=term.right,
                collar=list(term.collar),
                outward_thirds=int(term.flux),
                amplitude=str(term.amplitude),
            )
        )
    check(
        len(terms) == 4 and sum(np.vdot(x, x).real for x in grouped.values()) == 1,
        "Unnormalized source",
    )
    return list(grouped.values()), branches


def detector(components, rotations, label, systematic, family):
    bins, equal, admitted, both_weak, mixed, opposite_z = [], 0, 0, 0, 0, 0
    rng = rng_for(label, DETECTOR_SEED)
    for basis, rotation in enumerate(rotations):
        p = sum(abs(rotation @ word @ rotation.T) ** 2 for word in components)
        check(np.isclose(p.sum(), 1, atol=1e-9), "Joint reader lost a label")
        # Two separately recorded local labels per offered trial; each row of the
        # histogram is the moving stock's result, each column its actual partner's.
        result = rng.multinomial(SHOTS_PER_BASIS, (p / p.sum()).ravel()).reshape(5, 5)
        bins.append(result.tolist())
        admitted += int(result[:3, :3].sum())
        equal += int(result[:3, :3].trace())
        both_weak += int(result[3:, 3:].sum())
        mixed += int(result[:3, 3:].sum() + result[3:, :3].sum())
        if basis == 0:
            opposite_z = int(result[3, 4] + result[4, 3])
    offered = len(rotations) * SHOTS_PER_BASIS
    check(admitted + both_weak + mixed == offered, "Incomplete sector accounting")
    interval = None
    if admitted:
        low, high = probability_interval(equal, admitted, family, 0.01, local=True)
        interval = [
            max(0, round(low - systematic, 8)),
            min(1, round(high + systematic, 8)),
        ]
    return dict(
        offered=offered,
        both_colour=admitted,
        both_weak=both_weak,
        one_colour=mixed,
        equal_colour=equal,
        conditional_colour_odd_99=interval,
        opposite_weak_z_in_computational_basis=opposite_z,
        local_joint_counts_by_basis=bins,
    )


def controls():
    rg, gr = np.zeros((5, 5)), np.zeros((5, 5))
    rg[0, 1], gr[1, 0] = 1, 1
    weak, mixed = np.zeros((5, 5)), np.zeros((5, 5))
    weak[3, 4], mixed[0, 3] = 1, 1
    return {
        "antisymmetric": [(rg - gr) / np.sqrt(2)],
        "symmetric": [(rg + gr) / np.sqrt(2)],
        "weak_calibration": [weak],
        "one_colour_calibration": [mixed],
    }


def inventory(archive):
    chart = Chart(archive, EXPECTED_MANIFEST)
    manifest = json.loads((archive / "manifest.json").read_bytes())
    check(
        manifest["run"] == RUN
        and manifest["release"] == RELEASE
        and manifest["journal_scope"] == "selected native observer certified prefix",
        "Wrong native run",
    )
    law = HERE.parents[1]
    for file, key in (
        ("coupled_run.cpp", "native_kernel_sha256"),
        ("electric_run.cpp", "electric_kernel_sha256"),
    ):
        check(sha(law / "coupled" / file) == manifest[key], "Changed native kernel")
    directory = archive / "material"
    summary = directory / "summary.json"
    check(
        sha(summary) == manifest["files"][RUN + "/material/summary.json"]["sha256"]
        and json.loads(summary.read_bytes())["all_core_dependencies_certified"],
        "Uncertified material core",
    )
    inputs = {}

    def mapped(name, dtype, width):
        description = manifest["files"][RUN + "/material/" + name]
        inputs[name] = description["sha256"]
        path = directory / name
        if name in chart.arrays:
            return chart.arrays[name]
        check(
            path.stat().st_size
            == description["bytes"]
            == manifest["owners"] * width * np.dtype(dtype).itemsize,
            "Native array shape differs",
        )
        return np.memmap(path, dtype=dtype, mode="r", shape=(manifest["owners"], width))

    rows = mapped("rows.u8", "u1", 48)
    mouths = mapped("ports.u8", "u1", 3)
    electric = mapped("electric.i8", "i1", 8)
    keys = mapped("keys.u64", "<u8", 1)[:, 0]
    for name in chart.arrays:
        inputs[name] = manifest["files"][RUN + "/material/" + name]["sha256"]
    geometry = directory / "geometry.json"
    check(
        sha(geometry) == manifest["files"][RUN + "/material/geometry.json"]["sha256"],
        "Geometry metadata changed",
    )
    base = int(json.loads(geometry.read_bytes())["address_base"])
    start = manifest["owners"] // 2
    window = range(start, start + 512)
    # Freeze the population from material dispositions only. No electric,
    # material-basis or local-colour outcome participates in enrollment.
    grants = [a for a in window if rows[a, 2] == 2 and rows[a, 22] == 1]
    cases = []
    for a in grants:
        s, gate = int(rows[a, 3]), int(rows[a, 23])
        h, hs = chart.follow(a, s)
        b, bs = chart.follow(a, gate)
        check(all(rows[v, 47] for v in {a, h, b}), "Incomplete native custody")
        check(
            keys[a] < keys[h] and int(rows[h, 3]) == hs and rows[h, 2] == 2,
            "Mismatched formed partner",
        )
        load_a, load_h = int(rows[a, 0]), int(rows[h, 0])
        check(
            {load_a, load_h} == {0, 2} and rows[a, 1] == rows[h, 1] == 1,
            "Wrong formed load",
        )
        check(
            int(rows[a, 4 + s]) == 16 + load_a + 4 * load_h
            and int(rows[h, 4 + hs]) == 16 + load_h + 4 * load_a,
            "Facing strict records differ",
        )
        stamps = [
            int.from_bytes(rows[v, 8 + 2 * j : 10 + 2 * j].tobytes(), "little")
            for v, j in ((a, s), (h, hs))
        ]
        check(stamps[0] > 0 and stamps[0] == stamps[1], "Formation versions disagree")
        check(
            tuple(map(int, rows[a, 25:29]))
            == tuple(
                map(
                    int,
                    (mouths[a, gate], mouths[b, bs], mouths[a, gate], mouths[b, bs]),
                )
            ),
            "Booked physical mouths disagree",
        )
        check(
            int(electric[a, 7]) == gate and int(electric[b, 7]) == bs,
            "Electric booking differs",
        )
        check(
            int(electric[a, s]) == -int(electric[h, hs]), "Sharp birth copies disagree"
        )
        oriented = list(map(int, (electric[a, gate], electric[a, 3], electric[a, 4])))
        facing = list(map(int, (electric[b, bs], electric[b, 3], electric[b, 4])))
        check(
            oriented == [-i for i in facing] and oriented[0] == oriented[2],
            "Booked inverse mismatch",
        )
        source_q, held_q, receiving_q = map(
            int, (electric[a, 6], electric[h, 6], electric[b, 6])
        )
        starting = [6 if x == 2 else 0 for x in (load_a, load_h)]
        _, branches = strict_image(*starting)
        selected = [
            (r["moving"], r["partner"])
            for r in branches
            if r["outward_thirds"] == int(electric[a, s])
        ]
        check(
            len(selected) == 2
            and len(set(selected)) == 1
            and [CHARGE_THIRDS[v] for v in selected[0]] == [source_q, held_q],
            "Birth flux and measured single-stock charges disagree",
        )
        check(
            oriented[1] - oriented[0] == receiving_q - source_q,
            "Measured outward transfer differs",
        )
        receiver_labels = [
            label
            for label, (charge, load) in enumerate(
                zip(CHARGE_THIRDS, (0, 1, 1, 1, 1, 1, 2), strict=True)
            )
            if charge == receiving_q and load == int(rows[b, 1])
        ]
        check(bool(receiver_labels), "No stock gives the receiver calibration")
        # Historical active/reference material outcomes are acquired AFTER the drive
        # and return on different copies from the idle sharp exchange experiment.
        raw, corrected = map(int, rows[a, 35:37])
        active_copy = int(rows[b, 37 + bs])
        held_copy = int(rows[h, 46])
        check(
            active_copy == 16 + 2 * (raw & 1) + (corrected & 1)
            and int(rows[h, 45]) == int(rows[a, 34]) // 4
            and held_copy == ((raw >> 1) & 1) + 2 * ((corrected >> 1) & 1),
            "Material terminal copies disagree",
        )
        # For the separate deposited idle full exchange the complete material labels
        # swap. At a formation-seam booking the partner arrives at a; otherwise stays at h.
        endpoints = [b, a if b == h else h]
        check(endpoints[0] != endpoints[1], "Read stations coincide")
        cases.append(
            dict(
                source=a,
                partner=h,
                receiver=b,
                reader_rows_moving_then_partner=endpoints,
                stock_transfer="formation_seam_exchange"
                if b == h
                else "third_home_exchange",
                starting_loads=[load_a, load_h],
                sharp_birth_word=list(selected[0]),
                sharp_birth_outward_thirds=int(electric[a, s]),
                settled_receiver_labels=receiver_labels,
                source_outward_thirds=oriented,
                receiver_outward_thirds=facing,
                birth_relative_version=stamps[0],
                booking_ports=[int(mouths[a, gate]), int(mouths[b, bs])],
                birth_ports=[int(mouths[a, s]), int(mouths[h, hs])],
                birth_slots=[s, hs],
                booking_slots=[gate, bs],
                observer_addresses={
                    str(v): str(base + int(keys[v])) for v in sorted({a, b, h})
                },
                historical_driven_material_readback=dict(
                    raw=raw,
                    corrected=corrected,
                    active_copy=active_copy,
                    held_copy=held_copy,
                    axes=int(rows[a, 34]),
                ),
            )
        )
    return manifest, inputs, start, cases


def transported_terms(case, moving, partner, before, sharp=False):
    """Propagate the two origin tags and check all possible background labels and the inverse."""
    shared = case["stock_transfer"] == "formation_seam_exchange"
    others = [partner] if shared else case["settled_receiver_labels"]
    predictions = set()
    for other in others:
        out = swap_term(moving, other, before)
        recovered = swap_term(out.left, out.right, out.flux)
        check(
            out.right == moving
            and recovered.left == moving
            and recovered.right == other
            and recovered.flux == before
            and out.amplitude == recovered.amplitude == 1,
            "Tracked stock or inverse lost",
        )
        partner_read = out.left if shared else partner
        check(partner_read == partner, "Wrong partner stock")
        if sharp:
            check(out.flux == case["source_outward_thirds"][1], "Archive swap differs")
        predictions.add((out.right, partner_read, out.flux))
    check(
        len(predictions) == 1,
        "Unresolved receiver label changes the registered readout",
    )
    return predictions.pop()


def propagated_birth(case, branches):
    """Group amplitudes by the *final* unread collar and link records, after the swap."""
    shared = case["stock_transfer"] == "formation_seam_exchange"
    collected = defaultdict(lambda: np.zeros((5, 5), complex))
    for branch in branches:
        birth = branch["outward_thirds"]
        before = birth if shared else case["source_outward_thirds"][0]
        moving, partner, after = transported_terms(
            case, branch["moving"], branch["partner"], before
        )
        links = (after,) if shared else (birth, after)
        key = (tuple(branch["collar"]), links)
        collected[key][moving - 1, partner - 1] += float(Fraction(branch["amplitude"]))
        branch["after_exchange_outward_thirds_on_birth_then_route"] = list(links)
    check(
        sum(np.vdot(word, word).real for word in collected.values()) == 1,
        "Birth and transfer lost weight",
    )
    return list(collected.values())


def propagated_preparation(case, components, sharp=False):
    """Carry a calibrated input on the same route, tracing its final electric pointer."""
    outputs = []
    for component in components:
        by_final_flux = defaultdict(lambda: np.zeros((5, 5), complex))
        for i, j in np.argwhere(abs(component) > 0):
            moving, partner, flux = transported_terms(
                case, int(i) + 1, int(j) + 1, case["source_outward_thirds"][0], sharp
            )
            by_final_flux[flux][moving - 1, partner - 1] += component[i, j]
        outputs.extend(by_final_flux.values())
    return outputs


def run(archive):
    manifest, inputs, start, cases = inventory(archive)
    rotations, systematic = port_bases()
    family = 6 * len(cases)
    totals = defaultdict(Counter)
    for case in cases:
        a = case["source"]
        initial = [0 if x == 0 else 6 for x in case["starting_loads"]]
        full, branches = strict_image(*initial)
        i, j = case["sharp_birth_word"]
        sharp = np.zeros((5, 5))
        sharp[i - 1, j - 1] = 1
        arms = {
            "native_all_birth_terms": full,
            "native_archived_sharp_word": [sharp],
            **controls(),
        }
        case["native_birth_branches"] = branches
        case["readings"] = {}
        for name, words in arms.items():
            if name == "native_all_birth_terms":
                ordered = propagated_birth(case, branches)
            else:
                ordered = propagated_preparation(
                    case, words, sharp=(name == "native_archived_sharp_word")
                )
            read = detector(ordered, rotations, f"{RUN}/{a}/{name}", systematic, family)
            case["readings"][name] = read
            for field in (
                "offered",
                "both_colour",
                "both_weak",
                "one_colour",
                "equal_colour",
                "opposite_weak_z_in_computational_basis",
            ):
                totals[name][field] += read[field]
        for name in (
            "native_all_birth_terms",
            "native_archived_sharp_word",
            "weak_calibration",
        ):
            r = case["readings"][name]
            check(
                r["both_weak"] == r["offered"]
                and r["opposite_weak_z_in_computational_basis"] == SHOTS_PER_BASIS
                and r["conditional_colour_odd_99"] is None,
                "Failed weak or admission control",
            )
        for name in ("antisymmetric", "symmetric"):
            r = case["readings"][name]
            check(r["both_colour"] == r["offered"], "Known colour pair refused")
        check(
            case["readings"]["antisymmetric"]["conditional_colour_odd_99"][0]
            > case["readings"]["symmetric"]["conditional_colour_odd_99"][1],
            "Colour control overlap",
        )
        mixed = case["readings"]["one_colour_calibration"]
        check(
            mixed["one_colour"] == mixed["offered"]
            and mixed["conditional_colour_odd_99"] is None,
            "Mixed pair admitted",
        )
    return dict(
        schema="oph.rs.native-source-colour.v1",
        release=RELEASE,
        run=RUN,
        native_manifest_sha256=EXPECTED_MANIFEST,
        native_kernel_sha256=manifest["native_kernel_sha256"],
        electric_kernel_sha256=manifest["electric_kernel_sha256"],
        native_input_sha256=inputs,
        port_calibration_sha256=CALIBRATION,
        window_start=start,
        window_size=512,
        enrollment="All granted strict-formed initiators in the previously registered midpoint window, before reading charge or colour. Both outputs are traced on the idle out-and-back experiment.",
        branch_counts=dict(Counter(c["stock_transfer"] for c in cases)),
        entered_bookings=len(cases),
        shot_count_per_basis_per_arm=SHOTS_PER_BASIS,
        detector_seed=DETECTOR_SEED,
        calibration_odd_allowance=systematic,
        simultaneous_conditional_intervals_family=family,
        reader_outcome_order=["red", "green", "blue", "weak_upper", "weak_lower"],
        totals={k: dict(v) for k, v in totals.items()},
        cases=cases,
        scope="Native strict formation and the booked idle full exchange supply the origin and custody. The five-level detectors are commissioned on matched copies at the forward leg; the historical terminal bits are separate drives followed by return. Both weak tags are admitted by the full detector, and joint colour parity is undefined when joint colour admission is zero. Prepared colour controls replace the emitted word before replaying the same swap. The scoped source comparison cannot determine the representation of unrelated retained colour stocks.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    modes = cli.add_mutually_exclusive_group(required=True)
    modes.add_argument("--write", action="store_true")
    modes.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    report = run(args.archive)
    content = json.dumps(report, indent=2) + "\n"
    if args.write:
        OUTPUT.write_text(content)
    else:
        check(content == OUTPUT.read_text(), "Stored readouts differ")
    print(report["branch_counts"])
    for arm, total in report["totals"].items():
        print(arm, total)
