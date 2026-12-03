"""Preselection exchange and independent colour readers on fresh Level 202 copies.

From the RER checkout run
    python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_12.unselected_colour_exchange --verify
Use --write for the initial acquisition. The ideal detector settings, trial budget and
comparisons were declared in unselected-colour-protocol.json before any counts.
"""

import argparse
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from math import exp, log, sqrt
from pathlib import Path

import numpy as np

from ...electric import CHARGE_THIRDS, repair_terms, swap_term
from .natural_single_colour import NATIVE_MANIFEST, RELEASE, RIM_RECEIPT, RUN

HERE = Path(__file__).resolve().parent
RER = HERE.parents[4]
OUT = HERE / "unselected-colour-exchange.json"
PROTO = HERE / "unselected-colour-protocol.json"
PROTO_SHA = "f50e98023485d6237cbe804422916b7f389a93f04adcbe60e25ebef3da28e289"
CHART_SHA = "5b2dd1d617b3b8d2d4d9a3ac8e63960f9452390faf55b7cd200ec60a483b3413"
READERS = ("swap_parity", "casimir_sector", "local_coincidence")
ARCHIVE = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations"
)


def check(test, message):
    if not test:
        raise ValueError(message)


def hash_bytes(b):
    return sha256(b).hexdigest()


def json_file(p):
    return json.loads(p.read_bytes())


def register(ldc, archive):
    registry_path = archive / RUN / "manifest.json"
    check(
        hash_bytes(registry_path.read_bytes()) == NATIVE_MANIFEST, "Registry mismatch"
    )
    registry = json_file(registry_path)
    check((registry["run"], registry["release"]) == (RUN, RELEASE), "Wrong cut")
    summary = archive / RUN / "material/electric-summary.json"
    check(
        hash_bytes(summary.read_bytes())
        == registry["files"][RUN + "/material/electric-summary.json"]["sha256"],
        "Sharp acquisition differs",
    )
    source = HERE.parents[1] / "coupled/electric_run.cpp"
    sharp = json_file(summary)
    check(
        hash_bytes(source.read_bytes()) == sharp["producer_sha256"],
        "Sharp generator mismatch",
    )
    check("maximally entangled singles" in sharp["stock_read"], "Changed input source")
    raw = (ldc / f"docs/LSS/data/excitations/{RUN}-rim-transfer.json").read_bytes()
    check(hash_bytes(raw) == RIM_RECEIPT, "Wrong tagged rim")
    rim = json.loads(raw)
    check(rim["native_manifest_sha256"] == NATIVE_MANIFEST, "Wrong rim manifest")
    w = rim["archive"]["witnesses"]["named_lower"]
    a, b = w["weak_near_far_rows"][1:]
    gate = w["internal_routes"][1]
    check(
        (w["component_id"], a, b, gate["row"], gate["peer"])
        == (79044077650042, 228, 248, 228, 248),
        "Tagged gate mismatch",
    )
    homes = {s["row"]: s for s in w["stations"]}
    for row in (a, b):
        check(
            homes[row]["payload"]
            == homes[row]["initial_load"]
            == homes[row]["settled_load"]
            == 1,
            "Tagged stock was not independently supplied",
        )
        check(
            homes[row]["initial_charge_thirds"]
            == homes[row]["settled_charge_thirds"]
            == 1,
            "Tagged charge changed",
        )
    return dict(
        component_id=w["component_id"],
        rows=[a, b],
        stations=[homes[r]["station"] for r in (a, b)],
        slots=[gate["slot"], gate["peer_slot"]],
        material_ports=[gate["material_port"], gate["peer_material_port"]],
        archive_electric_producer_sha256=sharp["producer_sha256"],
    )


def operators():
    # This interferometer compares a native full swap with its withheld arm.
    swap = np.zeros((9, 9))
    for a, b in product(range(3), repeat=2):
        sent = swap_term(a + 1, b + 1, 0)
        check(
            (sent.flux, sent.amplitude) == (0, 1), "Swap left an identifying electrode"
        )
        swap[3 * (sent.left - 1) + sent.right - 1, 3 * a + b] = float(sent.amplitude)
    odd_path = (np.eye(9) - swap) / 2
    # A separate meter sums the squares of the eight total SU(3) generators.
    generators = []
    for a, b in combinations(range(3), 2):
        e = np.zeros((3, 3))
        e[a, b] = 1
        generators.extend(((e + e.T) / 2, (e - e.T) / (2j)))
    generators.extend((np.diag([1, -1, 0]) / 2, np.diag([1, 1, -2]) / (2 * np.sqrt(3))))
    total = [np.kron(g, np.eye(3)) + np.kron(np.eye(3), g) for g in generators]
    eigenvalues, vectors = np.linalg.eigh(sum(g @ g for g in total))
    check(
        np.allclose(eigenvalues, [4 / 3] * 3 + [10 / 3] * 6),
        "Casimir sector multiplicities differ",
    )
    v = vectors[:, :3]
    low = v @ v.conj().T
    # Two local readers choose the same basis (one of four mutually unbiased bases).
    omega = np.exp(2j * np.pi / 3)
    z = np.arange(3)
    bases = [np.eye(3)] + [
        omega ** ((t * z * z)[:, None] + np.outer(z, z)) / np.sqrt(3) for t in range(3)
    ]
    local_rows = [np.kron(B.conj().T, B.conj().T) for B in bases]
    coincidence = sum(U[[0, 4, 8]].conj().T @ U[[0, 4, 8]] for U in local_rows) / 4
    check(
        np.allclose(odd_path, low)
        and np.allclose(odd_path, np.eye(9) - 2 * coincidence),
        "Independent detectors disagree",
    )
    for colour, peer, flux in product((1, 2, 3), range(len(CHARGE_THIRDS)), (-2, 0, 2)):
        for a, b in ((colour, peer), (peer, colour)):
            (term,) = repair_terms(a, b, flux)
            check(
                (term.left, term.right, term.flux, term.amplitude, term.collar)
                == (a, b, flux, 1, None),
                "Ordinary repair changed the colour",
            )
    return odd_path, low, local_rows


def instruments():
    odd, low, local_rows = operators()
    v = np.eye(9)
    preparations = {
        "independent": v,
        "antisymmetric": np.array([(v[1] - v[3]) / np.sqrt(2)]),
        "symmetric": np.array([(v[1] + v[3]) / np.sqrt(2)]),
        "same_product": v[[0]],
        "different_product": v[[1]],
    }
    instrument = {}
    for name, states in preparations.items():
        p_odd = np.sum(abs(states @ odd.T) ** 2, axis=1)
        p_low = np.einsum("ni,ij,nj->n", states.conj(), low, states).real
        joint = np.array([abs(states @ u.T) ** 2 for u in local_rows])
        check(np.allclose(joint.sum(axis=-1), 1), "Local readout missing outcomes")
        check(
            np.allclose(p_odd, p_low)
            and np.allclose(
                p_odd, 1 - 2 * joint[:, :, [0, 4, 8]].sum(axis=-1).mean(axis=0)
            ),
            "Detectors disagree on a calibration",
        )
        instrument[name] = (np.clip(p_odd, 0, 1), np.clip(p_low, 0, 1), joint)
    # The same probe misaligned by interchanging red/green at only one side fails on the odd control.
    mismatch = np.kron(np.eye(3), np.eye(3)[[1, 0, 2]])
    antisymmetric = preparations["antisymmetric"][0]
    check(
        abs(np.linalg.norm(odd @ mismatch @ antisymmetric)) < 1e-13
        and abs(np.linalg.norm(odd @ mismatch.T @ mismatch @ antisymmetric) - 1)
        < 1e-13,
        "Relative chart reversal failed",
    )
    return instrument


def rng_for(label, seed):
    return np.random.default_rng(
        int.from_bytes(sha256(f"{seed}/{label}".encode()).digest()[:16], "big")
    )


def probability_interval(success, n, family_size, alpha, local=False):
    eps = sqrt(log(2 * family_size / alpha) / (2 * n))
    p = success / n
    if local:
        lower, upper = 1 - 2 * (p + eps), 1 - 2 * (p - eps)
    else:
        lower, upper = p - eps, p + eps
    return [round(max(0, lower), 8), round(min(1, upper), 8)]


def acquire_reader(label, source, conditioning, reader, inst, protocol, family_size):
    n = protocol["shot_count_per_arm_per_reader"]
    rng = rng_for(label + "/" + reader, protocol["detector_seed"])
    if source == "blank":
        return dict(
            offered=n,
            refused=n,
            admitted=0,
            admission_99=probability_interval(
                0, n, family_size, protocol["family_error"]
            ),
        )
    if source == "independent":
        d = 5 if conditioning == "five_code" else 3
        labels = rng.integers(0, d, size=(n, 2))
        valid = labels[(labels < 3).all(axis=1)]
        terms = 3 * valid[:, 0] + valid[:, 1]
    else:
        terms = np.zeros(n, dtype=int)
    admitted = len(terms)
    check(admitted > 0, "No admitted copies")
    out = dict(
        offered=n,
        admitted=admitted,
        refused=n - admitted,
        admission_99=probability_interval(
            admitted, n, family_size, protocol["family_error"]
        ),
    )
    p_odd, p_low, joint = inst[source]
    if reader == "local_coincidence":
        basis = rng.integers(0, 4, size=admitted)
        # Draw from actual local label-pair probabilities, retaining both observer results.
        uniform = rng.random(admitted)
        cdf = np.cumsum(joint, axis=-1)
        cdf[:, :, -1] = 1
        outcomes = (uniform[:, None] >= cdf[basis, terms]).sum(axis=1)
        bins = np.bincount(9 * basis + outcomes, minlength=36).reshape(4, 9)
        clicks = int(bins[:, [0, 4, 8]].sum())
        out.update(local_home_peer_counts_by_basis=bins.tolist(), equal_clicks=clicks)
        estimate = 1 - 2 * clicks / admitted
    else:
        p = p_odd if reader == "swap_parity" else p_low
        clicks = int(np.count_nonzero(rng.random(admitted) < p[terms]))
        out["odd_or_low_clicks"] = clicks
        estimate = clicks / admitted
    out.update(
        odd_estimate=round(estimate, 8),
        odd_99=probability_interval(
            clicks,
            admitted,
            family_size,
            protocol["family_error"],
            reader == "local_coincidence",
        ),
    )
    return out


def blind_pairs(archive):
    """Join by native material enrollment before reading any electric or final colour outcome."""
    p = archive / RUN
    material = p / "material"
    chart = gzip.decompress(
        (HERE / "submission_preparation/source/compact-cells.json.gz").read_bytes()
    )
    check(hash_bytes(chart) == CHART_SHA, "Interior graph mismatch")
    edges = {tuple(sorted(e)) for e in json.loads(chart)["internal"]}
    check(
        len(edges) == 30 and all(sum(v in e for e in edges) == 5 for v in range(12)),
        "Malformed native port chart",
    )

    def array(name, dtype, width):
        return np.memmap(material / name, mode="r", dtype=dtype).reshape(-1, width)

    rows = array("rows.u8", "u1", 48)
    graph = array("neighbors.u32", "<u4", 3)
    back = array("reverse.u8", "u1", 3)
    core = array("core-mask.u8", "u1", 1)[:, 0]
    ports = array("ports.u8", "u1", 3)
    keys = array("keys.u64", "<u8", 1)[:, 0]
    start = len(rows) // 2
    apertures = []
    pairs = []
    for a in range(start, start + 512):
        if rows[a, 22] != 1:
            continue
        s = int(rows[a, 23])
        b = int(graph[a, s])
        t = int(back[a, s])
        check(int(graph[b, t]) == a and int(back[b, t]) == s, "Nonreciprocal booking")
        if not all(rows[v, 0] == rows[v, 1] == 1 for v in (a, b)):
            continue
        if not all(core[v] and all(core[int(q)] for q in graph[v]) for v in (a, b)):
            continue
        indexed = {}
        for v in (a, b):
            key = int(keys[v])

            def ballot(purpose, port):
                return sha256(f"ow12-blind-v1|{purpose}|{key}|{port}".encode()).digest()

            pivot = min(range(12), key=lambda port: ballot("pivot", port))
            adjacent = [
                site for site in range(12) if tuple(sorted((site, pivot))) in edges
            ]
            colours = sorted(adjacent, key=lambda port: ballot("colour", port))[:3]
            indexed[v] = (pivot, colours)
            for u, w in sorted(combinations(sorted(colours), 2)):
                if (u, w) in edges:
                    pairs.append(
                        dict(
                            booking_origin=a,
                            sites=[[v, u], [v, w]],
                            gate="within_owner",
                        )
                    )
        ua, ub = int(ports[a, s]), int(ports[b, t])
        if ua in indexed[a][1] and ub in indexed[b][1]:
            pairs.append(
                dict(
                    booking_origin=a,
                    sites=[[a, ua], [b, ub]],
                    gate="mutual_native_booking",
                )
            )
        qa = -3 if ua == indexed[a][0] else int(ua in indexed[a][1])
        qb = -3 if ub == indexed[b][0] else int(ub in indexed[b][1])
        apertures.append(
            dict(
                rows=[a, b],
                offset_keys=[int(keys[a]), int(keys[b])],
                mouths=[ua, ub],
                lower_ports=[indexed[a][0], indexed[b][0]],
                colour_ports=[sorted(indexed[a][1]), sorted(indexed[b][1])],
                expected_receiver_transfer_thirds=qa - qb,
            )
        )
    return apertures, pairs


def draw(protocol, ref, apertures, pairs):
    inst = instruments()
    arms = []
    for name in (
        "antisymmetric",
        "symmetric",
        "same_product",
        "different_product",
        "blank",
    ):
        arms.append((f"control_{name}", name, "precharged"))
    for stage in ("incoming", "after_native_primary"):
        arms.append(("tagged_" + stage, "independent", "five_code"))
    for i in range(len(pairs)):
        for stage in ("incoming", "after_native_primary"):
            arms.append((f"blind_{i}_{stage}", "independent", "precharged"))
    # Two families per reader/arm (admission and conditional readout) include blanks conservatively.
    family_size = 2 * len(arms) * len(READERS)
    records = {}
    for label, source, herald in arms:
        records[label] = {
            r: acquire_reader(label, source, herald, r, inst, protocol, family_size)
            for r in READERS
        }
    predictions = {
        "independent_charge_conditioned_colours": 1 / 3,
        "fully_antisymmetric_pair": 1.0,
        "fully_symmetric_pair": 0.0,
        "aligned_different_sharp_colours": 0.5,
    }
    scores = {}
    for k in ("tagged", "blind"):
        data = [v for name, v in records.items() if name.startswith(k + "_")]
        counts = {
            model: sum(
                all(
                    lo <= pred <= hi
                    for reader in READERS
                    for lo, hi in [entry[reader]["odd_99"]]
                )
                for entry in data
            )
            for model, pred in predictions.items()
        }
        levels = sorted(set(counts.values()), reverse=True)
        scores[k] = dict(
            stages=len(data),
            count_requiring_all_three_readers=counts,
            dense_rank={m: 1 + levels.index(n) for m, n in counts.items()},
            stages_crossing_separable_ceiling=sum(
                any(entry[r]["odd_99"][0] > 0.5 for r in READERS) for entry in data
            ),
        )
    budget = protocol["shot_count_per_arm_per_reader"]
    half_width = sqrt(log(2 * family_size / protocol["family_error"]) / (2 * budget))
    return dict(
        schema="oph.ow12.preselection-colour.v1",
        run=RUN,
        release=RELEASE,
        native_manifest_sha256=NATIVE_MANIFEST,
        protocol_sha256=PROTO_SHA,
        selection_matter_predictions_sha256="2fd3ac7d6e6b2e59bb1eb7dd7ad42e94bfb73a077bd3e941aed06d74231f4a4c",
        rim_receipt_sha256=RIM_RECEIPT,
        port_chart_sha256=CHART_SHA,
        tagged_reference=ref,
        blind_apertures=apertures,
        blind_colour_pairs=pairs,
        observers="Each enrolled pair contributes distinct material ports and both local outcomes on the basis comparison. The table entries are new simulated measurements on separate copies. The release supplies the tagged addresses, booking registrations and sharp charge readings.",
        preparation="The blind balanced motif supplies three independently referenced sharp colour singles at each participating owner, so its colour admission is already fixed. The tagged reference repeats two independent five-level data/reference pairs, retaining both +e/3 readings (ideal joint acceptance 9/25). Source references stay unread. Every enrolled colour factor has marginal I3/3. Histories labelled after_native_primary use its exact identity on every colour-factor/partner input and all matrix elements by linearity. The blank contains an occupied neutral upper stock and a colour single.",
        measurement="The comparison charts use the native common colour labels. The exchange ancilla compares a withheld and a full swap, with zero charge change on both branches. The low Casimir detector is the separately calculated spectral projector of the eight squared total generators. The third detector chooses a common local basis uniformly and each observer records one of its three levels. The four local coincidence tables encode ordered outcomes as 3*home+peer in indices 0 through 8. These ideal commissioned settings use the declared common chart; no historical exchange-symmetry outcome was acquired.",
        comparisons="Each source stage matches a point prediction only if all three simulated readers' simultaneous intervals include it. Repeated arms share the law and preparation. Scores have no probability calibration. A general separable input occupies [0,1/2] and shares its predictions with the independent source at 1/3.",
        offered_per_reader=protocol["shot_count_per_arm_per_reader"],
        family_error=protocol["family_error"],
        family_size=family_size,
        power_on_blind_parity_reader={
            "eligible_copies": protocol["shot_count_per_arm_per_reader"],
            "true_odd_probability_for_power_check": 0.52,
            "claim_threshold": 0.5,
            "simultaneous_interval_half_width": half_width,
            "one_sided_upper_bound_on_miss_probability": exp(
                -2 * budget * max(0, 0.02 - half_width) ** 2
            ),
        },
        equivalence="The native exchange projector, independent eight-generator Casimir sector and average of four local coincidence operators agree on all nine pair inputs and their coherences. A one-sided red-green chart interchange sends the odd positive control to zero; restoring the frame recovers one.",
        scores=scores,
        records=records,
    )


def audit(result):
    ideals = {
        "antisymmetric": 1,
        "symmetric": 0,
        "same_product": 0,
        "different_product": 0.5,
    }
    for name, p in ideals.items():
        for reader, entry in result["records"]["control_" + name].items():
            lo, hi = entry["odd_99"]
            check(lo <= p <= hi, f"Control {name}/{reader} misses its expectation")
            if reader != "local_coincidence" and p in (0, 1):
                check(
                    entry["odd_or_low_clicks"] == p * entry["admitted"],
                    "Wrong deterministic control count",
                )
    for entry in result["records"]["control_blank"].values():
        check(
            entry["admitted"] == 0 and entry["refused"] == entry["offered"],
            "Failed-charge blank yielded an outcome",
        )
    for label, data in result["records"].items():
        for reader, entry in data.items():
            check(
                entry["offered"] == entry["admitted"] + entry["refused"],
                "Outcome accounting mismatch",
            )
            p = (
                0
                if label == "control_blank"
                else 9 / 25
                if label.startswith("tagged_")
                else 1
            )
            lo, hi = entry["admission_99"]
            check(lo <= p <= hi, "Charge-acceptance control differs")
            if reader == "local_coincidence" and entry["admitted"]:
                counts = np.array(entry["local_home_peer_counts_by_basis"])
                check(
                    counts.shape == (4, 9) and int(counts.sum()) == entry["admitted"],
                    "Local voter counts inconsistent",
                )
                check(
                    int(counts[:, [0, 4, 8]].sum()) == entry["equal_clicks"],
                    "Joint agreements inconsistent",
                )
    # Never enforce a negative experimental finding in this audit.
    return True


def run(ldc, archive):
    check(hash_bytes(PROTO.read_bytes()) == PROTO_SHA, "Prospective design changed")
    ref = register(ldc, archive)
    panels, pairs = blind_pairs(archive)
    result = draw(json_file(PROTO), ref, panels, pairs)
    audit(result)
    # The reader audit must catch a single altered positive calibration click.
    test = result["records"]["control_antisymmetric"]["swap_parity"]
    before = test["odd_or_low_clicks"]
    try:
        test["odd_or_low_clicks"] -= 1
        try:
            audit(result)
        except ValueError:
            pass
        else:
            raise ValueError("An altered positive control was silently accepted")
    finally:
        test["odd_or_low_clicks"] = before
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    cli.add_argument("--ldc", type=Path, default=RER.parent / "large-defect-collider")
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = run(args.ldc, args.archive)
    if args.write:
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        check(json_file(OUT) == result, "Stored colour-exchange acquisition differs")
    print(
        "bookings",
        len(result["blind_apertures"]),
        "eligible pairs",
        len(result["blind_colour_pairs"]),
    )
    print(json.dumps(result["scores"], indent=2))
