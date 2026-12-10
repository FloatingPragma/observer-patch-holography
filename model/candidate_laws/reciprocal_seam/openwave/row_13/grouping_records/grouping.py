"""Read an unlabelled, repeated colour-pair source from the clicks on both sides of a gateway."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from random import Random
import sys

from ....electric import swap_term
from ..tagged_composites import MANIFEST, PAIRS, chamber, pairings, require, singlet

HERE = Path(__file__).resolve().parent
TRANSFER = HERE.parent / "transfer-barrier.json"
CALIBRATION = HERE.parents[1] / "row_12/transported-colour-control.json"
MATCHINGS = tuple(pairings(tuple(range(6))))
SOURCES = [singlet(matching) for matching in MATCHINGS]
COLOUR_PORTS = sorted(p for pair in PAIRS for p in pair)
SEED = 2026121013


def compatible(word):
    """The two stations use only the six clicks, in a public address order."""
    if sorted(word) != [1, 1, 2, 2, 3, 3]:
        return 0
    return sum(1 << i for i, matching in enumerate(MATCHINGS) if all(word[a] != word[b] for a, b in matching))


def route_readings(arm, deposited):
    owners, seams, _ = chamber()
    inverse_ports = {12 + p: i for i, p in enumerate(COLOUR_PORTS)}
    schedule = deposited["tag_setup"] + deposited["delivery"] + deposited["tag_sort"]
    require(
        set(map(tuple, map(sorted, schedule))) <= set(tuple(sorted(s)) for s in seams),
        "A booking leaves the recorded chamber",
    )
    for stop, (a, b) in enumerate(schedule, 1):
        left, right = inverse_ports.pop(a, None), inverse_ports.pop(b, None)
        if left is not None:
            inverse_ports[b] = left
        if right is not None:
            inverse_ports[a] = right
        if sum(p >= 24 for p in inverse_ports) == 3:
            break
    else:
        raise ValueError("No split across the receiver gateway")
    slots = sorted(inverse_ports)
    require({p // 12 for p in slots} == {1, 2}, "Split requires two observers")
    weak = [11] if arm == "uud" else [4, 11]
    common_flux = None
    # Verify the full transfer including the electric word, even on colour columns outside the singlet.
    for colours in product((1, 2, 3), repeat=6):
        material = [0] * 36
        for port, value in zip(COLOUR_PORTS, colours, strict=True):
            material[12 + port] = value
        for port in weak:
            material[12 + port] = 5
        flux = Counter()
        for step in schedule[:stop]:
            a, b = sorted(step)
            term = swap_term(material[a], material[b], flux[a, b])
            require(term.amplitude == 1 and term.collar is None, "Colour transport changed coherence")
            material[a], material[b], flux[a, b] = term.left, term.right, term.flux
        require(all(material[p] == colours[inverse_ports[p]] for p in slots), "Wrong stock at detector")
        if common_flux is None:
            common_flux = flux
        require(common_flux == flux, "An unread electric record distinguishes the colour words")
    return {
        "stop_after_booked_exchanges": stop,
        "ordered_observer_and_port": [[owners[p // 12], p % 12] for p in slots],
        "source_index_at_each_reader": [inverse_ports[p] for p in slots],
        "basis_columns_checked": 729,
        "nonzero_outward_seam_changes_in_global_port_order": [
            [a, b, v] for (a, b), v in sorted(common_flux.items()) if v
        ],
    }


def step(previous, outcomes):
    counts = Counter()
    for before, branches in previous.items():
        for mask, copies in outcomes.items():
            counts[before & mask] += branches * copies
    return counts


def counters():
    full = (1 << len(MATCHINGS)) - 1
    laws = []
    for i, source in enumerate(SOURCES):
        require(all(abs(amp) == 1 for amp in source.values()), "Unequal Born weights")
        mask_counts = Counter(compatible(word) for word in source)
        require(all(mask & (1 << i) for mask in mask_counts), "Decoder eliminated its true pairing")
        require(
            all(
                {j for j, s in enumerate(SOURCES) if word in s}
                == {j for j in range(15) if compatible(word) & (1 << j)}
                for word in source
            ),
            "Combinatorial decoder differs from the wavefunction supports",
        )
        laws.append(mask_counts)
    curves = []
    for i, outcomes in enumerate(laws):
        counts, curve = {full: 1}, []
        for n in range(1, 61):
            counts = step(counts, outcomes)
            exact = Fraction(counts[1 << i], 48**n)
            curve.append(str(exact))
            if exact > Fraction(99, 100):
                break
        require(exact > Fraction(99, 100), "Decoder missed threshold")
        curves.append(curve)
    require(len(set(map(tuple, curves))) == 1, "A grouping has a different resolution")
    n = len(curves[0])
    varying = sum(laws, Counter())
    counts = {full: 1}
    for _ in range(n):
        counts = step(counts, varying)
    total = (15 * 48) ** n
    return curves[0], {
        "no_consistent_pairing": str(Fraction(counts[0], total)),
        "one_spurious_pairing": str(Fraction(sum(c for m, c in counts.items() if m.bit_count() == 1), total)),
    }


def simulate(routes, n):
    rng = Random(SEED)
    batches = []
    for arm, route in routes.items():
        order = route["source_index_at_each_reader"]
        for i, source in enumerate(SOURCES):
            source_words = sorted(source)
            truth = sum(
                1 << j
                for j, other in enumerate(SOURCES)
                if {tuple(word[k] for k in order) for word in source} == other.keys()
            )
            require(truth.bit_count() == 1, "Ambiguous source under port readdressing")
            counts = Counter(tuple(rng.choice(source_words)) for _ in range(n))
            mask = (1 << 15) - 1
            public = {}
            for word, copies in counts.items():
                observed = tuple(word[k] for k in order)
                mask &= compatible(observed)
                public["".join(map(str, observed))] = copies
            require(mask & truth, "Replica readout discarded the source")
            batches.append(
                {
                    "arm": arm,
                    "true_matching_at_reader_index": truth.bit_length() - 1,
                    "surviving_matching_indices": [j for j in range(15) if mask & (1 << j)],
                    "local_six_click_histogram": dict(sorted(public.items())),
                }
            )
    return batches


def report():
    release_digest = sha256(MANIFEST.read_bytes()).hexdigest()
    require(
        release_digest == "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
        "Different Level 202 release",
    )
    trials = json.loads(TRANSFER.read_text())["complete_native_transfers"]
    routes = {arm: route_readings(arm, trials[arm]) for arm in ("uud", "udd")}
    curve, redraw = counters()
    # Each column is a determinant of three exterior-square colour pairs: a common U has
    # overall factor det(U)^2. After full computational dephasing the Fourier words are uniform.
    for source in SOURCES:
        for old, new in product(range(1, 4), repeat=2):
            if old == new:
                continue
            changed = Counter()
            for word, amplitude in source.items():
                for port, value in enumerate(word):
                    if value == old:
                        changed[word[:port] + (new,) + word[port + 1 :]] += amplitude
            require(not any(changed.values()), "Common basis rotation changes the singlet")
    calibrated = json.loads(CALIBRATION.read_text())["port_calibration"]
    return {
        "release": "20261203-electric-seams-v1",
        "level202_r7904_manifest_sha256": release_digest,
        "transfer_sha256": sha256(TRANSFER.read_bytes()).hexdigest(),
        "routes": routes,
        "matching_order": MATCHINGS,
        "fixed_grouping_unique_probability_by_copy_count": curve,
        "first_length_above_99_percent": len(curve),
        "redrawn_each_copy_at_that_length": redraw,
        "blank_independent_uniform_common_basis_accepts_given_matching": "16/243",
        "held_fourier_probability_of_matching_support": {
            "coherent": "1",
            "fully_colour_dephased": "16/243",
            "compiled_max_single_code_operator_error": calibrated["maximum_single_code_operator_error"],
        },
        "shot_seed": SEED,
        "simulated_source_batches": simulate(routes, len(curve)),
    }


if __name__ == "__main__":
    output = json.dumps(report(), indent=2) + "\n"
    if "--verify" in sys.argv:
        require(output == (HERE / "grouping.json").read_text(), "Grouping receipt changed")
        print("Verified both gateway splits, all 15 groupings and the reserved basis prediction.")
    else:
        print(output, end="")
