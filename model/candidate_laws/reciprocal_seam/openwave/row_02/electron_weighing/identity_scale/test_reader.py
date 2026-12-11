import json
from collections import Counter
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).parent


def read(name):
    return json.loads((HERE / name).read_text(encoding="utf-8"))


def test_joint_cut_separates_the_lower_from_the_upper_and_the_precursor():
    native = read("../native.json")
    receipt = read("readings.json")
    assert receipt["manifest_sha256"] == native["manifest_sha256"]
    assert receipt["source_owners"] == native["birth"]["owners"]
    assert receipt["ring_owners"] == native["target_ring"]
    charge = native["charge_thirds"]
    load = native["load"]
    for stock, name in [(5, "minus_three_thirds"), (4, "zero_thirds")]:
        words = [[a, b] for a in range(7) for b in range(7)
                 if load[a] + load[b] == 1 and charge[a] + charge[b] == charge[stock]]
        assert words == receipt["one_load_pair_words"][name] == [[0, stock], [stock, 0]]
    for a, b in [(0, 6), (4, 5)]:
        assert (charge[a] + charge[b], load[a] + load[b]) == (-3, 2)


def test_complete_complex_pointer_including_which_end_control():
    receipt = read("readings.json")
    # Apply the two balanced quadrature bra vectors to the input amplitudes.
    # Split the marked inputs into orthogonal records before adding probabilities.
    for name in ("forward", "backward", "end_marked"):
        phase = -1j if name == "backward" else 1j
        wave = {-1: 4 * phase.conjugate(), 0: 7, 1: 4 * phase}
        expected = [[0, 0] for _ in range(10)]
        for n in range(-2, 2):
            left, right = wave.get(n, 0), wave.get(n + 1, 0)
            for index, sign in enumerate([1, -1]):
                reflected = -sign * 1j * right
                groups = [left, reflected] if name == "end_marked" else [left + reflected]
                expected[n % 10][index] += sum(round((v * v.conjugate()).real) for v in groups)
        assert expected == receipt["signed_bond_numerators"][name]
        denominator = receipt["probability_denominator"]
        assert sum(sum(pair) for pair in expected) == denominator
        mean = Fraction(sum(plus - minus for plus, minus in expected), denominator)
        assert mean == {"forward": Fraction(56, 81), "backward": Fraction(-56, 81),
                        "end_marked": 0}[name]


def test_winding_coordinate_and_swaps_from_observer_words():
    native = read("../native.json")
    companion = read("../companion.json")
    receipt = read("readings.json")
    ring = native["target_ring"]
    lo, hi = receipt["native_walk_displacements"]
    rim = [(a, ring[(j + 1) % len(ring)]) for j, a in enumerate(ring)]
    for home, stock, family in [(native["connector"]["home"], 5, "lower"),
                                (companion["route"]["home"], 4, "upper")]:
        thirds = native["charge_thirds"][stock]
        edges = {tuple(edge): Fraction(value) for edge, value in zip(native["edges"], home["field"], strict=True)}
        start = [edges[tuple(sorted(pair))] * (1 if pair[0] < pair[1] else -1) for pair in rim]
        words = {}
        for n in range(lo, hi + 1):
            turns, r = divmod(n, len(ring))
            word = tuple(base - thirds * (turns + int(j < r)) for j, base in enumerate(start))
            words[n] = (r, word)
            if n > lo:
                previous_holder, previous_word = words[n - 1]
                assert r == (previous_holder + 1) % len(ring)
                assert tuple(a - b for a, b in zip(word, previous_word, strict=True)) == tuple(
                    -thirds if j == previous_holder else 0 for j in range(len(ring)))
        # A fresh comparison has access to the holder and that holder's outgoing flux.
        joint = {(r, word[r]) for r, word in words.values()}
        assert len(joint) == len(set(words.values())) == receipt["distinct_holder_outgoing_flux"][family]
        if stock == 5:
            assert len(joint) == hi - lo + 1
        else:
            assert len(joint) == len(ring)


def test_coil_restores_every_stock_and_transports_only_the_docked_charge_difference():
    # Give each initial site a distinct formal charge and a distinct tracer.
    # Collect every directed transfer from Gauss' law, with no imported gate code.
    native = read("../native.json")
    coil = read("../coil.json")
    ring = coil["target"]
    sites = native["sites"]
    rim = list(zip(ring, ring[1:] + ring[:1], strict=True))

    def endpoint(path):
        steps = list(zip(path[:-1], path[1:], strict=True))
        return steps + steps[-2::-1] if len(steps) > 1 else steps

    dock = [step for path in coil["dock_paths"] for step in endpoint(path)]
    circuit = dock + [rim[0]] + endpoint(ring[1:] + ring[:1]) + dock[::-1]
    assert len(circuit) == coil["full_exchanges_per_pulse"]
    tracer = {site: site for site in sites}
    transfer = {tuple(edge): Counter() for edge in native["edges"]}
    for a, b in circuit:
        edge = tuple(sorted((a, b)))
        direction = 1 if a < b else -1
        transfer[edge][tracer[b]] += direction
        transfer[edge][tracer[a]] -= direction
        tracer[a], tracer[b] = tracer[b], tracer[a]
    assert tracer == {site: site for site in sites}
    for (a, b), coefficients in transfer.items():
        sign = int((a, b) in rim) - int((b, a) in rim)
        assert coefficients == Counter({coil["colour"]: -sign, coil["vacancy"]: sign})
    held = native["connector"]["home"]["stocks"]
    charges = native["charge_thirds"]
    assert charges[held[sites.index(coil["vacancy"])]] - charges[held[sites.index(coil["colour"])]] == -1


def test_six_owner_flight_has_the_tag_on_every_sharp_arrival():
    # This distinct replica has its own field and clock. Evaluate its cuts directly.
    flight = read("../free_scale/words.json")
    loads = read("../native.json")["load"]
    path = flight["path"]
    for sector in ("balanced", "wound"):
        family = flight[sector]
        for j, word in enumerate(family["words"]):
            stocks = dict(zip(flight["sites"], word["stocks"], strict=True))
            for site in path:
                outward = sum((int(a == site) - int(b == site))*Fraction(value)
                              for (a,b),value in zip(flight["edges"], word["field"], strict=True))
                assert (loads[stocks[site]], outward) == ((1, -3) if site == path[j] else (0, 0))
        for j, entry in enumerate(family["crossings"]):
            assert entry["forward"]["owners"] == path[j:j+2]
            assert entry["forward"]["amplitude_halves"] == entry["backward"]["amplitude_halves"] == 2
