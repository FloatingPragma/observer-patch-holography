"""Route the parity of one dressed weak pair to one sharp electric link."""

import json
from collections import defaultdict
from dataclasses import dataclass
from functools import cache
from hashlib import sha256
from pathlib import Path

import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP
from ....coupled.joint_structure import FIELD, I, chart_pair, turns
from ....coupled.native import HERE as COUPLED
from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ..phase_domain import APERTURE_SHA256, require


HERE = Path(__file__).resolve().parent
SITES = (1557806315, 1557806313, 1557806318, 1557806319)  # C, A, B, D


def witness():
    """Authenticate the three enrolled links and both records of the forming repair."""
    aperture_bytes = (HERE.parent / "phase-aperture.json").read_bytes()
    require(sha256(aperture_bytes).hexdigest() == APERTURE_SHA256, "Unexpected aperture")
    aperture = json.loads(aperture_bytes)
    manifest = HERE.parents[2] / "runs" / aperture["run"] / "manifest.json"
    require(sha256(manifest.read_bytes()).hexdigest() == aperture["manifest_sha256"],
            "Aperture and run manifest differ")
    gateways = {(a, b): rest for a, b, *rest in aperture["gateways"]}
    links = [gateways[tuple(sorted(pair))] for pair in zip(SITES, SITES[1:])]
    require(links == [[25, 1, 4, 0], [16, 24, 18, 0], [17, 9, 6, 0]],
            "Birth or witness links have different records")
    _, receipt_a, receipt_b, outward = links[1]
    birth_loads = [receipt_a & 3, receipt_b & 3]
    require(birth_loads == [0, 2] and birth_loads[::-1] == [(receipt_a >> 2) & 3, (receipt_b >> 2) & 3],
            "Forming owners disagree on the inputs to the strict repair")
    return {"owners_CABD": list(SITES), "archive_run": aperture["run"],
            "manifest_sha256": aperture["manifest_sha256"], "aperture_sha256": APERTURE_SHA256,
            "enrolled_ranks": [link[0] for link in links],
            "archived_forming_loads_A_B": birth_loads, "archived_forming_outward_A": outward}


def swap(word, edge):
    """Execute a registered full exchange and retain its oriented electric current."""
    stocks, fluxes = word
    term = swap_term(stocks[edge], stocks[edge + 1], fluxes[edge])
    require(term.amplitude == 1, "The booked exchange acquired an extra phase")
    return (stocks[:edge] + (term.left, term.right) + stocks[edge + 2:],
            fluxes[:edge] + (term.flux,) + fluxes[edge + 1:])


def residual(word):
    stocks, (ca, ab, bd) = word
    divergence = (ca, ab - ca, bd - ab, -bd)
    return tuple(d - CHARGE_THIRDS[stock] for d, stock in zip(divergence, stocks, strict=True))


@cache
def phase_reversal():
    """Compile the raw registered chart 112 on one weak stock with no terminal read."""
    chart_file = COUPLED / "gauge" / "atomic-rechart.json"
    entries = json.loads(chart_file.read_bytes())["port_maps_and_native_word_witnesses"]
    generators, opposite = turns()
    chart, _, _ = chart_pair(112, entries, generators, opposite)
    weak = [row[3:] for row in chart.to_list()[3:]]
    require(weak == [[I, FIELD.zero], [FIELD.zero, -I]],
            "Chart 112 differs from the registered charge-diagonal weak phase reversal")
    # Each A stock is weak; divide out the common +i on every four-site word.
    return sp.diag(1, -1, 1, 1)


def dressed_sector(left, right):
    """Reach every stock-and-flux word starting from an actual strict repair."""
    opening = ((WEAK_UP, left, right, WEAK_UP), (0, 0, 0))
    births = []
    for term in repair_terms(left, right):
        stocks = (WEAK_UP, term.left, term.right, WEAK_UP)
        births.append((term.collar, (stocks, (0, term.flux, 0)), term.amplitude))
    reached = {word for _, word, _ in births}
    queue = list(reached)
    while queue:
        word = queue.pop()
        for edge in range(3):
            other = swap(word, edge)
            if other not in reached:
                reached.add(other)
                queue.append(other)
    words = sorted(reached, key=lambda word: word[0].index(WEAK_DOWN))
    require([word[0].index(WEAK_DOWN) for word in words] == list(range(4)),
            "The tree does not have one dressed word per charge position")
    require(all(residual(word) == residual(opening) for word in words),
            "A repair or exchange changed a local Gauss residual")
    swaps = []
    for edge in range(3):
        s = sp.zeros(4)
        for i, word in enumerate(words):
            s[words.index(swap(word, edge)), i] = 1
        swaps.append(s)
    collars = defaultdict(lambda: sp.zeros(4, 1))
    for collar, word, amplitude in births:
        collars[collar][words.index(word)] += amplitude
    return words, swaps, collars


def exposure(swap_matrix, odd_phase):
    identity = sp.eye(swap_matrix.rows)
    return (identity + swap_matrix) / 2 + odd_phase * (identity - swap_matrix) / 2


def routing_word(swaps, left_phase, right_phase):
    ca, ab, bd = swaps
    split = exposure(bd, right_phase) * exposure(ca, left_phase)
    undo = exposure(ca, 1 / left_phase) * exposure(bd, 1 / right_phase)
    return sp.expand(ca * ab * ca * undo * ab * split)


@dataclass(frozen=True)
class ParityReading:
    """Both owners' flux in thirds of e and the unnormalised output after undo."""

    outward_thirds: tuple[int, int]
    probability: sp.Expr
    surviving: sp.MatrixBase


class ExchangeParityMeter:
    """One commissioned coherent half exposure, native exchanges and one sharp flux.

    Construct from the opening loads (DOUBLE, VACANT) or (VACANT, DOUBLE).
    Its four word indices are the locations C,A,B,D of the weak down stock.
    """

    def __init__(self, left, right):
        if (left, right) not in ((DOUBLE, VACANT), (VACANT, DOUBLE)):
            raise ValueError("A strict double–vacancy opening is required")
        self.words, self.swaps, self.collars = dressed_sector(left, right)
        self.route = routing_word(self.swaps, sp.I, sp.I)
        eye = sp.eye(4)
        require(self.route.H * self.route == eye, "The complete routing word is not unitary")
        self.encoding = eye[:, 1:3]
        source_swap = self.encoding.H * self.swaps[1] * self.encoding
        self.charges = [word[1][1] for word in self.words]
        ca, a, b, bd = self.charges
        require(ca == a and b == bd and a != b, "Middle link must distinguish only the two sides")
        self.branches = {}
        self.flux = {}
        for sign, value, parity in (("odd", b, -1), ("even", a, 1)):
            pointer = sp.diag(*(int(charge == value) for charge in self.charges))
            branch = sp.expand(self.route.H * pointer * self.route)
            expected = (sp.eye(2) + parity * source_swap) / 2
            require(branch * self.encoding == self.encoding * expected,
                    "The selective map must restore both reference stocks and the projected pair")
            self.branches[sign] = branch
            self.flux[sign] = (int(value), -int(value))

    def read(self, density):
        """Return odd and even outcomes, including zero-weight branches.

        A two-by-two density uses the A-down, B-down basis with references up.
        A four-by-four density uses the complete dressed-word basis. Subnormalised
        inputs propagate joint probabilities. Symbolic inputs may carry external
        assumptions (for example a unit-modulus phase in a Laurent polynomial).
        """
        density = sp.Matrix(density)
        if density.shape == (2, 2):
            density = self.encoding * density * self.encoding.H
        if density.shape != (4, 4):
            raise ValueError("Expected a 2×2 source-pair or 4×4 dressed-word density")
        if not density.free_symbols:
            if density.is_hermitian is not True or density.is_positive_semidefinite is not True:
                raise ValueError("Expected a Hermitian positive-semidefinite density")
            if sp.simplify(sp.trace(density) - 1).is_positive:
                raise ValueError("Density trace exceeds one")
        outcomes = {}
        for sign, branch in self.branches.items():
            surviving = sp.expand(branch * density * branch.H)
            outcomes[sign] = ParityReading(self.flux[sign], sp.expand(sp.trace(surviving)), surviving)
        return outcomes


def analyze(left, right):
    meter = ExchangeParityMeter(left, right)
    eye = sp.eye(4)
    ca, ab, bd = meter.swaps
    route, encoding, charges = meter.route, meter.encoding, meter.charges
    instruments, collars = meter.branches, meter.collars
    readings = {sign: list(flux) for sign, flux in meter.flux.items()}

    # Move the right-hand bond to the *same* physical half-exchange address.
    # On this tree the actual routed electric words must also be restored.
    move = ab * bd * ca * ab
    require(move.H * ca * move == bd, "Booked full swaps failed to relay the dressed bond")
    for sign in (sp.I, -sp.I):
        h = exposure(ca, sign)
        require(sp.expand(ca * h - h.H) == sp.zeros(4), "Full swap did not invert the half")
        transported = sp.expand(move.H * h * move)
        require(transported == exposure(bd, sign), "Single-address half transport failed")
        split = transported * h
        compiled = sp.expand(ca * ab * ca * (ca * h) * (move.H * ca * h * move) * ab * split)
        require(compiled == routing_word(meter.swaps, sign, sign), "Compiled arm differs from two-address arm")

    fine_outputs = {
        sign: [sp.expand(route.H * eye[:, i] * eye[:, i].H * route)
               for i, charge in enumerate(charges) if charge == flux[0]]
        for sign, flux in meter.flux.items()
    }
    odd, even = instruments["odd"], instruments["even"]
    born = sum((v * v.H for v in collars.values()), sp.zeros(4))
    require(len(collars) == 2 and sp.trace(born) == 1, "Invalid native collar sectors")
    require(all(odd * v == v for v in collars.values()), "A native collar has non-odd support")
    flip = phase_reversal()
    reversed_phase = flip * born * flip
    require(even * reversed_phase == reversed_phase, "Sign reversal failed")
    sharp = eye[:, 1] * eye[:, 1].H  # A charged, with flux and equal parity marginals
    split_law = {}
    for first, reading in meter.read(sharp).items():
        tag = reading.surviving
        require(sp.trace(tag) == sp.S.Half, "Sharp preparation must exercise both readings")
        projected = tag / sp.trace(tag)
        # Keep the two fine outcomes as genuinely separate records, then forget their signs.
        leaked = sum((k * sharp * k.H for k in fine_outputs[first]), sp.zeros(4))
        require(sp.trace(leaked) == sp.S.Half, "Fine pointer changed the first marginal")
        # After undo, a fine pointer can leave a spectator charged. Just replaying the
        # recorder can hide this damage. Read both restored source charges as a control.
        back_on_pair = encoding * encoding.H
        fine_return = sp.trace(back_on_pair * leaked) / sp.trace(leaked)
        require(fine_return == sp.S.Half and sp.trace(back_on_pair * projected) == 1,
                "Restored tagged-pair control fails to resolve a fine site record")
        outcomes = {}
        for intervention, after in (("quiet", projected), ("phase_reversal", flip * projected * flip),
                                    ("unread_A_charge", (projected + flip * projected * flip)/2)):
            second_odd = meter.read(after)["odd"].probability
            expected = {"quiet": int(first == "odd"), "phase_reversal": int(first == "even"),
                        "unread_A_charge": sp.S.Half}
            require(second_odd == expected[intervention], "Sequential prediction failed")
            outcomes[intervention] = str(second_odd)
        split_law[first] = {"first_probability": "1/2", "conditional_second_odd": outcomes,
                            "restored_pair_charge_if_fine_site_recorded": str(fine_return)}

    # A full exchange in place of *both* side half-exposures is a directly
    # registered control. Words stay sharp. Neither pure parity can be resolved.
    bypass = routing_word(meter.swaps, -sp.S.One, -sp.S.One)
    pointer_odd = sp.diag(*(int(x == charges[2]) for x in charges))
    full_prob = [sp.trace(pointer_odd * bypass * rho * bypass.H) for rho in (born, reversed_phase)]
    require(full_prob == [0, 0], "Full-booking control unexpectedly resolves parity")
    mismatched = routing_word(meter.swaps, sp.I, -sp.I)
    mismatch_prob = [sp.expand(sp.trace(pointer_odd * mismatched * rho * mismatched.H))
                     for rho in (born, reversed_phase)]
    require(mismatch_prob == [sp.S.Half, sp.S.Half],
            "Individually balanced splitters of opposite signs should erase parity contrast")

    # On any common odd-sector phase z = exp(i theta), conjugation sends z to
    # 1/z. Compare the full routed detector with the predicted calibration law.
    z = sp.Symbol("z", nonzero=True)
    common = routing_word(meter.swaps, z, z)
    adjoint = common.subs(z, 1/z).T
    expected = [-(z - 1/z)**2 / 4, 0]  # sin(theta)^2 and zero
    for density, prediction in zip((born, reversed_phase), expected, strict=True):
        require(sp.expand(sp.trace(pointer_odd * common * density * adjoint) - prediction) == 0,
                "The common-phase calibration law failed")
    return {"middle_outward_thirds_of_e_at_A_and_B": readings,
            "odd_probability_intact_reversed_unread": [str(meter.read(r)["odd"].probability) for r in
                (born, reversed_phase, (born + reversed_phase) / 2)],
            "conditional_branches_on_sharp_input": split_law,
            "full_exchange_control_odd_probability_intact_reversed": list(map(str, full_prob)),
            "opposite_split_sign_control_odd_probability_intact_reversed": list(map(str, mismatch_prob)),
            "full_swap_relay_of_one_physical_half_address": ["+i", "-i"],
            "common_odd_eigenphase_exp_i_theta": {"odd_on_intact": "sin(theta)^2", "odd_on_reversed": "0"}}


def replay():
    return {"source": witness(), "double_at_A": analyze(DOUBLE, VACANT),
            "double_at_B": analyze(VACANT, DOUBLE)}


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
