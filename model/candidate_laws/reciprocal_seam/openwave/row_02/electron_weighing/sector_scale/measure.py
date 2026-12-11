"""Read a signed hop energy of the rank-49 lower with one or two active negative stocks."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, factorial, floor, log, sqrt
from pathlib import Path

import numpy as np
import sympy as sp

from .....electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ....row_04.local_visibility import aperture, camera_records, compensated_input
from ....row_04.phase_domain import APERTURE_SHA256
from ....row_07.filled_junction.measure import fixture, relative_flux, swap


HERE = Path(__file__).parent
RELEASE = HERE.parents[2] / "row_04" / "released-phase.json"
DRESSING_SHA256 = "1f91014c99e519a78909d19615e88222c003867ac5dbacd30b8c8c380db70b2f"
SOURCES = ((1557806150, 1557806151), (1557806872, 1557806875))
ROUTE = (
    1557806872, 1557806896, 1557806852, 1557806855,
    1557806853, 1557806861, 1557806858, 1557806859,
)
OWNERS = (1557806857, 1557806150, 1557806859, 1557806862)
VACANT, UPPER, LOWER, DOUBLE = 0, 4, 5, 6
TIME = sp.Rational(1, 16)
SHOTS = 1 << 23
SEED = 493602
ORDER = 12


def prepare(chart, spectator):
    """Keep the original fractional gradient. Add an independent compensated double."""
    data = RELEASE.read_bytes().replace(b"\r\n", b"\n")
    if sha256(data).hexdigest() != DRESSING_SHA256:
        raise ValueError("Rank-49 source dressing differs from its Collider receipt")
    dressing = json.loads(data)
    if spectator not in (UPPER, LOWER):
        raise ValueError("Unregistered spectator herald")
    hub, target, neighbor, other = OWNERS
    assert chart.neighbors[hub] == {target, neighbor, other}
    protected = set(OWNERS + ROUTE + SOURCES[0] + SOURCES[1])
    protected.update(dressing["initial_colour_references"])
    stocks, flux, references = compensated_input(chart, SOURCES[1][1], protected)
    stocks[SOURCES[0][1]] = DOUBLE
    for owner in dressing["initial_colour_references"]:
        stocks[owner] = 1
    for seam, current in zip(dressing["edges"], dressing["initial_gradient"], strict=True):
        flux[tuple(seam)] += Fraction(current)
    field = ElectricField(chart.edges, flux, faces=chart.faces)

    def check_gauss():
        div = field.divergence()
        assert all(div.get(owner, 0) == CHARGE_THIRDS[stock] for owner, stock in stocks.items())

    check_gauss()
    births = []
    birth_field_work = []
    for seam, rank, port in zip(SOURCES, (49, 36), (LOWER, spectator), strict=True):
        a, b = seam
        assert chart.gateways[seam] == (rank, 24, 18, -3)
        assert (stocks[a], stocks[b]) == (VACANT, DOUBLE)
        before = field.read(a, b)
        sharp = [t for t in repair_terms(VACANT, DOUBLE, before) if t.left == port]
        assert len({(t.right, t.flux) for t in sharp}) == 1
        assert sum(abs(t.amplitude) ** 2 for t in sharp) == sp.Rational(1, 2)
        term = sharp[0]
        field.apply_term(a, b, term)
        stocks[a], stocks[b] = term.left, term.right
        births.append([rank, port, term.right, str(term.flux - before)])
        birth_field_work.append(str((term.flux**2 - before**2) / 18))
    for a, b in zip(ROUTE, ROUTE[1:]):
        assert b in chart.neighbors[a] and (stocks[a], stocks[b]) == (spectator, VACANT)
        term = swap_term(stocks[a], stocks[b], field.read(a, b))
        field.apply_term(a, b, term)
        stocks[a], stocks[b] = term.left, term.right
    assert stocks[hub] == stocks[other] == VACANT
    stocks[hub] = stocks[other] = UPPER  # neutral fill supplied to the replica
    check_gauss()
    start = tuple(stocks[x] for x in OWNERS)
    assert start == (UPPER, LOWER, spectator, UPPER)
    fields = tuple(field.read(hub, leaf) for leaf in OWNERS[1:])
    return start, fields, references, births, birth_field_work


def setting(chart, spectator, contact_control=False):
    start, fields, references, births, birth_field_work = prepare(chart, spectator)
    words, h = fixture(start, fields)
    if contact_control:
        # Restore the missing diagonal energy for each neighboring pair of lowers.
        for i, word in enumerate(words):
            if word[0] == LOWER:
                h[i, i] += word[1:].count(LOWER)
    after = swap(start, 0, 1)
    a, b = words.index(start), words.index(after)
    delta = h[b, b] - h[a, a]
    moved = relative_flux(after, start, fields)
    electric = (sum(x*x for x in moved) - sum(x*x for x in fields)) / 18
    info = {
        "births_rank_left_right_current": births,
        "birth_electric_work_in_guide_units": birth_field_work,
        "additional_colour_references": references,
        "hub_flux_thirds_before": list(map(str, fields)),
        "hub_flux_thirds_after": list(map(str, moved)),
        "hop_energy": str(delta),
        "electric_part": str(electric),
        "contact_part": str(delta - electric),
    }
    return h, a, b, info


def read_pointer(h, a, b, rng, *, clock=False):
    """Return all three outcomes of a signed terminal measurement, including leakage."""
    n = h.rows
    rho = sp.zeros(n)
    if clock:
        rho[a, a] = 1
    else:
        rho[a, a] = rho[a, b] = rho[b, a] = rho[b, b] = sp.Rational(1, 2)
    y = sp.zeros(n)
    y[a, b] = -sp.I if clock else sp.I
    y[b, a] = -y[a, b]
    # Gershgorin encloses the spectral diameter. The centered commutator has norm <= W.
    radii = [sum(abs(h[i, j]) for j in range(n) if i != j) for i in range(n)]
    lower = min(h[i, i] - radii[i] for i in range(n))
    upper = max(h[i, i] + radii[i] for i in range(n))
    width = upper - lower
    error = (width * TIME) ** (ORDER + 1) / factorial(ORDER + 1)
    powers = rho
    approx = rho
    for k in range(1, ORDER + 1):
        powers = ((-sp.I * TIME / k) * (h * powers - powers * h)).expand()
        approx = approx + powers
    mean = sp.trace(approx * y)
    occupied = sp.trace(approx * y * y)
    plus, minus = (occupied + mean) / 2, (occupied - mean) / 2
    # The trace-norm Taylor remainder bounds each projector probability. Certify the
    # decimal used by the finite-copy sampler, including phases in the leaked sector.
    def rounded(p):
        scale = 10**12
        k = int(sp.floor(p * scale + sp.Rational(1, 2)))
        assert abs(p - sp.Rational(k, scale)) + error < sp.Rational(1, 2 * scale)
        return k / scale

    p, m = rounded(plus), rounded(minus)
    leak = 1 - p - m
    counts = rng.multinomial(SHOTS, [p, m, max(0, leak)])
    observed = int(counts[0] - counts[1]) / SHOTS
    # Hoeffding for [-1,1] across FOUR banks. Sampling rounded probabilities
    # perturbs the signed mean by at most 1e-12.
    radius = sqrt(2 * log(800) / SHOTS) + 1e-12
    # Real symmetric H and real rho make the signed Y reading odd in time.
    slope_error = float(width**3 * TIME**2 / 6) + radius / float(TIME)
    slope = observed / float(TIME)
    bounds = [
        floor((slope - slope_error) * 100000) / 100000,
        ceil((slope + slope_error) * 100000) / 100000,
    ]
    return {
        "born_plus_minus": [p, m],
        "counts_plus_minus_other": list(map(int, counts)),
        "spectral_width_bound": str(width),
        "slope_interval": bounds,
    }


def ratio_bounds(numerator, denominator):
    assert denominator[0] > 0
    vals = [p / q for p in numerator for q in denominator]
    return [floor(1000 * min(vals)) / 1000, ceil(1000 * max(vals)) / 1000]


def chemical_reference(panels):
    """Grant an ideal birth-work reader and a weak splitting. Test the residual freedom."""
    stocks = (VACANT, UPPER, LOWER, DOUBLE)

    def incidence(before, after):
        return [after.count(s) - before.count(s) for s in stocks]

    # Columns are four intrinsic energies and the coefficient of a sharp unlike
    # contact, normalized so an unlike seam contributes half that coefficient.
    rows = {
        "vacancy_origin_granted": [1, 0, 0, 0, 0],
        "lower_minus_upper_granted": [0, -1, 1, 0, 0],
    }
    for label in ("one_lower", "two_lowers"):
        panel = panels[label]
        for rank, left, right, _ in panel["births_rank_left_right_current"]:
            rows[f"{label}_rank_{rank}_birth"] = incidence((VACANT, DOUBLE), (left, right)) + [0]
        spectator = panel["births_rank_left_right_current"][1][1]
        rows[f"{label}_staging"] = incidence((spectator, VACANT), (VACANT, spectator)) + [0]
        start = (UPPER, LOWER, spectator, UPPER)
        end = swap(start, 0, 1)
        contacts_changed = sum((end[0] != end[k]) - (start[0] != start[k]) for k in (1, 2, 3))
        coefficient = Fraction(contacts_changed, 2)
        observed = Fraction(panel["hop_energy"]) - Fraction(panel["electric_part"])
        assert observed == coefficient
        rows[f"{label}_hop"] = incidence(start, end) + [int(coefficient)]
    # This two-word reference fixes an exchange gap of one. Both endpoints together
    # contain one upper before and after the coherent exchange.
    rows["neutral_dimer_gap"] = incidence((UPPER, VACANT), (VACANT, UPPER)) + [1]
    matrix = sp.Matrix(list(rows.values()))
    null = matrix.nullspace()
    assert null == [sp.Matrix([0, sp.Rational(1, 2), sp.Rational(1, 2), 1, 0])]
    witness = 2 * null[0]
    extended_rank = matrix.col_join(sp.Matrix([[0, 1, 0, 0, 0]])).rank()
    assert extended_rank == 5
    return {
        "columns": ["vacancy", "upper", "lower", "double", "exchange_gap"],
        "constraints": rows,
        "rank_with_grants": matrix.rank(),
        "undetected_shift": list(map(int, witness)),
        "rank_if_absolute_upper_is_also_granted": extended_rank,
    }


def readings():
    chart = aperture()
    camera = camera_records()
    rng = np.random.default_rng(SEED)
    # A neutral-upper/vacancy dressed SWAP moves no charge on this same gateway.
    assert swap_term(UPPER, VACANT, 0).flux == 0
    neutral = sp.Matrix([[1, -1], [-1, 1]]) / 2
    clock = read_pointer(neutral, 0, 1, rng, clock=True)
    panels = {}
    for label, spectator, changed in (
        ("one_lower", UPPER, False),
        ("two_lowers", LOWER, False),
        ("two_lowers_contact_control", LOWER, True),
    ):
        h, a, b, info = setting(chart, spectator, changed)
        pointer = read_pointer(h, a, b, rng)
        panels[label] = info | pointer
    one = panels["one_lower"]["slope_interval"]
    two = panels["two_lowers"]["slope_interval"]
    shifted = ratio_bounds((two[0] - one[1], two[1] - one[0]), clock["slope_interval"])
    return {
        "run": camera["run"],
        "manifest_sha256": camera["manifest_sha256"],
        "camera_sha256": APERTURE_SHA256,
        "rank49_dressing_sha256": DRESSING_SHA256,
        "owners_hub_target_spectator_other": list(OWNERS),
        "sources": list(map(list, SOURCES)),
        "spectator_route": list(ROUTE),
        "common_exposure": str(TIME),
        "trials_per_conditional_bank": SHOTS,
        "seed": SEED,
        "neutral_clock": clock,
        "panels": panels,
        "spectator_hop_shift_per_neutral_gap_99pct": shifted,
        "chemical_reference": chemical_reference(panels),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = cli.parse_args()
    text = json.dumps(readings(), indent=2) + "\n"
    receipt = HERE / "readings.json"
    if args.verify:
        if receipt.read_text() != text:
            raise SystemExit("Sector-scale receipt differs")
    elif args.write:
        receipt.write_text(text, encoding="utf-8")
    else:
        print(text, end="")
