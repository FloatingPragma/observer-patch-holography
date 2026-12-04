"""Reconstruct source-induced energy gradients from local ring position readings."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
import json
from math import ceil, floor
from pathlib import Path

from tools.strict_json import loads
from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...receipts import matches
from ..rim_capacity.acquire import GUARD, KAPPA, MANIFESTS, SHARED, load


HERE = Path(__file__).resolve().parent
SURVEY = HERE.parent / "source_force" / "readings.json"
OUTPUT = HERE / "position-forces.json"
PAIRS = tuple((t, m) for t, m in permutations(range(7), 2)
              if CHARGE_THIRDS[t] == CHARGE_THIRDS[m])
REFERENCE = (0,) * 6
CONTROL = (2, -1, 0, 3, 0, -2)
PROBABILITY_UNIT = 10**14


def require(condition, message):
    if not condition:
        raise ValueError(message)


def geometry(archive):
    ring = archive["exterior_ring"]
    sources = archive["source_owners"]
    pairs = [tuple(edge) for edge in archive["source_bonds"]]
    circuit = [tuple(sorted((a, b))) for a, b in zip(ring, ring[1:] + ring[:1], strict=True)]
    sites = ring + sorted({a for pair in pairs for a in pair} - set(ring))
    edges = pairs + circuit
    require(len(set(ring)) == 6 and len(set(edges)) == 18
            and archive["manifests"] == MANIFESTS
            and [bond for bond in pairs if set(bond) & set(ring)] == [tuple(sorted((ring[0], GUARD)))],
            "The enrolled source-ring contact differs")
    links = [(sites.index(a), sites.index(b)) for a, b in edges]
    return sites, sources, edges, links


def source(sites, owners, edges, medium, guard):
    """Unmeasured coherent primary with both collar and current records."""
    stocks = [4]*len(sites)
    stocks[:6] = [medium]*6
    for a, value in zip(owners, (0, 6, 0, guard, 6, 4), strict=True):
        stocks[sites.index(a)] = value
    wave = {(tuple(stocks), (0,)*len(edges), ()): Q(1)}
    for a, b in SHARED:
        i, j = sites.index(a), sites.index(b)
        edge = edges.index(tuple(sorted((a, b))))
        orientation = 1 if a < b else -1
        out = Counter()
        for (word, field, record), amplitude in wave.items():
            for term in repair_terms(word[i], word[j], orientation*field[edge]):
                changed = list(word)
                changed[i], changed[j] = term.left, term.right
                flux = list(field)
                flux[edge] = orientation*term.flux
                marks = record if term.collar is None else (*record, term.collar)
                out[tuple(changed), tuple(flux), marks] += amplitude * Q(term.amplitude)
        wave = out
    require(sum(v*v for v in wave.values()) == 1, "Primary not normalized")
    return wave


def at_station(wave, station, tag):
    prepared = {}
    for (word, field, record), amp in wave.items():
        stock = list(word)
        stock[station] = tag
        prepared[tuple(stock), field, record] = amp
    return prepared


def read_site(key, tag, medium):
    ring = key[0][:6]
    if ring.count(tag) == 1 and ring.count(medium) == 5:
        return ring.index(tag)
    return 6


def action(wave, links, kappa, tag, medium, extra):
    """Apply the registered material bonds on sharp stocks and facing pointers."""
    out = Counter()
    for key, amp in wave.items():
        word, field, record = key
        site = read_site(key, tag, medium)
        energy = Q(extra[site] if site < 6 else 0)
        for k, (a, b) in enumerate(links):
            term = swap_term(word[a], word[b], field[k])
            energy += Q(1, 2) + kappa * (load(word[a]) - load(word[b]))**2
            changed, flux = list(word), list(field)
            changed[a], changed[b] = term.left, term.right
            flux[k] = term.flux
            out[tuple(changed), tuple(flux), record] -= amp / 2
        out[key] += energy*amp
    return {k: v for k, v in out.items() if v}


def ring_calibration(ring_links, tag, medium, kappa):
    """Isolate a ring, compute its six one-tag transfer matrix and energy gaps."""
    base = {((medium,)*6, (0,)*6, ()): Q(1)}
    states = [at_station(base, i, tag) for i in range(6)]
    for j in range(6):
        h = action(states[j], ring_links, kappa, tag, medium, REFERENCE)
        expected = {}
        for i in range(6):
            coefficient = 2*kappa*(load(tag)-load(medium))**2 + 1 if i == j else (
                Q(-1, 2) if (i-j) % 6 in (1, 5) else 0)
            if coefficient:
                expected[next(iter(states[i]))] = coefficient
        require(h == expected, "The free six-port ring calibration failed")


def phase_flip_second(ha, hb, a, b, tag, medium):
    """Seven inclusive probability accelerations, plus launch minus minus launch."""
    overlap = [Q(0)]*7
    for key, left in ha.items():
        if key in hb:
            overlap[read_site(key, tag, medium)] += left*hb[key]
    # P''=2<H psi,P H psi>-2 Re<H P psi,H psi>. P acts diagonally
    # on the initial one-tag preparations a and b. The full omitted
    # sector supplies the seventh outcome, including a lost tag.
    result = [4*x for x in overlap]
    for site in (a, b):
        result[site] -= 2*sum(overlap)
    require(sum(result) == 0, "A receiving outcome is missing")
    return result


def acquire(chart, tag, medium, kappa, extra):
    sites, owners, edges, links = chart
    ring_calibration(links[12:], tag, medium, kappa)
    energies, arms = [], []
    for guard in (4, 0):
        wave = source(sites, owners, edges, medium, guard)
        positions = [at_station(wave, i, tag) for i in range(6)]
        # All six edge experiments present the same incoherent
        # half-tag/half-medium marginal at the mouth.
        energy = Q(0)
        for i in (0, 1):
            launched = positions[i]
            applied = action(launched, links[:12], kappa, tag, medium, REFERENCE)
            energy += sum(v*applied.get(key, 0) for key, v in launched.items()) / 2
        energies.append(energy)
        h = [action(v, links, kappa, tag, medium, extra if guard == 0 else REFERENCE)
             for v in positions]
        panels = []
        for a in range(6):
            b = (a+1) % 6
            weight = 1 if 0 in (a, b) else Q(1, 2)
            panels.append([weight*x for x in phase_flip_second(h[a], h[b], a, b, tag, medium)])
        arms.append(panels)
    return energies, arms


def gradients(arms):
    result = []
    for a in range(6):
        b = (a+1) % 6
        ordinary, held = (panel[a] for panel in arms)
        changes = [h-o for h, o in zip(held, ordinary, strict=True)]
        require(changes[a] == -changes[b] and all(x == 0 for i, x in enumerate(changes)
                                                 if i not in (a, b)),
                "The full output disagrees with a diagonal position potential")
        weight = 1 if 0 in (a, b) else Q(1, 2)
        result.append(-changes[b]/weight)
    require(sum(result) == 0, "The six inferred energy differences have nonzero circulation")
    return result


def inverse(rows):
    """Recover a common spatial potential and the stock differences, per source load."""
    solutions = {}
    for t, m in PAIRS:
        if t > m:
            continue
        f, rev = rows[t,m], rows[m,t]
        require(f["energies"] == rev["energies"], "The two arms do not weigh the same source")
        symmetric = [(p+q)/2 for p, q in zip(f["gradient"], rev["gradient"], strict=True)]
        potential = [Q(0)]
        for delta in symmetric[:-1]:
            potential.append(potential[-1]+delta)
        contact = f["gradient"][-1] - symmetric[-1]
        require(all(f["gradient"][i] - symmetric[i] == contact*((i == 5)-(i == 0))
                    for i in range(6)), "The residual gradient extends outside the enrolled contact")
        solutions[f"{t},{m}"] = {"common_potential_relative_to_mouth": list(map(str, potential)),
                                  "tag_minus_medium_contact": str(contact)}
    require(Q(solutions["1,2"]["tag_minus_medium_contact"]) + Q(solutions["2,3"]["tag_minus_medium_contact"])
            == Q(solutions["1,3"]["tag_minus_medium_contact"]), "The held colour contrast failed closure")
    return solutions


def finite_releases(survey, exact):
    """Bracket the initial gradients using two finite releases of the neutral pair."""
    from . import material

    times = (Q(1, 1024), Q(1, 2048))
    result = {}
    records = {}
    for tag in (0, 4):
        readings_by_launch = []
        finite = [[Q(0)]*6 for _ in times]
        errors = [[Q(0)]*6 for _ in times]
        for guard, source_sign in ((4, -1), (0, 1)):
            wave, links = material.prepare(survey, tag, guard)
            for a in range(6):
                b = (a+1) % 6
                for phase in (1, -1):
                    launched = {}
                    for (vacancy, charged, pointer), amp in wave.items():
                        local = vacancy & 63
                        origin = (local if tag == 0 else 63 ^ local).bit_length()-1
                        rotated = ((local << a) | (local >> (6-a))) & 63
                        require(not charged & 63 and origin in (0,1), "Unexpected ring launch")
                        launched[(vacancy & ~63) | rotated, charged, pointer] = amp*(phase if origin else 1)
                    _, bank = material.powers(launched, links, KAPPA, 4)
                    bounds = []
                    for n, t in enumerate(times):
                        readings, uncertainty = material.finite_read(bank, tag, t)
                        lo = max(0, floor(PROBABILITY_UNIT*(readings[b]-uncertainty)))
                        hi = min(PROBABILITY_UNIT, ceil(PROBABILITY_UNIT*(readings[b]+uncertainty)))
                        bounds.append([lo, hi])
                        central = Q(lo+hi, 2*PROBABILITY_UNIT)
                        half_width = Q(hi-lo, 2*PROBABILITY_UNIT)
                        # The common localized half of a remote preparation
                        # cancels from the sign difference. Its mixing weight
                        # cancels with the division in the gradient decoder.
                        finite[n][a] -= 2*source_sign*phase*central/t**2
                        errors[n][a] += 2*half_width/t**2
                    readings_by_launch.append({"guard":guard, "start_edge":a, "phase":phase,
                                               "right_receiver_probability_bounds":bounds})
        # A projector's sixth derivative is bounded by the sixth power of
        # the spectral width on the occupied sector. All eighteen material
        # bonds are positive and have norm <= 8+1 on stocks {0,4,5}.
        fourth_removed_error = 4*(18*(KAPPA+1))**6*times[0]**4/864
        bands = []
        for a in range(6):
            estimate = (4*finite[1][a]-finite[0][a])/3
            width = (4*errors[1][a]+errors[0][a])/3 + fourth_removed_error
            lower = floor(10**6*(estimate-width))
            upper = ceil(10**6*(estimate+width))
            expected = exact[f"{tag},{4-tag}"]["gradient"][a]
            require(Q(lower,10**6) <= Q(expected) <= Q(upper,10**6)
                    and upper-lower < 10**6, "Finite shutters fail to resolve the known gradient")
            bands.append([lower, upper])
        result[f"{tag},{4-tag}"] = bands
        records[f"{tag},{4-tag}"] = readings_by_launch
    return {"booked_exposures": list(map(str, times)), "unit": "one millionth of the energy-gradient unit",
            "gradient_intervals_in_ring_order": result, "probability_denominator": PROBABILITY_UNIT,
            "coherent_launches": records}


def experiment():
    raw = SURVEY.read_bytes().replace(b"\r\n", b"\n")
    survey = loads(raw.decode("utf-8"))
    chart = geometry(survey)
    panels = {}
    for setting, kappa, extra in (("native", KAPPA, REFERENCE), ("changed_load_cost", 0, REFERENCE),
                                  ("common_diagonal_control", KAPPA, CONTROL)):
        rows = {}
        for tag, medium in PAIRS:
            energies, measured = acquire(chart, tag, medium, kappa, extra)
            rows[tag,medium] = {"energies": list(map(str, energies)), "gradient": gradients(measured),
                                "phase_reversed_probabilities_second_derivative":
                                    [[[str(p) for p in group] for group in arm] for arm in measured]}
        solutions = inverse(rows)
        for inferred in solutions.values():
            require(inferred["common_potential_relative_to_mouth"] == [str(x-extra[0]) for x in extra],
                    "Independent calibration field missed by the receivers")
        # Single-contact expectation difference on the independently prepared sharp stocks.
        def cost(g, s):
            return kappa*(load(g)-load(s))**2 + Q(int(g != s), 2)
        for t, m in PAIRS:
            if t < m:
                price = cost(0,t)-cost(4,t)-cost(0,m)+cost(4,m)
                require(Q(solutions[f"{t},{m}"]["tag_minus_medium_contact"]) == price,
                        "The joined charge-resolving release disagrees with the contact calculation")
        panels[setting] = {"kappa": kappa, "solutions": solutions, "records": {
            f"{t},{m}": row | {"gradient": list(map(str, row["gradient"]))}
            for (t,m), row in rows.items()}}
    return {"source_sha256_lf": sha256(raw).hexdigest(), "ring_in_detector_order": chart[0][:6],
            "ordered_equal_charge_encodings": len(PAIRS), "panels": panels,
            "finite_releases": finite_releases(survey, panels["native"]["records"])}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = experiment()
    if args.write:
        OUTPUT.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n")
    elif not matches(OUTPUT, result):
        raise ValueError("The deposited position force comparison differs")
    print("Verified the seven-outcome position readers for all ten equal-charge encodings.")
