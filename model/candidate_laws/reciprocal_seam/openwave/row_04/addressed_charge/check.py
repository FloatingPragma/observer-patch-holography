"""The charge reading at an address follows from the flux readings of its seams.

Exhaustive finite check on the registered electric comparisons of Reciprocal Seam (electric.py). The two owners
of a seam compare their loads and the oriented flux of the seam. The check establishes, on all 49 ordered stock
pairs and three incoming flux words:

  continuity     every term of the completed service and of the booked full exchange changes the flux reading
                 of the seam by exactly the charge that enters the first owner, with the opposite sign at the
                 second owner;
  quiet service  on the 47 inputs without a strict descent the completed service returns one term with the
                 compared record (both loads, the flux) and both stocks unchanged;
  alternatives   among all rewrites of a quiet input that keep both loads and the total charge, a rewrite keeps
                 the compared flux reading exactly when it keeps both charge readings;
  the single     with the compared record unchanged, a stock that reads load one and charge minus three thirds
                 is returned as the same stock line, whatever the peer;
  silent swap    an exchange of unequal charges that leaves the flux unwritten changes the outward flux sum
                 less the charge at both owners.

Standard library only, apart from the registered comparison it reads.
"""

import argparse
import json
from itertools import product
from pathlib import Path

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms, swap_term


HERE = Path(__file__).resolve().parent
OUTPUT = HERE / 'result.json'
LOADS = (0, 1, 1, 1, 1, 1, 2)
STOCKS = tuple(range(len(LOADS)))
FLUXES = (-3, 0, 3)
CHARGED = 5
STRICT = {(0, 6), (6, 0)}


def require(value, message):
    if not value:
        raise ValueError(message)


def reading(stock):
    return LOADS[stock], CHARGE_THIRDS[stock]


def continuity():
    """Flux change equals the charge entering the first owner, in every registered term."""
    terms = 0
    for left, right, flux in product(STOCKS, STOCKS, FLUXES):
        for term in (*repair_terms(left, right, flux), swap_term(left, right, flux)):
            entering = CHARGE_THIRDS[term.left] - CHARGE_THIRDS[left]
            require(term.flux - flux == entering, 'Flux change differs from the charge entering the first owner')
            require(flux - term.flux == CHARGE_THIRDS[term.right] - CHARGE_THIRDS[right],
                    'Flux change differs from the charge entering the second owner')
            terms += 1
    return terms


def quiet_service():
    """The completed service on every input without a strict descent."""
    quiet = 0
    for left, right, flux in product(STOCKS, STOCKS, FLUXES):
        terms = repair_terms(left, right, flux)
        if (left, right) in STRICT:
            require(len(terms) == 4 and all((LOADS[t.left], LOADS[t.right]) == (1, 1) for t in terms),
                    'A strict write must return two load-one stocks')
            continue
        require(len(terms) == 1 and terms[0].amplitude == 1, 'A quiet service has one term of amplitude one')
        term = terms[0]
        require((term.left, term.right, term.flux) == (left, right, flux), 'A quiet service changed a record')
        quiet += 1
    return quiet // len(FLUXES)


def alternatives():
    """Rewrites of a quiet input that keep both loads and the total charge."""
    keeps_flux = changes_flux = 0
    single_rewrites = 0
    for left, right in product(STOCKS, STOCKS):
        if (left, right) in STRICT:
            continue
        for new_left, new_right in product(STOCKS, STOCKS):
            if (LOADS[new_left], LOADS[new_right]) != (LOADS[left], LOADS[right]):
                continue
            if CHARGE_THIRDS[new_left] + CHARGE_THIRDS[new_right] != CHARGE_THIRDS[left] + CHARGE_THIRDS[right]:
                continue
            flux_change = CHARGE_THIRDS[new_left] - CHARGE_THIRDS[left]
            same_charges = (CHARGE_THIRDS[new_left], CHARGE_THIRDS[new_right]) == (
                CHARGE_THIRDS[left], CHARGE_THIRDS[right])
            require((flux_change == 0) == same_charges, 'Flux and charge readings must change together')
            if flux_change:
                changes_flux += 1
                continue
            keeps_flux += 1
            if CHARGED in (left, right):
                # With the compared record unchanged, the charged single keeps its stock line.
                require(new_left == CHARGED if left == CHARGED else True, 'The charged single changed its line')
                require(new_right == CHARGED if right == CHARGED else True, 'The charged single changed its line')
                single_rewrites += 1
    return keeps_flux, changes_flux, single_rewrites


def exchanges():
    """Full exchanges of a quiet input that change a load or charge reading at an address."""
    changed = [(left, right) for left, right in product(STOCKS, STOCKS)
               if (left, right) not in STRICT and reading(left) != reading(right)]
    by_load = [pair for pair in changed if LOADS[pair[0]] != LOADS[pair[1]]]
    by_charge = [pair for pair in changed if LOADS[pair[0]] == LOADS[pair[1]]]
    for left, right in by_charge:
        booked = swap_term(left, right, 0)
        require(booked.flux == CHARGE_THIRDS[right] - CHARGE_THIRDS[left] != 0,
                'A booked exchange of unequal charges must change the flux reading')
        # The same exchange with the flux left unwritten: outward flux sum less the charge, at both owners.
        residual_left = 0 - CHARGE_THIRDS[right] - (0 - CHARGE_THIRDS[left])
        residual_right = 0 - CHARGE_THIRDS[left] - (0 - CHARGE_THIRDS[right])
        require(residual_left != 0 and residual_right == -residual_left,
                'An unwritten exchange of unequal charges must break continuity at both owners')
    with_single = [pair for pair in by_charge if CHARGED in pair]
    return len(changed), len(by_load), len(by_charge), len(with_single)


def one_line():
    """The joint reading of load one and minus three thirds names one stock line."""
    lines = [stock for stock in STOCKS if reading(stock) == (1, -3)]
    require(lines == [CHARGED], 'The joint reading must name one stock line')
    return {'load_one_lines': sum(LOADS[s] == 1 for s in STOCKS),
            'charge_minus_three_lines': sum(CHARGE_THIRDS[s] == -3 for s in STOCKS),
            'joint_lines': len(lines)}


def evaluate():
    terms = continuity()
    quiet = quiet_service()
    keeps_flux, changes_flux, single_rewrites = alternatives()
    changed, by_load, by_charge, with_single = exchanges()
    require((quiet, changed, by_load, by_charge) == (47, 34, 20, 14), 'Unexpected census of quiet inputs')
    return {
        'schema': 'oph.reciprocal-seam.row04.addressed-charge.v1',
        'unit': 'e/3',
        'ordered_stock_pairs': len(STOCKS) ** 2,
        'incoming_flux_words': list(FLUXES),
        'registered_terms_with_continuity': terms,
        'quiet_inputs': quiet,
        'strict_inputs': len(STRICT),
        'load_and_charge_conserving_rewrites_of_quiet_inputs': {
            'compared_flux_unchanged_and_both_charges_unchanged': keeps_flux,
            'compared_flux_changed_and_a_charge_changed': changes_flux,
            'with_the_charged_single_and_flux_unchanged': single_rewrites,
            'of_these_the_single_changes_its_line': 0,
        },
        'full_exchanges_of_quiet_inputs_that_change_an_addressed_reading': {
            'all': changed,
            'change_a_compared_load': by_load,
            'keep_both_loads_and_change_a_charge': by_charge,
            'of_these_with_the_charged_single': with_single,
            'flux_reading_changes_when_booked': by_charge,
            'continuity_breaks_at_both_owners_when_unwritten': by_charge,
        },
        'joint_reading': one_line(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--write', action='store_true', help='write result.json')
    parser.add_argument('--verify', action='store_true', help='compare with result.json')
    args = parser.parse_args()
    result = evaluate()
    text = json.dumps(result, indent=2, ensure_ascii=False) + '\n'
    if args.write:
        OUTPUT.write_text(text)
    if args.verify:
        require(OUTPUT.read_text() == text, 'result.json differs from the recomputed record')
        print('Verified', OUTPUT.name)
    if not (args.write or args.verify):
        print(text, end='')


if __name__ == '__main__':
    main()
