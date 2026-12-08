"""What persists when the heralded single is serviced, moved and exposed.

The record runs the charged single (stock line 5: load one, charge minus three thirds) under every evolution the
candidate holds, and reports which reading repeats:

  primary service   the completed service of a seam (electric.repair_terms), on all 49 ordered stock pairs;
  booked exchange   the full exchange of a seam with its current (electric.swap_term), on all 49 pairs;
  words             every word of at most four services and exchanges on a path of three owners, for every
                    placement of the single and every stock at the other two owners, with the address read
                    from the bookings;
  the control       one word that keeps the single and removes a double and a vacancy;
  exposure          the continuous contrast and exchange generator commissioned beside the registered services,
                    H = sum over seams [kappa (n_a - n_b)^2 + (I - S)/2] with n the load and S the exchange of the
                    whole stocks: the stock counts on all 343 words of the path, the single beside a vacancy on
                    one seam, and the single on the closed twelve-port cell.

Services, exchanges and words are exact rational computations on the registered comparisons. The exposures are
floating-point eigenvalue computations, compared within 1e-12. Standard library and NumPy.
"""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms, swap_term


HERE = Path(__file__).resolve().parent
OUTPUT = HERE / 'transport.json'
CHAMBER = HERE.parents[1] / 'row_12/colour_string_tests/separation-work.json'
LOADS = (0, 1, 1, 1, 1, 1, 2)
STOCKS = tuple(range(len(LOADS)))
NAMES = ('vacancy', 'colour 1', 'colour 2', 'colour 3', 'neutral weak single', 'charged single', 'double')
VACANT, CHARGED, DOUBLE = 0, 5, 6
KAPPA = 8
WORD_LENGTH = 4
TOLERANCE = 1e-12


def require(value, message):
    if not value:
        raise ValueError(message)


def text(value):
    return str(Fraction(value))


# One seam -------------------------------------------------------------------------------------------------------

def service_census():
    """Probability that an owner's stock reading repeats after one completed service, per stock and peer."""
    table = {}
    for stock in STOCKS:
        repeats = {}
        for peer in STOCKS:
            terms = repair_terms(stock, peer)
            weight = sum(Fraction(str(term.amplitude)) ** 2 for term in terms)
            require(weight == 1, 'A completed service must keep the total probability')
            repeats[peer] = sum(Fraction(str(term.amplitude)) ** 2 for term in terms if term.left == stock)
            mirror = repair_terms(peer, stock)
            require(repeats[peer] == sum(Fraction(str(t.amplitude)) ** 2 for t in mirror if t.right == stock),
                    'The service must treat both endpoints alike')
        table[stock] = repeats
    return table


def exchange_census():
    """A booked full exchange moves every stock whole and books the charge it carries."""
    moved = 0
    for left, right, flux in product(STOCKS, STOCKS, (-3, 0, 3)):
        there = swap_term(left, right, flux)
        require((there.left, there.right) == (right, left) and there.amplitude == 1, 'An exchange must swap')
        require(there.flux - flux == CHARGE_THIRDS[right] - CHARGE_THIRDS[left], 'An exchange must book its charge')
        back = swap_term(there.left, there.right, there.flux)
        require((back.left, back.right, back.flux) == (left, right, flux), 'The inverse must restore the record')
        moved += left != right
    return moved // 3


# Words on three owners --------------------------------------------------------------------------------------------

SEAMS = ((0, 1), (1, 2))
LETTERS = tuple((kind, seam) for kind in ('service', 'exchange') for seam in range(len(SEAMS)))


def residuals(stocks, fluxes):
    """Outward flux sum less the charge, at each of the three owners."""
    outward = (fluxes[0], fluxes[1] - fluxes[0], -fluxes[1])
    return tuple(out - CHARGE_THIRDS[stock] for out, stock in zip(outward, stocks))


def step(state, letter):
    """Apply one service or exchange to every branch. Returns the new state and the collars it met."""
    kind, seam = letter
    a, b = SEAMS[seam]
    out = Counter()
    marked = strict = False
    for (stocks, fluxes, marks), amplitude in state.items():
        marked |= kind == 'service' and bool(marks[seam])
        terms = repair_terms(stocks[a], stocks[b], fluxes[seam]) if kind == 'service' else (
            swap_term(stocks[a], stocks[b], fluxes[seam]),)
        for term in terms:
            new_stocks = list(stocks)
            new_stocks[a], new_stocks[b] = term.left, term.right
            new_fluxes = list(fluxes)
            new_fluxes[seam] = term.flux
            new_marks = list(marks)
            if term.collar is not None:
                strict = True
                new_marks[seam] = marks[seam] + (term.collar,)
            key = (tuple(new_stocks), tuple(new_fluxes), tuple(new_marks))
            out[key] += amplitude * Fraction(str(term.amplitude))
    return {key: value for key, value in out.items() if value}, marked, strict


def words():
    yield ()
    for length in range(1, WORD_LENGTH + 1):
        yield from product(LETTERS, repeat=length)


def word_census():
    """Every word, every placement: the single is whole at the address its bookings name."""
    runs = within_blank = moved_runs = strict_runs = 0
    most_branches = 0
    for home in range(3):
        others = [owner for owner in range(3) if owner != home]
        for first, second in product(STOCKS, repeat=2):
            stocks = [None] * 3
            stocks[home], stocks[others[0]], stocks[others[1]] = CHARGED, first, second
            start = (tuple(stocks), (0, 0), ((), ()))
            reference = residuals(*start[:2])
            for word in words():
                state, address = {start: Fraction(1)}, home
                blank, fired = True, False
                for letter in word:
                    state, marked, strict = step(state, letter)
                    blank &= not marked
                    fired |= strict
                    if letter[0] == 'exchange' and address in SEAMS[letter[1]]:
                        a, b = SEAMS[letter[1]]
                        address = b if address == a else a
                require(sum(value ** 2 for value in state.values()) == 1, 'A word must keep the total probability')
                for branch_stocks, fluxes, _ in state:
                    require(branch_stocks[address] == CHARGED, 'The single is missing at its booked address')
                    require(residuals(branch_stocks, fluxes) == reference, 'A word broke continuity')
                runs += 1
                within_blank += blank
                moved_runs += address != home
                strict_runs += fired
                most_branches = max(most_branches, len(state))
    return {'placements': 3 * len(STOCKS) ** 2, 'words_per_placement': sum(1 for _ in words()), 'runs': runs,
            'runs_on_blank_collars_only': within_blank, 'runs_with_a_service_on_a_marked_collar': runs - within_blank,
            'runs_with_a_strict_write': strict_runs, 'runs_that_move_the_single': moved_runs,
            'most_branches_in_one_run': most_branches, 'single_whole_at_its_booked_address': runs,
            'runs_that_keep_continuity_at_every_owner': runs}


def control():
    """Double, single, vacancy on one path: one exchange and one service."""
    state = {((DOUBLE, CHARGED, VACANT), (0, 0), ((), ())): Fraction(1)}
    withheld, _, _ = step(state, ('exchange', 1))
    final, _, _ = step(withheld, ('service', 0))

    def probability(branches, test):
        return sum(value ** 2 for (stocks, _, _), value in branches.items() if test(stocks))

    second = Counter()
    for (stocks, _, _), value in final.items():
        second[stocks.index(CHARGED) if stocks[:2].count(CHARGED) else None] += value ** 2
    return {
        'path': [NAMES[DOUBLE], NAMES[CHARGED], NAMES[VACANT]],
        'word': ['exchange of owners 1 and 2', 'completed service of owners 0 and 1'],
        'single_at_its_booked_address_owner_2': text(probability(final, lambda s: s[2] == CHARGED)),
        'double_at_any_owner': text(probability(final, lambda s: DOUBLE in s)),
        'vacancy_at_any_owner': text(probability(final, lambda s: VACANT in s)),
        'two_charged_singles_recorded': text(probability(final, lambda s: s.count(CHARGED) == 2)),
        'second_charged_single_at_owner': {str(owner): text(weight) for owner, weight in sorted(second.items())},
        'branches': len(final),
        'service_withheld': {
            'single_at_owner_2': text(probability(withheld, lambda s: s[2] == CHARGED)),
            'double_at_owner_0': text(probability(withheld, lambda s: s[0] == DOUBLE)),
        },
        'charge_thirds_before_and_after': [sum(CHARGE_THIRDS[s] for s in (DOUBLE, CHARGED, VACANT)),
                                           sorted({sum(CHARGE_THIRDS[s] for s in stocks) for stocks, _, _ in final})],
    }


# Exposure ---------------------------------------------------------------------------------------------------------

def stock_counts_commute():
    """Twice the generator on all stock words of the path, as an integer matrix, against the seven counts."""
    basis = list(product(STOCKS, repeat=3))
    index = {word: i for i, word in enumerate(basis)}
    twice = np.zeros((len(basis), len(basis)), dtype=np.int64)
    for word, i in index.items():
        for a, b in SEAMS:
            twice[i, i] += 2 * KAPPA * (LOADS[word[a]] - LOADS[word[b]]) ** 2 + 1
            swapped = list(word)
            swapped[a], swapped[b] = swapped[b], swapped[a]
            twice[index[tuple(swapped)], i] -= 1
    require((twice == twice.T).all(), 'The generator must be symmetric')
    largest = 0
    for stock in STOCKS:
        count = np.diag([word.count(stock) for word in basis]).astype(np.int64)
        largest = max(largest, int(np.abs(twice @ count - count @ twice).max()))
    require(largest == 0, 'A stock count does not commute with the generator')
    return {'stock_words': len(basis), 'count_operators': len(STOCKS), 'largest_commutator_entry': largest}


def walk(edges, sites, times, home=0):
    """Home probability and total probability of one single among vacancies at each exposure."""
    generator = np.zeros((sites, sites))
    for a, b in edges:
        generator[a, a] += KAPPA + 0.5
        generator[b, b] += KAPPA + 0.5
        generator[a, b] -= 0.5
        generator[b, a] -= 0.5
    levels, vectors = np.linalg.eigh(generator)
    weights = vectors[home]
    out = []
    for t in times:
        amplitudes = vectors @ (np.exp(-1j * levels * t) * weights)
        probabilities = np.abs(amplitudes) ** 2
        out.append((float(probabilities[home]), float(probabilities.sum())))
    return out, levels, vectors


def exposure():
    # One seam: home probability cos^2(t/2).
    times = [j * math.pi / 6 for j in range(13)]
    seam, _, _ = walk([(0, 1)], 2, times)
    worst = max(abs(p - math.cos(t / 2) ** 2) for (p, _), t in zip(seam, times))
    require(worst < TOLERANCE and all(abs(total - 1) < TOLERANCE for _, total in seam), 'Wrong seam exposure')

    # The closed twelve-port cell of the chamber receipt.
    edges = sorted(tuple(sorted(e)) for e in json.loads(CHAMBER.read_text())['edges'] if max(e) < 12)
    require(len(edges) == 30 and all(sum(p in e for e in edges) == 5 for p in range(12)), 'Wrong cell geometry')
    grid = [j / 100 for j in range(1, 20001)]
    cell, levels, vectors = walk(edges, 12, grid)
    require(all(abs(total - 1) < TOLERANCE for _, total in cell), 'The exposure must keep the total probability')
    lowest = min(cell)
    # Long-exposure mean of the home probability: the squared weights of the levels at the home owner.
    mean = 0.0
    for level in sorted(set(np.round(levels, 9))):
        mean += float((vectors[0, np.abs(levels - level) < 1e-6] ** 2).sum()) ** 2
    require(abs(mean - 11 / 36) < 1e-9, 'Unexpected long-exposure mean on the cell')
    at_pi, _, _ = walk(edges, 12, [math.pi])
    return {
        'kappa': KAPPA,
        'tolerance': TOLERANCE,
        'one_seam': {
            'exposures': 'j pi / 6 for j = 0 to 12',
            'home_probability': 'cos^2(t/2) within the tolerance',
            'home_probability_at_pi': round(seam[6][0], 6),
            'home_probability_at_two_pi': round(seam[12][0], 6),
            'probability_that_exactly_one_owner_records_the_single': 'one within the tolerance',
        },
        'closed_cell': {
            'owners': 12, 'seams': len(edges),
            'exposure_grid': '0.01 to 200 in steps of 0.01',
            'home_probability_at_pi': round(at_pi[0][0], 6),
            'lowest_home_probability_on_the_grid': round(lowest[0], 6),
            'long_exposure_mean_home_probability': '11/36',
            'probability_that_exactly_one_owner_records_the_single': 'one within the tolerance',
        },
    }


def evaluate():
    service = service_census()
    losses = {NAMES[stock]: sorted(NAMES[peer] for peer, p in repeats.items() if p != 1)
              for stock, repeats in service.items()}
    require(losses == {**{name: [] for name in NAMES}, NAMES[VACANT]: [NAMES[DOUBLE]],
                       NAMES[DOUBLE]: [NAMES[VACANT]]}, 'Unexpected service census')
    require(service[VACANT][DOUBLE] == 0 and service[DOUBLE][VACANT] == 0, 'A strict write must remove both')
    return {
        'schema': 'oph.reciprocal-seam.row04.transport.v1',
        'completed_primary_service': {
            'ordered_stock_pairs': len(STOCKS) ** 2,
            'probability_that_the_reading_repeats': {
                NAMES[stock]: {'lowest_over_all_peers': text(min(repeats.values())), 'peers_with_loss': losses[NAMES[stock]]}
                for stock, repeats in service.items()},
        },
        'booked_full_exchange': {
            'ordered_stock_pairs': len(STOCKS) ** 2,
            'pairs_with_unlike_stocks_all_moved_whole': exchange_census(),
            'flux_change_equals_the_charge_moved': True,
            'inverse_restores_stocks_and_flux': True,
        },
        'words_on_three_owners': word_census(),
        'control_on_one_path': control(),
        'exposure_to_the_continuous_generator': {'stock_counts': stock_counts_commute(), **exposure()},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--write', action='store_true', help='write transport.json')
    parser.add_argument('--verify', action='store_true', help='compare with transport.json')
    args = parser.parse_args()
    result = evaluate()
    out = json.dumps(result, indent=2, ensure_ascii=False) + '\n'
    if args.write:
        OUTPUT.write_text(out)
    if args.verify:
        require(OUTPUT.read_text() == out, 'transport.json differs from the recomputed record')
        print('Verified', OUTPUT.name)
    if not (args.write or args.verify):
        print(out, end='')


if __name__ == '__main__':
    main()
