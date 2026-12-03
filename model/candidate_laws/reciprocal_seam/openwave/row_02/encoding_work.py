"""What can the partner's defect record predict about a charge-tagged component and work?"""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import log2
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULT = HERE / 'encoding-work.json'


def information(table):
    """Information shared by two recorded outcomes from their joint counts or probabilities."""
    total = sum(sum(row) for row in table)
    rows = [sum(row) for row in table]
    columns = [sum(col) for col in zip(*table)]
    return sum(float(value / total) * log2(float(value * total / (rows[i] * columns[j])))
               for i, row in enumerate(table) for j, value in enumerate(row) if value)


def reduce_counts(arm, birth_index):
    table = [[0, 0], [0, 0]]
    signs = ['lower', 'upper']
    for label, group in arm['cohorts'].items():
        partner = signs.index(label.split(',')[birth_index])
        for outcome, read in group['release'].items():
            tag = signs.index(outcome.split(',')[birth_index])
            table[partner][tag] += read['observed']
    return table


def measure():
    inputs = {}
    input_hashes = {}
    for name in ('herald.json', 'tagged-energy.json', 'core-bookings.json'):
        data = (HERE / name).read_bytes()
        inputs[name] = json.loads(data)
        input_hashes[name] = sha256(data).hexdigest()
    herald, work = inputs['herald.json'], inputs['tagged-energy.json']
    if herald['input_receipt_sha256'] != input_hashes['core-bookings.json'] or work['core_receipt_sha256'] != input_hashes['core-bookings.json']:
        raise ValueError('The two instruments refer to different native preparations')
    found = []
    for index, (source, weight) in enumerate(zip(herald['selected_births_and_quiet_contacts'], work['births'], strict=True)):
        if source['endpoints'] != weight['native_offsets_candidate_then_herald']:
            raise ValueError('Different measured pair')
        arms = {}
        for label, arm in herald['arms'].items():
            predicted = [[Fraction(item) for item in row] for row in arm['one_pair_joint_probability']]
            counts = reduce_counts(arm, index)
            if sum(sum(row) for row in counts) != herald['sampler']['independent_matched_preparations_per_arm']:
                raise ValueError('Some joint detector draws were omitted')
            by_partner = []
            for i, sign in enumerate(['lower', 'upper']):
                prior = sum(predicted[i])
                if label == 'formed':
                    conditional = weight['readings_given_early_herald'][sign]
                    spent = Fraction(conditional['candidate_empty_reservoir_double'])
                    if Fraction(conditional['weight_gain_gap_probability']) or Fraction(conditional['expected_change_weight_gap_units']) != -spent:
                        raise ValueError('Success does not match the measured storage cost')
                elif label == 'product_of_marginals':
                    spent = Fraction(work['controls']['uncorrelated_endpoint_empty_candidate_probability_either_tag'])
                else:
                    raise ValueError('Unregistered reference arm')
                by_partner.append([prior * (1 - spent), prior * spent])
            spent_total = sum(row[1] for row in by_partner)
            arms[label] = {
                'partner_and_component_counts_lower_upper': counts,
                'empirical_information_bits': round(information(counts), 10),
                'registered_partner_component_information_bits': round(information(predicted), 10),
                'partner_and_weight_held_spent_joint_probability': [[str(v) for v in row] for row in by_partner],
                'registered_partner_weight_information_bits': round(information(by_partner), 10),
                'mean_change_of_weight_in_apparatus_gaps': str(-spent_total),
            }
        if arms['formed']['mean_change_of_weight_in_apparatus_gaps'] != arms['product_of_marginals']['mean_change_of_weight_in_apparatus_gaps']:
            raise ValueError('The registered controls have different marginal work')
        found.append({'candidate_and_partner_offsets': source['endpoints'], 'arms': arms})
    return {'source':'Reciprocal Seam v3, two named Level 202 formations; archived primary contacts and two added local instruments on matched replicas.',
            'definitions':'Mutual information is computed from joint and marginal distributions in bits. Herald-and-release counts are simulated detector outcomes. The herald-and-weight joint law combines the recorded early-tag probabilities with the declared transducer probabilities conditional on those tags. Release and work are separate experiments, not simultaneous measurements of one copy.',
            'scope':'Correlation improves the prediction of a charge branch and of a work-pointer outcome. The unconditional weight response is identical under a one-bit loss of partner/component information. This instrument pays a gap from its preloaded weight; it supplies no positive energy extracted from the candidate in its rest frame.',
            'source_digests':input_hashes, 'births':found}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    result = measure()
    if args.verify:
        if result != json.loads(RESULT.read_text()):
            raise SystemExit('Encoding information or work response differs from the deposit')
        print('Verified defect information and conditional work responses at both registered births.')
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
