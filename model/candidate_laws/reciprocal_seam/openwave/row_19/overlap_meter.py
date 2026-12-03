"""Read the connected modular and material contrasts on four registered v3 preparations."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import isclose, log
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
SURVEY = HERE.parent / "row_26"
INPUT = SURVEY / "boundary-survey-records.npz"
RESULT = HERE / "overlap-meter.json"
# Word order 00, 01, 10, 11 is decoded from observer 13 in audit().
FAIR = (4, 4, 4, 4)
CORRELATED = (6, 2, 2, 6)
ANTICORRELATED = (2, 6, 6, 2)


def histogram(values, counts):
    result = {}
    for value, count in zip(values, counts, strict=True):
        result[value] = result.get(value, 0) + count
    return result


def mean(values, counts):
    return Fraction(sum(value * count for value, count in zip(values, counts, strict=True)), sum(counts))


def test_meter(values):
    """The portfolio changes by (+1,-1,-1,+1)/8 in source-word order."""
    interaction = values[0] - values[1] - values[2] + values[3]
    baseline, changed = mean(values, FAIR), mean(values, CORRELATED)
    if changed - baseline != Fraction(interaction, 8):
        raise ValueError("Four-word inclusion–exclusion disagrees with the measured means")
    squares = [v*v for v in values]
    return {"by_source_word": values, "fair_mean": str(baseline),
            "correlated_mean": str(changed), "contrast": str(changed - baseline),
            "fair_variance": str(mean(squares, FAIR) - baseline**2),
            "correlated_variance": str(mean(squares, CORRELATED) - changed**2),
            "four_word_interaction": interaction}


def service(row, graph, reverse, owner):
    slots = np.flatnonzero(row[owner, 4:7] >> 4 == 1)
    stock_change = int(row[owner, 1]) - int(row[owner, 0])
    if not len(slots):
        if stock_change:
            raise ValueError("Stock changed without a strict receipt")
        return (0, None, stock_change)
    if len(slots) != 1:
        raise ValueError("Ambiguous native service")
    slot = int(slots[0])
    peer = int(graph[owner, slot])
    own = int(row[owner, 4 + slot])
    other = int(row[peer, 4 + int(reverse[owner, slot])])
    if (own, other, stock_change) not in ((24, 18, 1), (18, 24, -1)):
        raise ValueError("The signed stock movement lacks agreement at the other endpoint")
    return (1, peer, stock_change)


def compare_pair(rows, graph, reverse, owners):
    by_arm = [[service(row, graph, reverse, i) for i in owners] for row in rows]
    bits = [(first[0], second[0]) for first, second in by_arm]
    if len(set(bits)) != 4:
        raise ValueError("These receipt pairs cannot separate all four stocks")
    for first, second in by_arm:
        if first[0] and second[0] and len(set((*owners, first[1], second[1]))) != 4:
            raise ValueError("The coincident reports refer to a single shared service")
    for i in range(2):
        local = [b[i] for b in bits]
        if histogram(local, FAIR) != histogram(local, CORRELATED):
            raise ValueError("Single-observer service statistics changed")
    coincidence = [a*b for a,b in bits]
    union = [int(a or b) for a,b in bits]
    count = [a+b for a,b in bits]
    if any(c != u+j for c,u,j in zip(count, union, coincidence, strict=True)):
        raise ValueError("The union and intersection fail to partition the record count")
    # Each service moves one native unit. The signed changes below derive from
    # the independently recorded before/after stocks, corroborated at the seam.
    movements = [a[2]+b[2] for a,b in by_arm]
    moved_units = [abs(a[2])+abs(b[2]) for a,b in by_arm]
    if moved_units != count:
        raise ValueError("Local stock changes disagree with the two service readings")
    # Fix the modular observable using each reference separately. Its eigenvalue
    # on the observed classical joint outcome xy is -ln(p_xy/(p_x p_y)).
    modular = []
    for reference in (CORRELATED, FAIR, ANTICORRELATED):
        freq = histogram(bits, reference)
        marg = [histogram([p[k] for p in bits], reference) for k in range(2)]
        total = sum(reference)
        scores = [-log(freq[(a,b)]*total/(marg[0][a]*marg[1][b])) for a,b in bits]
        contrast = sum((c-f)*v for c,f,v in zip(CORRELATED, FAIR, scores, strict=True))/16
        ratio = Fraction(reference[1]*reference[2], reference[0]*reference[3])
        if not isclose(contrast, log(float(ratio))/8, abs_tol=1e-14):
            raise ValueError("Modular contrast differs from the reference odds")
        modular.append({"reference_counts": list(reference), "odds_inverse": str(ratio),
                        "score_by_source_word_nats": scores, "contrast_nats": contrast})
    return {"observers": list(owners), "service_bits_by_source_word": bits,
            "partners_by_source_word": [[a[1],b[1]] for a,b in by_arm],
            "individual_stock_changes": [[a[2],b[2]] for a,b in by_arm],
            "total_local_units_moved": test_meter(moved_units), "signed_stock_change": test_meter(movements),
            "at_least_one_service": test_meter(union), "both_services": test_meter(coincidence),
            "frozen_modular_contrasts": modular}


def audit():
    manifest = json.loads((SURVEY / "boundary-survey.json").read_text())
    with np.load(INPUT, allow_pickle=False) as saved:
        rows, journals = saved["rows"], saved["receipts"]
        for words, key in ((rows, "material_sha256_00_01_10_11"), (journals, "journals_sha256_00_01_10_11")):
            if [sha256(w.tobytes()).hexdigest() for w in words] != manifest[key]:
                raise ValueError("Source readings differ from the native survey receipt")
        seams = manifest["seams"]
        source_words = []
        for row, journal in zip(rows,journals,strict=True):
            bits = []
            for a,b in seams:
                observed = [int(journal[13,i] >> 2) & 3 for i in (a,b)]
                if observed not in ([0,2],[2,0]) or observed != [int(row[i,0]) for i in (a,b)]:
                    raise ValueError("Observer 13 cannot corroborate the two source orientations")
                bits.append(observed[0]//2)
            source_words.append(bits)
        if source_words != [[0,0],[0,1],[1,0],[1,1]]:
            raise ValueError("Unexpected ordering of the four independent preparations")
        pairs = [compare_pair(rows,saved["graph"],saved["reverse"],p) for p in ((3,66),(12,66))]
    return {"law": "Reciprocal Seam v3", "sphere_level": 1, "seed": manifest["seed"],
            "input_sha256": sha256(INPUT.read_bytes()).hexdigest(), "source_word_reader": 13,
            "source_word_order": source_words, "portfolios": [FAIR, CORRELATED],
            "pairs": pairs, "physical_work_calibration": None,
            "scope": "Finite matched portfolio comparisons of two observed, disjoint strict-service bits and local stock changes. The native stock unit and dimensionless modular score are separately reported."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    text = json.dumps(audit(), indent=2, allow_nan=False) + "\n"
    if args.verify:
        if json.loads(text) != json.loads(RESULT.read_text()):
            raise SystemExit("Four-word meter replay differs from the deposited result")
        print("Verified both disjoint-service readers, three references and their material controls.")
    else:
        print(text, end="")
