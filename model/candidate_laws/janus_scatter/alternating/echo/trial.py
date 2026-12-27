"""Full Collider settlements, independent ready orders and two readers."""

from collections import Counter
from hashlib import sha256
import json
from math import fsum, log1p
from multiprocessing import Pool
import sys

from . import forecast as view
from .. import trial
from ... import law, order, reader
from ...motion.chart import links
from ...repair.dates import strip


def prepare(edges, angular=False):
    for i in range(1 if angular else len(edges)):
        for t, tag in enumerate((-1, 1)):
            for j in range(64 if angular else 1):
                base = 45400000+100*(64*t+j) if angular else 45300000+100*(2*i+t)
                back = edges[i]
                seed = next(s for s in range(base, base+100) if trial.first_tag(s, back) == tag)
                yield i, tag, seed, [back]


def audit(books, near, wiring, case, prediction):
    fields, path = prediction
    if len(books) != 80 or any(len(book) != 13 for book in books):
        raise ValueError("Wrong length")
    turns = tuple(sum((book[r][0][0] < 0) << h for h, book in enumerate(books))
                  for r in range(1, 12))
    if turns != fields:
        raise ValueError(f"Different return at {case}")
    for r, (address,) in enumerate(path, 1):
        reports = [(3*h+k, tag) for h, book in enumerate(books)
                   for k, tag in trial.read(book, r, wiring[h])]
        if reports != [(address, case[2]*(-1)**(r-1))]:
            raise ValueError(f"Changed signal at {case} {r}")
    if case[1] == 0:
        protected = {j for h in view.HOMES for j in [h, *near[h]]}
        if any(a//3 in protected for a, in path):
            raise ValueError("Direct passage")


def infer(values):
    """Only incoming and new directions in contact order. Ties are failures."""
    if len(values) != 64:
        raise ValueError("Wrong batch size")
    word = 0
    for i, column in enumerate(zip(*values, strict=True)):
        if 1 in column and -1 in column:
            raise ValueError("Both choices excluded")
        if 1 in column or -1 in column:
            negative = -1 in column
        else:
            contrast = fsum(log1p(x)-log1p(-x) for x in column)
            if abs(contrast) < 1e-10:
                raise ValueError("Unresolved turn")
            negative = contrast < 0
        word |= negative << i
    return word


def batch(kernel, near, pool, rule, schedule, catalogue, direct, angular, repeated):
    wiring = reader.wiring(near)
    digest, openings = sha256(), sha256()
    ambiguity = {h: Counter() for h in view.HOMES}
    scores = {(h, tag): [] for h in view.HOMES for tag in (-1, 1)}
    args = [(seed, marks) for _, _, seed, marks in schedule]
    for (i, tag, _, _), (line, data) in zip(
            schedule, order.verified(kernel, rule, args, pool), strict=True):
        if data["near"] != near:
            raise ValueError("Wrong chart")
        digest.update(line)
        books = data["books"]
        for book in books:
            openings.update(bytes(book[0][0]))
        case = (rule, i, tag)
        for h in view.HOMES:
            if repeated:
                evidence = [reader.turn.evidence(*strip(near, h, books[h][r]))
                            for r in range(1, 11)]
                scores[h, tag].append(evidence)
            else:
                found = direct[h].get(view.read(near, h, books[h]), [])
                ambiguity[h][len(found)] += 1
                if case not in found or (i == 0 and found != [case]):
                    raise ValueError(f"Direct decoding failed at {case} {h}")
        # The catalogue gives the predicted suffix. Check every withheld turn,
        # address and tag separately from the input to each decoder.
        audit(books, near, wiring, case, catalogue[case])
    result = dict(rule=rule, count=len(args), books=digest.hexdigest(),
                  openings=openings.hexdigest())
    if repeated:
        decoded = []
        for (h, tag), values in scores.items():
            code = infer(values)
            guesses = angular[h].get(code, [])
            if guesses != [(rule, 0, tag)]:
                raise ValueError(f"Direction decoding failed at {rule} {h} {tag}")
            fields, path = catalogue[guesses[0]]
            decoded.append([h, tag, code, (fields[10] >> h) & 1, path[10][0], path[11][0]])
        result["decoded"] = decoded
    else:
        result["alternatives"] = [sorted(ambiguity[h].items()) for h in view.HOMES]
    return result


def experiment(kernel):
    near = law.network.levels()[1][0].across.tolist()
    catalogue = dict(view.archive(near))
    direct, angular = view.lookups(near, catalogue)
    result = {}
    with Pool(8) as pool:
        for repeated, label in ((False, "direct"), (True, "angular")):
            schedule = list(prepare(links(near), repeated))
            a, b = [batch(kernel, near, pool, rule, schedule, catalogue, direct, angular, repeated)
                    for rule in view.RULES]
            if a["openings"] != b["openings"]:
                raise ValueError("Mismatched openings")
            result[label] = [a, b]
    return result


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), indent=2))
