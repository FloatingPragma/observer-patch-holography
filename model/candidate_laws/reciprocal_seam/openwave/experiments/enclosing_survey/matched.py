"""Identify stationary codes on one signed aperture with all eight mean costs matched in sum."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import log

from ...row_19.active_profile.selector_57 import blocks
from .prices import price, trials
from .read import HERE, SOURCE, require
from .slopes import CHARGE, LOAD

JOURNAL = HERE.parents[1] / "row_19/active_profile/renewal-57.json"
BASE = 8192


def tickets():
    """A separating direction. No optical probabilities or response prices fitted."""
    inc = Counter()

    def exchange(i, left, right):
        inc[i, 0] += left
        inc[i, 4] -= left
        inc[i, 6] += right
        inc[i, 5] -= right

    exchange(0, 679, -707)
    exchange(4, -4382, 4502)
    inc[6, 4] += 92
    inc[5, 4] -= 92
    exchange(6, 1487, 2371)
    exchange(5, -1487, -2371)
    return inc


def panel(weights):
    """Return conditional distributions before combining the signed readings."""
    result = []
    for k in range(3):
        cells = Counter()
        charges = Counter()
        energy = F(0)
        for m, b, c in trials():
            if m != k:
                continue
            n = weights[b, c]
            require(n > 0, "Missing pilot letter")
            cells[LOAD[b], LOAD[c]] += n
            charges[CHARGE[b], CHARGE[c]] += n
            energy += n * price(k, b, c)
        total = sum(cells.values())
        result.append(
            dict(
                trials=total,
                cells=[cells[key] for key in sorted(cells)],
                work=str(energy / total),
                charges={
                    str(key): str(F(charges[key], total)) for key in sorted(charges)
                },
            )
        )
    return result


def factors(n):
    p = 2
    while n > 1:
        if n % p == 0:
            yield p
            n //= p
        else:
            p += 1


def signatures(masses, shifts):
    """Encode every coefficient of log(prime) in the signed-sector entropy derivative."""
    by_key = defaultdict(list)
    terms = [Counter(factors(i)) for i in range(1, sum(masses) + 1)]
    for partition in blocks((1 << len(masses)) - 1):
        powers = Counter()
        for group in partition:
            ids = [i for i in range(len(masses)) if (group >> i) & 1]
            probability = sum(masses[i] for i in ids)
            change = sum(shifts[i] for i in ids)
            for p, exponent in terms[probability - 1].items():
                powers[p] += exponent * change
        by_key[tuple(sorted((p, v) for p, v in powers.items() if v))].append(partition)
    return by_key


def classify(blank, opened):
    """Use a complementary signature lookup, allowing cancellation across all three masks."""
    found = []
    for first, a in blank.items():
        for second, b in opened.items():
            total = Counter(dict(first))
            total.update(dict(second))
            key = tuple(sorted((p, -v) for p, v in total.items() if v))
            if key in opened:
                for code in product(a, b, opened[key]):
                    found.append([sorted(parts) for parts in code])
    return sorted(found)


def run():
    papers = json.loads(SOURCE.read_bytes())["panels"][0]["stock_transfer"]
    journal = json.loads(JOURNAL.read_bytes())
    pairs = list(product(range(7), repeat=2))
    base = panel({key: 1 for key in pairs})
    atoms = journal["sharp_atoms"]
    require(
        [v[-1] for v in atoms] == sum([r["cells"] for r in base], []), "Journal order"
    )
    shift = tickets()
    moved = panel({key: BASE + shift[key] for key in pairs})
    n = papers["baseline_per_letter"]
    B, C = papers["B"], papers["C"]
    other = panel({(b, c): (n + B[b]) * (n + C[c]) for b, c in pairs})
    for bank in (moved, other):
        for x, y in zip(base, bank, strict=True):
            require(
                x["work"] == y["work"] and x["charges"] == y["charges"],
                "Unmatched mask",
            )
    deltas = []
    for x, y in zip(base, moved, strict=True):
        require(y["trials"] == BASE * x["trials"], "Changed mask weights")
        deltas.append(
            [b - BASE * a for a, b in zip(x["cells"], y["cells"], strict=True)]
        )
    require(deltas[1] == deltas[2], "Different priors")
    groups = [signatures(base[j]["cells"], deltas[j]) for j in (0, 1)]
    counts = [sum(map(len, g.values())) for g in groups]
    winners = classify(*groups)
    # bit 0..2 encode B vacant, the other six bits B nonvacant
    opened = [[511], [7, 504]]
    require(
        winners == sorted([[[7], a, b] for a, b in product(opened, repeat=2)]),
        "Survivors changed",
    )
    flag = F(sum(other[1]["cells"][:3]), other[1]["trials"])
    step = F(7, 15) * (flag - F(1, 7))
    require(step > 0, "No sensitivity to the retained flag")
    return dict(
        release="20261203-electric-seams-v1",
        manifest=journal["source_manifest_sha256"],
        source_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        journal_sha256=sha256(JOURNAL.read_bytes()).hexdigest(),
        baseline=BASE,
        increments=[[b, c, v] for (b, c), v in sorted(shift.items()) if v],
        pilot=base,
        fixed=moved,
        shifts=deltas,
        matched=other,
        partitions=counts,
        signatures=[len(g) for g in groups],
        combined=counts[0] * counts[1] ** 2,
        fixed_survivors=winners,
        standardized_flag_shift=str(step),
        entropy_per_flag=round(float(step) * log(6), 12),
        standardized_survivors=[
            code for code in winners if all(len(k) == 1 for k in code)
        ],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    out = json.dumps(run(), indent=2) + "\n"
    if cli.parse_args().verify:
        require(out == (HERE / "matched.json").read_text(), "Record selection changed")
        print(
            "Four fixed-offer codes, one standardized code. All conditional work and charge checks passed."
        )
    else:
        print(out, end="")
