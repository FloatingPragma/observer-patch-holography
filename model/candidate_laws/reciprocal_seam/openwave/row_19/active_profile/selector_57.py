"""Which sharp reports have invariant entropy on one unchanged optical survey?"""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import fsum, log, prod

from ...row_26.operational_coarea.consensus_code import instrument as optics
from .renewal_57 import CENTER, HERE, Y, require


def readings():
    raw = (HERE / "renewal-57.json").read_bytes()
    cohort = json.loads(raw)
    pulses = json.loads((HERE / "held-wedge.json").read_text())["probes"][0]
    require(pulses["receiver"] == cohort["observer"] == Y, "Receiver changed")
    require(
        len({tuple(y["second"]) for y in pulses["readings"]}) == 3,
        "Signed label ambiguity",
    )
    w, _ = optics.release(1, CENTER)
    peers = optics.ordering(w, CENTER, 0)
    outer = optics.neighbourhood(w, CENTER, peers)
    bank = []
    for k in range(3):
        require(peers[k] == pulses["readings"][k]["closed"], "Observer mask mismatch")
        for word in optics.openings(k):
            sites, bonds = optics.regional_input(CENTER, peers, outer, k, word)
            costs = optics.star_energy(sites, bonds)
            e = [a + b + c / 18 for a, b, c in costs]
            local = sum(v for edge, v in zip(bonds, e, strict=True) if Y in edge)
            _, b, c = word
            bank.append((k, b, c, local, sum(e)))
    sharp = Counter((k, optics.load(i), optics.load(j)) for k, i, j, *_ in bank)
    require(
        cohort["sharp_atoms"] == [list(key) + [n] for key, n in sorted(sharp.items())],
        "Changed receiver partition",
    )
    return bank, sha256(raw).hexdigest()


def blocks(remaining):
    """List every unordered partition of the remaining bit set once."""
    if not remaining:
        yield ()
        return
    first = remaining & (-remaining)
    rest = remaining ^ first
    sub = rest
    while True:
        for tail in blocks(rest ^ sub):
            yield (first | sub, *tail)
        if not sub:
            break
        sub = (sub - 1) & rest


def count_coarsenings(base, shift):
    """Only the block containing the single/single mark can gain weight."""
    initial = list(base.values())
    change = [shift[j] - base[j] for j in base]
    m = max(initial)
    n = sum(initial)
    largest = 1 << initial.index(m)
    require(2 * m > n and sum(change) == 0, "Missing strict majority")
    require(
        all(x < 0 for i, x in enumerate(change) if (1 << i) != largest),
        "Minority atom did not shrink",
    )
    scores = {}
    for subset in range(1, 1 << len(initial)):
        ix = [i for i in range(len(initial)) if (1 << i) & subset]
        p = sum(initial[i] for i in ix)
        d = sum(change[i] for i in ix)
        scores[subset] = float(d / n) * log(float(p / n))
    count = same = 0
    smallest = float("inf")
    for partition in blocks((1 << len(initial)) - 1):
        count += 1
        loss = fsum(scores[i] for i in partition)
        if len(partition) == 1:
            require(loss == 0, "Optical probability changed")
            same += 1
        else:
            require(loss > 0, "A competing refinement passed the control")
            smallest = min(smallest, loss)
    return dict(
        codes=count,
        invariant=same,
        minimum_conditional_loss_nats=round(smallest, 12),
        majority_before=str(Q(m, n)),
        majority_after=str(Q(max(shift.values()), n)),
    )


def exercise(bank, u, v):
    # A neutral substitution independently at B, C. A mask-only thinning,
    # independent of both labels, restores the vacancy-selected frequency.
    def price(label, t):
        return 1 + t * ({0: -1, 4: 1, 5: 1, 6: -1}.get(label, 0))

    receipt = []
    raw = []
    for mask in range(3):
        base = Counter()
        shift = Counter()
        dQ = Counter()
        dlocal = Counter()
        dload = dw = 0
        for k, b, c, local, energy in bank:
            if k != mask:
                continue
            factor = price(b, u) * price(c, v)
            raw.append((k, factor))
            weight = factor / (1 - u if k == 0 else 1)
            atom = (optics.load(b), optics.load(c))
            base[atom] += 1
            shift[atom] += weight
            dQ[optics.CHARGE[b], optics.CHARGE[c]] += weight - 1
            dlocal[local] += weight - 1
            dload += (weight - 1) * sum(atom)
            dw += (weight - 1) * energy
        require(
            not any(dQ.values()) and not any(dlocal.values()) and dload == 0,
            "Held charges, local work or mean load changed",
        )
        receipt.append(
            dict(
                mask=mask,
                regional_work_delta=str(dw / sum(base.values())),
                **count_coarsenings(base, shift),
            )
        )
    unbalanced = sum(v for k, v in raw if k == 0) / sum(v for _, v in raw)
    require(unbalanced != Q(1, 15), "The independent mask thinning was unnecessary")
    return dict(
        B_substitution=str(u),
        C_substitution=str(v),
        keep_open=str(1 - u),
        x_without_thinning=str(unbalanced),
        x_with_thinning="1/15",
        masks=receipt,
        signed_refinements=prod(a["codes"] for a in receipt),
        surviving_refinements=prod(a["invariant"] for a in receipt),
    )


def run():
    bank, digest = readings()
    return dict(
        receiver=Y,
        receiver_receipt_sha256=digest,
        balanced=exercise(bank, Q(1, 2), Q(1, 2)),
        asymmetric=exercise(bank, Q(1, 2), Q(1)),
        held=exercise(bank, Q(1, 4), Q(1, 4)),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    text = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if parser.parse_args().verify:
        require(
            (HERE / "selector-57.json").read_text() == text, "Changed code selector"
        )
        print("Verified three preparation families and all signed sharp refinements")
    else:
        print(text, end="")
