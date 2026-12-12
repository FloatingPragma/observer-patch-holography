"""Response of one balanced opening to two equal-energy incident circulations."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import accumulate
import json
from math import acos, ceil, exp, sin, sqrt
from pathlib import Path

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS, ElectricField, repair_terms, swap_term,
)
from ..birth import measure as birth

OUT = Path(__file__).with_name("readings.json")
EDGES = [(i, (i+1) % 6) for i in range(6)]
WORD = [4, 3, 2, 1, 0, 5, 0, 1, 2, 3]
GAP = sqrt(5)
OVERLAP = exp(-1/(3*GAP))
WEIGHTS = (F(9, 2), 1, F(9, 2))


def support_bound(overlap, error):
    """Distance bound for post-service records, including the branch bit."""
    assert 0 < overlap <= 1 and 0 <= error <= 1
    loss = 2*sqrt(error*(1-overlap**2)) + error
    retained = max(0, 1-loss/overlap)
    return min(1, sqrt(1-retained**2) + error)


def launch(initial, labels, sign):
    # Swap a colour with an upper; exchange the same two over the long path.
    e = ElectricField(EDGES, dict(zip(EDGES, initial)), faces=[range(6)])
    stocks = labels.copy()
    for k in (WORD if sign == -1 else WORD[::-1]):
        i, j = EDGES[k]
        term = swap_term(stocks[i], stocks[j], e.read(i, j))
        stocks[i], stocks[j] = term.left, term.right
        e.apply_term(i, j, term)
    assert stocks == labels
    assert [e.enclosed([i]) for i in range(6)] == [CHARGE_THIRDS[s] for s in stocks]
    assert all(e.read(*edge) == x+sign for edge, x in zip(EDGES, initial))
    assert [i for i, j in EDGES if len(repair_terms(stocks[i], stocks[j])) > 1] == [0]
    return e


def observer_work(gradient, means):
    """Ground-subtracted quadratic work and moment for ideal displaced fields."""
    u, v, w = [x-gradient[0] for x in means]
    shifted = (7*u-3*v)/6
    radiation = sum(a*x*x for a, x in zip(WEIGHTS, [u, v, w]))/36
    total = sum(x*x for x in gradient)/36 + radiation
    # Midpoints projected on the opening edge of a supplied regular hexagon.
    offsets = [0, F(3, 4), F(3, 4), 0, F(-3, 4), F(-3, 4)]
    moment = total/2 + sum(y*g*(g+2*shifted) for y,g in zip(offsets, gradient))/36
    return total, moment, radiation


def read(start, stocks, sign):
    first = launch(start, stocks, sign).read(0, 1)
    records = {}
    for term in repair_terms(6, 0, first):
        index = int(term.right == 5)
        assert int(2*term.amplitude) == 2*index-1
        assert term.flux == first + 3*index
        e = launch(start, stocks, sign)
        e.apply_term(0, 1, term)
        # The observers use local charge labels, no access to the other fields.
        labels = [term.left, term.right, *stocks[2:]]
        totals = list(accumulate(CHARGE_THIRDS[x] for x in labels))
        assert totals[-1] == 0
        gradient = [x-F(sum(totals), 6) for x in totals]
        means = []
        for _ in range(3):
            means.append(e.read(0, 1))
            e.step()
        values = observer_work(gradient, means)
        assert records.setdefault(index, (means, values)) == (means, values)
    assert set(records) == {0, 1}
    # The stay outcome preserves the incoming field, giving its own reference.
    changes = [(x-y)/2 for x,y in zip(records[1][1], records[0][1])]
    return dict(
        sign=sign,
        stay=list(map(str, records[0][0])), move=list(map(str, records[1][0])),
        incoming_work=str(records[0][1][0]),
        mean_work_change=str(changes[0]), mean_moment_change=str(changes[1]),
        mean_radiation_change=str(changes[2]),
    )


def run(collider=None):
    source = birth.OUT.read_bytes()
    data = json.loads(source)
    assert birth.run(collider) == data
    stocks = json.loads(birth.trace.copies.OUT.read_bytes())["separated"]["initial"]
    labels = [stocks[str(k)] for k in data["ring"]]
    start = list(map(F, data["before"]))
    negative, positive = [read(start, labels, i) for i in (-1, 1)]
    assert negative["incoming_work"] == positive["incoming_work"]
    delta = [F(positive[k])-F(negative[k]) for k in
             ("mean_work_change", "mean_moment_change", "mean_radiation_change")]
    assert delta == [F(1, 6), F(1, 12), F(1, 6)]
    t = acos(2/3)
    bound = support_bound(OVERLAP, 1e-6)
    assert bound < .049
    return dict(
        **{k: data[k] for k in ("release", "run", "manifest_sha256", "lead", "ring")},
        source_sha256=sha256(source).hexdigest(), negative_word=WORD,
        trials=[negative, positive], weights=list(map(str, WEIGHTS)),
        c5_variance=round(9*GAP/5, 12), input_overlap=round(OVERLAP, 12),
        differential_work=str(delta[0]), differential_moment=str(delta[1]),
        additive_work=round(t/sin(t)/6, 12),
        support_test=dict(max_residual=1e-6, max_distance=ceil(bound*1e10)/1e10),
        scope="Prepared equal-energy pulses. Closed ring. Common support and physical boost unverified.",
        absolute_advance=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    body = json.dumps(run(args.collider), indent=2)+"\n"
    if args.verify:
        assert OUT.read_text() == body
    else:
        OUT.write_text(body)
