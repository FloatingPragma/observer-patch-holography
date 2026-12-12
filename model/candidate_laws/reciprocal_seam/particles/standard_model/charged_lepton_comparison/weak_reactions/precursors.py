"""Test ordered five-site precursors, reciprocal field readings and the doublet support bound."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from sympy import Matrix, Rational, eye, sqrt, zeros

from ..... import electric
from .cascade import CAMERA, HERE, RUNS, check_kernel, records
from .packing import disjoint_controls, lowering, matching, seven_sites


# Positions 3 to 7 are the five-station arms. Extra stations are for compensation and controls.
LINES = [
    [1569393242, 1569393265, 1569393267, 1569393264, 1569393220, 1569393544,
     1569393547, 1569393545, 1569393222, 1569393228, 1569393217, 1569393219,
     1569393216, 1569393536, 1569392768, 1569404992, 1569404995, 1569404993,
     1569405004, 1569404998, 1569404999, 1569404996, 1569405040, 1569405016],
    [1569392739, 1569392738, 1569392750, 1569392745, 1569392747, 1569392744,
     1569392756, 1569392724, 1569392727, 1569392725, 1569392733, 1569392730,
     1569392731, 1569392729, 1569392734, 1569392722, 1569392723, 1569392720,
     1569392848, 1569392800, 1569392803, 1569392801, 1569392812, 1569392806],
]
WORDS = list(combinations(range(5), 2))


def expansion(i):
    sites = [x for x in range(5) if x != i]
    raw = matching([sites[:2], sites[2:]])
    return Matrix([raw.get(w, 0) for w in WORDS])/2


V0, V2, V4 = [expansion(i) for i in (0, 2, 4)]
RAYS = Matrix.hstack((2*V0+V2)/sqrt(3), V2, (2*V4+V2)/sqrt(3))


def flux(labels, opening):
    values = [opening]
    for x in labels:
        values.append(values[-1]+electric.CHARGE_THIRDS[x])
    return values[1:-1]


def histories(line, graph):
    path = line[3:8]
    assert all(graph.has_edge(x, y) for x, y in zip(line, line[1:]))
    assert graph.subgraph(line).number_of_edges() == len(line)-1
    ranks = [graph[x][y]["rank"] for x, y in zip(path, path[1:])]
    initial = [graph.nodes[x]["opening"] for x in path]
    assert initial == [0, 6, 0, 6, 0]
    hits, misses = [], []
    for old in range(5):
        for doubles in combinations([i for i in range(5) if i != old], 2):
            source = tuple(6 if i in doubles else 5 if i == old else 0 for i in range(5))
            states = [(source, flux(source, 3), 1)]
            strict = []
            for j in sorted(range(4), key=lambda i: ranks[i]):
                outputs = []
                for labels, field, amplitude in states:
                    terms = electric.repair_terms(labels[j], labels[j+1], field[j])
                    if len(terms) > 1:
                        assert len(terms) == 4
                        assert [t.amplitude for t in terms[0:2]] == [t.amplitude for t in terms[2:]]
                        if j not in strict:
                            strict.append(j)
                    for t in terms:
                        # Both coin sectors have the same normalized signed column.
                        if t.collar and t.collar[0]:
                            continue
                        row = labels[:j]+(t.left, t.right)+labels[j+2:]
                        new_field = field[:j]+[t.flux]+field[j+1:]
                        assert new_field == flux(row, 3)
                        outputs.append((row, new_field, amplitude*t.amplitude))
                states = outputs
            if len(strict) < 2:
                misses.append(source)
                continue
            result = zeros(10, 1)
            for word, _, amplitude in states:
                result[WORDS.index(tuple(i for i, v in enumerate(word) if v == 4))] = amplitude
            result /= sqrt(result.dot(result))
            assert result == expansion(old)
            hits.append(dict(input=source, strict_left_endpoints=strict, unpaired=old))
    assert sorted(h["unpaired"] for h in hits if h["input"][1::2] == (6,6)) == [0, 2, 4]
    return dict(line=line, ranks=ranks, archived_initial=initial,
                archived_charge_thirds=[graph.nodes[x]["q"] for x in path],
                preparations_with_two_births=hits, others=len(misses))


def exchange(a, b):
    """Read a whole transposition along the line, restoring intermediate matter and flux."""
    matrix = zeros(10)
    for col, uppers in enumerate(WORDS):
        stock = [4 if i in uppers else 5 for i in range(5)]
        field = flux(stock, 3)
        for j in [*range(a, b), *range(b-2, a-1, -1)]:
            t = electric.swap_term(stock[j], stock[j+1], field[j])
            assert t.amplitude == 1
            stock[j], stock[j+1], field[j] = t.left, t.right, t.flux
        assert field == flux(stock, 3)
        matrix[WORDS.index(tuple(i for i, x in enumerate(stock) if x == 4)), col] = 1
    return matrix


def strings(values):
    return [[str(v) for v in row] for row in values.tolist()]


def detectors():
    columns = {w: exchange(*w) for w in WORDS}
    total = sum(columns.values(), zeros(10))
    doublet = (total-5*eye(10))*(total-10*eye(10))/24
    low = lowering(WORDS)
    assert low*RAYS == zeros(5,3) and RAYS.T*RAYS == eye(3)
    assert doublet**2 == doublet and low*doublet == zeros(5,10)
    assert doublet.rank() == 10-low.rank() == 5
    left, right = [(eye(10)-columns[w])/2 for w in [(0,1), (3,4)]]
    tests = [(eye(10)-left)*right, left*right, left*(eye(10)-right)]
    for j, flag in enumerate(tests):
        assert doublet*flag == RAYS[:,j]*RAYS[:,j].T
    # A booked cycle is a directional positive control on precisely these detectors.
    cycle = eye(10)
    for j in range(4):
        cycle = columns[j,j+1]*cycle
    booked = (RAYS.T*cycle*RAYS).applyfunc(lambda x: x**2)
    assert booked[2,0] == Rational(9,16) and booked[0,2] == Rational(1,16)
    raw = Matrix.hstack(V0,V2,V4)
    absolute = RAYS.applyfunc(abs)
    bound = (absolute.T*absolute).applyfunc(lambda x: x**2)
    occupancy = Matrix(3,5,lambda j,x: sum(RAYS[i,j]**2 for i,w in enumerate(WORDS) if x not in w))
    common = [i for i in range(10) if V2[i] != 0]
    assert RAYS[common,:].rank() == 3
    return dict(raw_to_tagged=strings((RAYS.T*raw).applyfunc(lambda x: x**2)),
                lower_by_input=strings(occupancy), common_rows=common,
                flag_ranks=[m.rank() for m in tests], selected_ranks=[(doublet*m).rank() for m in tests],
                any_diagonal_transition_upper=strings(bound), booked_cycle=strings(booked))


def field_spectra(k):
    n = 2*k+1
    words = list(combinations(range(n), k))
    lower = lowering(words)
    rates = []
    groups = defaultdict(list)
    # Three positive thirds to the left. Balance the full line with 3*k on the right.
    for j, word in enumerate(words):
        stocks = [1,2,3]+[4 if i in word else 5 for i in range(n)]+[1,2,3]*k
        assert sum(electric.CHARGE_THIRDS[x] for x in stocks) == 0
        links = flux(stocks, 0)
        field = electric.ElectricField([(i,i+1) for i in range(len(links))],
                                       {(i,i+1): v for i,v in enumerate(links)})
        field.step()
        assert [field.read(i,i+1) for i in range(len(links))] == links
        assert all(field.enclosed([i]) == electric.CHARGE_THIRDS[x] for i,x in enumerate(stocks))
        squares = sum(v*v for v in links)
        groups[squares].append(j)
        rates.append(squares)
    doubles = {int(e): len(ids)-lower[:,ids].rank() for e,ids in groups.items()}
    return dict(weak_sites=n, words=len(words), squares=rates,
                largest_multiplicity=max(map(len,groups.values())),
                sharp_doublet_dimensions={e:d for e,d in doubles.items() if d})


def field_response(squares):
    # The fixed electric factor has h = 1/3 and action unit 18.
    u = np.array(RAYS, complex)
    def fmt(arr):
        return np.round(arr, 12).tolist()
    readings = []
    for steps in (0, 1, 2, 10, 30):
        phase = np.exp(-1j*np.asarray(squares)*steps/108)
        seen = np.abs(u.T @ (phase[:,None]*u))**2
        assert np.max(np.abs(seen-seen.T)) < 1e-13
        outside = 1-seen.sum(axis=0)
        assert min(outside) > -1e-13
        readings.append(dict(field_steps=steps, transition=fmt(seen), outside=fmt(outside)))
    return readings


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path, default=HERE.parents[7]/"large-defect-collider")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    controls = check_kernel(args.collider)
    packet = json.loads((args.collider/CAMERA).read_bytes())
    graph, _, _, _ = records(packet["nodes"])
    sources = [histories(line, graph) for line in LINES]
    spectra = [field_spectra(k) for k in range(1, 5)]
    census = seven_sites(1009)
    assert census == seven_sites(10007)
    assert [len(s["sharp_doublet_dimensions"]) for s in spectra] == [1, 0, 0, 0]
    result = dict(release=packet["release"], manifest_sha256=RUNS,
                  camera_sha256=controls["camera"], wasm_sha256=controls["wasm"],
                  measure="Matrices have receiving row and input column in order 0, 2, 4.",
                  sources=sources, detectors=detectors(), spectra=spectra,
                  fields=field_response(spectra[1]["squares"]),
                  disjoint_control_supports=disjoint_controls(), seven_site_certificate=census)
    output = json.dumps(result, indent=2)+"\n"
    if args.verify:
        assert output == (HERE/"precursors.json").read_text()
        print("Verified precursors, rate and reciprocity controls, and both seven-site rank certificates.")
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
