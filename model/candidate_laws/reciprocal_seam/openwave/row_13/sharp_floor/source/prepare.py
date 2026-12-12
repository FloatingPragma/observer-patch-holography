"""Open two vacancies, admit both strict columns and return the colours."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from pathlib import Path
import json
import sys

import networkx as nx
import numpy as np

from .....electric import CHARGE_THIRDS as Q, repair_terms, swap_term
from ....row_04.equal_visit import acquire
from ....row_12.production_current.measure import colour_arms

HERE = Path(__file__).resolve().parent
GROUPS = ((0, 3, 16), (9, 6, 37), (8, 4, 11))
TIPS = tuple(x for _, a, b in GROUPS for x in (a, b))
CORE = set(sum(GROUPS, ()))
PARK = ((4, 8), (37, 39))
BIRTH = ((0, 4), (9, 37))
PROBE = 38
RETURN = (*PARK, (39, PROBE))
WASM = "2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916"
READER = "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6"


def run(mounted=False, collider=False):
    chart, curl, _, div, _, sha = acquire.chart(1, mounted)
    if collider:
        from .....particles.standard_model.quark_flavour import measure

        # Compare all 49 ordinary and exchange columns against the sibling WASM.
        data = measure.columns(HERE.parents[7] / "large-defect-collider")
        assert data["wasm_sha256"] == WASM and data["reader_sha256"] == READER
    assert list(chart.owners) == list(range(80))
    graph = nx.Graph(chart.seams)
    assert nx.multi_source_dijkstra_path_length(graph, CORE)[PROBE] == 2
    assert all(set(graph[a]) & set(graph[b]) == {u} for u, a, b in GROUPS)
    D, C = div.toarray().astype(int), curl.toarray().astype(int)
    initial = -D[[0, 9]].sum(0)
    assert not (initial @ C).any() and initial @ initial == 6
    assert set(graph[0]) | set(graph[9]) == set(TIPS)
    assert nx.is_forest(nx.Graph(PARK + BIRTH + RETURN))

    def check(x, e):
        assert np.array_equal(D @ e, [Q[i] for i in x])

    def write(x, e, u, v, term):
        x[u], x[v] = term.left, term.right
        e[chart.seams.index((min(u, v), max(u, v)))] += (1 if u < v else -1) * term.flux
        check(x, e)

    def book(x, e, steps):
        for u, v in steps:
            write(x, e, u, v, swap_term(x[u], x[v]))

    colour = colour_arms()[0]
    states = Counter()
    prices = {}
    successes = {}
    for word, sign in colour.items():
        x, e = [0] * 80, initial.copy()
        for i, w in zip(TIPS, word, strict=True):
            x[i] = w
        x[0] = x[9] = 6
        check(x, e)
        book(x, e, PARK)
        assert e @ e == 8
        eligible = {(u, v) for u, v in chart.seams if {x[u], x[v]} == {0, 6}}
        assert eligible == set(BIRTH)
        for terms in product(*(repair_terms(x[u], x[v]) for u, v in BIRTH)):
            y, f = x.copy(), e.copy()
            weight = sign
            for (u, v), term in zip(BIRTH, terms, strict=True):
                write(y, f, u, v, term)
                weight *= int(2 * term.amplitude)
            assert abs(weight) == 1
            book(y, f, RETURN)
            assert set(i for i, w in enumerate(y) if w) == CORE | {PROBE}
            assert tuple(y[i] for i in TIPS) == word
            assert set(y) <= set(range(6))
            pattern = "".join("L" if y[i] == 5 else "U" for i in (0, 9))
            states[pattern] += weight**2
            price = F(int(f @ f), 18)
            assert prices.setdefault(pattern, price) == price
            if pattern == "LL":
                assert y[8] == y[PROBE] == 4 and np.array_equal(f, initial)
                assert [sum(Q[y[i]] for i in tri) for tri in GROUPS] == [-1, -1, 2]
                collar = tuple(t.collar for t in terms)
                successes.setdefault(collar, {})[word] = weight
                template = y
    assert sum(states.values()) == 48 * 16
    assert len(successes) == 4 and all(v == colour for v in successes.values())
    assert states["LL"] * 4 == sum(states.values())
    assert all(
        len(terms := repair_terms(i, j)) == 1
        and (terms[0].left, terms[0].right, terms[0].flux) == (i, j, 0)
        for i, j in product(range(6), repeat=2)
    )
    # The terminal odd port is (I-swap)/2. Realize the swaps including every
    # intermediate owner. The three true pairs have no false cross returns.
    certain, others, dephased = [], [], []
    for a, b in combinations(TIPS, 2):
        path = min(nx.all_shortest_paths(graph, a, b))
        steps = list(pairwise(path))
        steps += list(reversed(steps[:-1]))
        overlap = 0
        same = 0
        for word, k in colour.items():
            y, f = template.copy(), initial.copy()
            for i, w in zip(TIPS, word, strict=True):
                y[i] = w
            swapped = y.copy()
            swapped[a], swapped[b] = y[b], y[a]
            book(y, f, steps)
            assert y == swapped and np.array_equal(f, initial)
            v = tuple(y[i] for i in TIPS)
            same += int(v == word)
            overlap += k * colour.get(v, 0)
        odd = F(len(colour) - overlap, 2 * len(colour))
        if odd == 1:
            certain.append([a, b])
        else:
            others.append(odd)
        dephased.append(F(len(colour) - same, 2 * len(colour)))
    assert certain == [[a, b] for _, a, b in GROUPS]
    assert others == [F(1, 2)] * 12 and max(dephased) == F(1, 2)

    # Compare entire pairs. Two transpositions generate S3 on the three
    # antisymmetric two-colour spaces. Preserve the field at every endpoint.
    blocks = []
    for i in (0, 1):
        terms = []
        for a, b in zip(GROUPS[i][1:], GROUPS[i + 1][1:], strict=True):
            path = min(nx.all_shortest_paths(graph, a, b))
            changes = list(pairwise(path))
            terms += changes + list(reversed(changes[:-1]))
        for word, coeff in colour.items():
            y, f = template.copy(), initial.copy()
            for h, w in zip(TIPS, word, strict=True):
                y[h] = w
            book(y, f, terms)
            assert np.array_equal(f, initial)
            assert colour[tuple(y[h] for h in TIPS)] == -coeff
            absent = [6 - y[a] - y[b] for _, a, b in GROUPS]
            assert absent[i] != 6 - sum(word[2 * i : 2 * i + 2])
        blocks.append(
            dict(pairs=[i, i + 1], bookings=len(terms), odd="1", marked="1/2")
        )

    # Certificate on every split of the six labelled colour sites. The
    # sign tensor has norm squared 48. Integer moments fix the spectrum.
    tensor = np.zeros((3,) * 6, dtype=object)
    for word, coeff in colour.items():
        tensor[tuple(i - 1 for i in word)] = coeff
    bounds = Counter()
    for size in (1, 2, 3):
        for left in combinations(range(6), size):
            if size == 3 and 0 not in left:
                continue
            right = tuple(i for i in range(6) if i not in left)
            rows = tensor.transpose(left + right).reshape(3**size, -1)
            M = rows @ rows.T
            assert M.trace() == 48
            upper = (
                3
                if all(i // 2 != j // 2 for i, j in combinations(left, 2)) and size == 3
                else (8 if size == 2 and left[0] // 2 != left[1] // 2 else 16)
            )
            Z = M.copy()
            identity = np.eye(len(M), dtype=object)
            for root in (3, 4, 8, 16):
                if root <= upper:
                    Z = Z @ (M - root * identity)
            assert not Z.any()
            bounds[str(F(upper, 48))] += 1
    assert sum(bounds.values()) == 31

    # Control. One intervening face step before removing the park currents.
    h = (e - initial) @ C
    areas = [F(a) for a in chart.areas]
    magnetic = np.array(
        [-F(int(v), 3) / a for v, a in zip(h, areas, strict=True)], object
    )
    extra = C @ magnetic / 3
    assert not (D @ extra).any()
    r2 = extra @ extra + magnetic @ (areas * magnetic) - extra @ (C @ magnetic) / 3
    assert r2 == F(31, 87)
    return dict(
        release=acquire.native.RELEASE,
        manifest_sha256=acquire.PINS[0],
        archive_sha256=sha,
        wasm_sha256=WASM,
        reader_sha256=READER,
        groups=list(map(list, GROUPS)),
        probe=PROBE,
        distance=2,
        bookings_before=list(map(list, PARK)),
        strict=list(map(list, BIRTH)),
        bookings_after=list(map(list, RETURN)),
        colour_words=len(colour),
        accepted_collars=len(successes),
        outputs={
            k: dict(
                terms=n,
                probability=str(F(n, sum(states.values()))),
                work=str(prices[k]),
            )
            for k, n in sorted(states.items())
        },
        herald="LL",
        raw_cut_sums=[-1, -1, 2],
        raw_residual=0,
        peak_accepted_work="4/9",
        odd_certain=certain,
        other_odd=str(others[0]),
        block_tests=blocks,
        dephased_max=str(max(dephased)),
        split_overlap_bounds=dict(bounds),
        delayed=dict(raw_residual_squared=str(r2), work=str(F(1, 3) + r2 / 18)),
    )


if __name__ == "__main__":
    result = run("--archive" in sys.argv, "--collider" in sys.argv)
    file = HERE / "result.json"
    if "--write" in sys.argv:
        file.write_text(json.dumps(result, indent=2) + "\n")
    assert json.loads(file.read_bytes()) == result
    print(result["outputs"], result["delayed"])
