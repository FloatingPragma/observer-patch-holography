"""Finite trace test on the enrolled return path and a loop carrying a route record."""

import json
from argparse import ArgumentParser
from collections import Counter
from itertools import pairwise, permutations, product
from pathlib import Path

from ....electric import swap_term
from ...row_13.released_field.complete_sphere import enrollment
from ..closed_components.measure import MANIFESTS, require

HERE = Path(__file__).resolve().parent


def replay(word, links):
    current = list(word)
    field = Counter()
    for i, j in links:
        sign = 1 if i < j else -1
        key = tuple(sorted((i, j)))
        term = swap_term(current[i], current[j], sign * field[key])
        require(term.amplitude == 1 and term.collar is None, "Nonexchange")
        field[key] = sign * term.flux
        current[i], current[j] = term.left, term.right
    return current, {k: q for k, q in field.items() if q}


def sorted_path(order):
    # Source i is wanted at order.index(i). Every move is between adjacent holders.
    live = list(range(len(order)))
    links = []
    for i, x in enumerate(order):
        for j in range(live.index(x), i, -1):
            links.append((j - 1, j))
            live[j - 1], live[j] = live[j], live[j - 1]
    require(live == list(order), "Wrong target")
    return links


def trace_test():
    checked = 0
    for order in permutations(range(5)):
        j = order[0]
        if j == 0:
            continue
        no_signal = [x if x else j for x in order[1:]]
        full = sorted_path(order)
        reduced = [(i + 1, k + 1) for i, k in sorted_path([x - 1 for x in no_signal])]
        for env in product(range(1, 6), repeat=4):
            # For each fixed environment input, exactly this one of the
            # five diagonal matrix elements has a matching returned probe.
            word = [env[j - 1], *env]
            observed = replay(word, full)
            require(observed == replay(word, reduced), "Bypass changes facing record")
            require(observed[0][0] == env[j - 1], "Wrong traced letter")
            checked += 1
    return checked


def controls():
    # Same three occupied holdings, two swaps on each arm. The second
    # arm changes the bypass by transposing the remaining two letters.
    a, b = [(0, 1), (1, 2)], [(0, 1), (0, 1)]
    require(len(a) == len(b), "Matched contacts")
    scores = []
    for x in [1, 2, 3, 4, 5]:
        w = [x, 1, 5]
        scores.append([int(replay(w, links) == (w, {})) for links in [a, b]])
    # A moved signal with a different bypass and an equally timed moved arm
    # can also be made on the same path using three swaps on four sites.
    changed = [(0, 1), (1, 2), (2, 3)]
    returned = [(0, 1), (1, 2), (1, 2)]
    same_clock = []
    for x in range(1, 6):
        w = [x, 5, 1, 4]
        same_clock.append(
            int(replay(w, changed) == (w, {})) - int(replay(w, returned) == (w, {}))
        )
    require(same_clock == [0, 0, 0, 0, -1], "Unbalanced negative weak response")
    # A clockwise and a counterclockwise transposition of the *same*
    # environment pair agree on the material. Their difference can wind.
    short = [(1, 0), (0, 4), (1, 0)]
    long = [(1, 2), (2, 3), (3, 4), (2, 3), (1, 2)]
    plain = [(0, 1)] + short * 2 + [(1, 2)] * 2
    wound = [(0, 4)] + short + long
    require(len(plain) == len(wound), "Unmatched routes")
    # Use the negative weak as the direct reference. The other arm has a
    # colour voter but its bypass now writes a path even on the material diagonal.
    table, flux = [], None
    for x in range(1, 6):
        w = [x, 5, 4, 4, 1]
        m, f = replay(w, plain)
        r, g = replay(w, wound)
        table.append(int((r, g) == (w, {})) - int((m, f) == (w, {})))
        if w == r:
            flux = [
                g[tuple(sorted((i, (i + 1) % 5)))] * (1 if i < 4 else -1)
                for i in range(5)
            ]
    require(
        table == same_clock and len(set(flux)) == 1 and flux[0] != 0, "Loop control"
    )
    return {
        "fixed_probe_control_per_letter": scores,
        "equal_time_different_bypass": same_clock,
        "loop_difference_on_sharp_link": table,
        "loop_oriented_increment_on_material_match": flux,
    }


def run(archive):
    path = [37, 9, 11, 10, 13]
    loop = [17, 14, 32, 70, 29]
    graph = enrollment(archive)
    for seq in (path, loop + [loop[0]]):
        require(all(graph.has_edge(i, j) for i, j in pairwise(seq)), "Unenrolled")
    return {
        "level1_manifest_sha256": MANIFESTS["level1"],
        "path": path,
        "cycle": loop,
        "moved_probe_permutations": 96,
        "nonzero_diagonal_columns": trace_test(),
        "controls": controls(),
    }


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = run(args.archive)
    path = HERE / "paths.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        require(result == json.loads(path.read_bytes()), "Changed routes")
    print(result)
