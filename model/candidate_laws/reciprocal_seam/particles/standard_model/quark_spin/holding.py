"""Compile chart permutations by returned endpoint transpositions on the measured tree."""

import functools
import itertools
import operator

from ....openwave.row_12.closed_components.measure import require


def token_order(sites, permutation, parent):
    """Act on distinct owner labels. Intermediate electric increments telescope."""

    def up(i):
        return [] if i is None else [i, *up(parent[i])]

    tokens = list(range(len(parent)))
    steps = 0
    expected = tokens.copy()
    for i, site in enumerate(sites):
        expected[sites[permutation[i]]] = site
    for i in sites:
        if tokens[i] == expected[i]:
            continue
        j = tokens.index(expected[i])
        a, b = up(i), up(j)
        while len(a) > 1 and len(b) > 1 and a[-2] == b[-2]:
            a.pop()
            b.pop()
        route = a + b[:-1][::-1]
        segments = list(itertools.pairwise(route))
        for x, y in segments + segments[:-1][::-1]:
            require(parent[x] == y or parent[y] == x, "enrolled transposition")
            tokens[x], tokens[y] = tokens[y], tokens[x]
            steps += 1
    require(tokens == expected, "permutation and return of all other holders")
    return steps


def banks(exchange, vertices, deck, marker, labels):
    """24 deck addresses, five optional mark holders, each actual pair separately."""
    parent = exchange["tree_parent"]
    panels = {}
    for name, panel in exchange["panels"].items():
        results = []
        for k, (x, y, c) in enumerate(panel["regions"]):
            free = panel["frame_vacancies"]
            require(len(free) >= 26, "vacant addresses for both banks")
            require(set(free).isdisjoint(functools.reduce(operator.iadd, panel["regions"], [])), "preserve centres")
            mark = [panel["other_regions"][0][2], *free[22:26]]
            out = {"tips": [x, y], "centre": c, "cut_raw": panel["cuts"][k], "arms": {}}
            for kind, (a, b, _) in labels.items():
                bank = free[:22]
                bank.insert(a, x)
                bank.insert(b, y)
                require(
                    len(set(bank + mark)) == 29 and bank[a] == x and bank[b] == y,
                    "initial frame",
                )
                steps = []
                extra = []
                for g in vertices:
                    count = token_order(bank, deck[g], parent)
                    if kind == "marked_port":
                        if len(free) >= 27:
                            extra.append(
                                count + token_order(free[22:27], marker[g], parent)
                            )
                        count += token_order(mark, marker[g], parent)
                    steps.append(count)
                out["arms"][kind] = {
                    "deck": bank,
                    "external_lower_mark": mark if kind == "marked_port" else [],
                    "neutral_mark_control": free[22:27]
                    if kind == "marked_port" and len(free) >= 27
                    else [],
                    "bookings_by_vertex": steps,
                    "neutral_mark_bookings": extra,
                }
            results.append(out)
        panels[name] = results
    return panels
