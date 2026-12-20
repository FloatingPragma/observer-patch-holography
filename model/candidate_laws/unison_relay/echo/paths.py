"""Vacancy ancestry on the two free continuations, using only local comparisons."""

from collections import Counter
import json

import numpy as np

from ...unison_reply import front, packet
from . import release, flux_runs


def ancestry(info, lab, start, reverse=False):
    """Which starting vacancy can reach the final home under local matching?

    Track both correspondences at an empty-empty meeting. Reversing the
    ready-pair tie break changes only disjoint operations.
    """
    words = front._words(info)
    vacancies = set(map(int, np.flatnonzero(words[start - 1, :, -1] // 3 % 3 == 0)))
    if vacancies not in ({1, 19}, {13, 19}):
        raise ValueError("different release")
    (source,) = vacancies - {19}
    origins = {x: {x} for x in vacancies}
    strict = None
    exchanges = 0
    moves = []
    for k in range(start, len(words)):
        row = lab[k]
        cursors = [0] * len(row)
        if reverse:
            order = ((19 - b, 19 - a) for a, b in front._contacts(19 - row[::-1]))
        else:
            order = front._contacts(row)
        for a, b in order:
            w = int(words[k, a, cursors[a]])
            cursors[a] += 1
            cursors[b] += 1
            x, y, u, v = (w // d % 3 for d in (27, 9, 3, 1))
            incoming = {site for site, load in ((a, x), (b, y)) if load == 0}
            outgoing = {site for site, load in ((a, u), (b, v)) if load == 0}
            if incoming != set(origins) & {a, b} or len(outgoing) > len(incoming):
                raise ValueError("unexplained vacancy")
            if not incoming:
                continue
            labels = set.union(*(origins.pop(site) for site in incoming))
            if len(incoming) == 2:
                exchanges += 1
            if not outgoing:
                if strict is not None or {x, y} != {0, 2} or u != 1 or v != 1:
                    raise ValueError("incorrect cancellation")
                strict = [k + 1, a, b]
            elif len(incoming) == 1 and incoming != outgoing and labels == {source}:
                moves.append([k + 1, a, b, u - x])
            for site in outgoing:
                origins[site] = labels.copy()
    (end,) = origins
    if info["final_loads"][end] != 0 or strict is None:
        raise ValueError("missing final survivor")
    who = origins[end]
    kind = "ambiguous" if len(who) == 2 else ("source" if source in who else "other")
    return dict(
        source=source,
        final=end,
        survivor=kind,
        empty_pairs=exchanges,
        certain_source_moves=len(moves),
        motions=moves,
        cancellation=strict,
    )


def counts(rows):
    unique = [r for r in rows if r["survivor"] == "source"]
    return dict(
        survivors=dict(Counter(r["survivor"] for r in rows)),
        moved_before_loss_of_identity=sum(r["certain_source_moves"] > 0 for r in rows),
        identifiable_at_another_home=sum(r["source"] != r["final"] for r in unique),
        trials=rows,
    )


def report():
    result = {}
    for name, reader, start in (("immediate", release, 4), ("held", flux_runs, 64)):
        rows = []
        for _, (i, t, h) in reader.load():
            r = ancestry(i, t["lab"], start)
            if r != ancestry(i, t["lab"], start, reverse=True):
                raise ValueError("depends on imported pair order")
            if r["source"] != (13 if h[2, 5] == 1 else 1):
                raise ValueError("different source")
            rows.append(r)
        result[name] = dict(receipt=packet.digest(reader.BOOK), **counts(rows))
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
