"""Which enrolled grants could supply the three hidden exit tickets inferred by observer 21?"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
COLLECTION = HERE.parents[2] / 'openwave/collection'
WITNESSES = ((114, 119, 124), (117, 122, 127))


def enumerate_assignments(events, grants):
    """Follow every labelled unit in every joint assignment (at most five grants)."""
    placements = {tuple(grants)}
    for origin, destination in events:
        next_placements = set()
        for locations in placements:
            for i, location in enumerate(locations):
                if location == origin:
                    moved = locations[:i] + (destination,) + locations[i + 1:]
                    next_placements.add(moved)
        assert next_placements
        placements = next_placements
    return placements


def reconstruct(pages, window, grants):
    # All sites start with one resident. Count only spendable surplus.
    balance = Counter(grants)
    possible = {u: ({u} if u in grants else set()) for u in pages}
    cuts = {u: int(p.cuts[window]) for u, p in pages.items()}
    stop = {u: int(p.cuts[window + 1]) for u, p in pages.items()}
    messages = {}
    sent = Counter()
    seen = Counter()
    collected = []
    events = []
    while any(cuts[u] < stop[u] for u in pages):
        progressed = False
        for u, page in pages.items():
            if cuts[u] == stop[u]:
                continue
            pos = cuts[u]
            word = int(page.words[pos])
            op = word & 7
            if op < 3:
                assert balance[u] > 0 and possible[u]
                v = int(page.near[op])
                if v == 40:
                    credit = int(np.count_nonzero((page.words[:pos + 1] & 7) >= 3))
                    collected.append(dict(home=u, entry=pos + 1, credit=credit,
                                          possibleGrants=sorted(possible[u])))
                    events.append((u, ("exit", u, pos + 1)))
                else:
                    sent[u, v] += 1
                    messages[u, v, sent[u, v]] = (word >> 3, possible[u].copy())
                    events.append((u, (u, v, sent[u, v])))
                balance[u] -= 1
                if balance[u] == 0:
                    possible[u].clear()
            else:
                payer = int(page.priority[op - 3])
                ticket = (payer, u, seen[payer, u] + 1)
                if ticket not in messages:
                    continue
                mask, candidates = messages.pop(ticket)
                assert mask == word >> 3
                seen[payer, u] += 1
                balance[u] += 1
                possible[u].update(candidates)
                events.append((ticket, u))
            cuts[u] += 1
            progressed = True
        assert progressed
    assert not messages and not any(balance.values()) and sent == seen
    assert len(collected) == len(grants)
    assignments = enumerate_assignments(events, grants)
    for exit_event in collected:
        destination = ("exit", exit_event["home"], exit_event["entry"])
        allowed = {grants[p.index(destination)] for p in assignments}
        assert sorted(allowed) == exit_event["possibleGrants"]
    return collected


def main():
    public = runpy.run_path(str(COLLECTION / "verify.py"))
    results = []
    for phase, target in enumerate(WITNESSES):
        fn = COLLECTION / f"phase-{phase}-books.npz"
        menu = public["scoring_menu"](fn)
        with np.load(fn, allow_pickle=False) as archive:
            pages = {u: public["copy_page"](archive, u) for u in range(38)}
        hidden = pages[32]
        reader = pages[21]
        marker_ordinals = (19 + phase, 22 + phase)
        markers = [t for w in range(len(menu)) for t in
                   reader.tickets(w, 3 + reader.priority.index(32)) if t[0] in marker_ordinals]
        issues = [t for w in range(len(menu)) for t in
                  hidden.tickets(w, hidden.near.index(21)) if t[0] in marker_ordinals]
        assert [(t[0], t[1]) for t in markers] == [(t[0], t[1]) for t in issues]
        exits = []
        for w, mask in enumerate(menu):
            if mask is None:
                continue
            relevant = [e for e in target if hidden.cuts[w] < e <= hidden.cuts[w + 1]]
            if not relevant:
                continue
            grants = [u for u in range(32, 38) if mask & (1 << (u - 32))]
            found = reconstruct(pages, w, grants)
            for hit in found:
                if hit["home"] == 32 and hit["entry"] in relevant:
                    assert issues[0][2] < hit["entry"] < issues[1][2]
                    exits.append(dict(window=w, grants=grants, totalExits=len(found), **hit))
        assert [hit["entry"] for hit in exits] == list(target)
        assert len({hit["window"] for hit in exits}) == 3
        results.append(dict(phase=phase, sha256=hashlib.sha256(fn.read_bytes()).hexdigest(),
                            markersAt21=markers, issuesAt32=issues, exitsAt32=exits))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = HERE / "outlets.json"
    result = json.dumps(main(), indent=2) + "\n"
    if args.write:
        out.write_text(result)
    else:
        assert result == out.read_text()
    print(result)
