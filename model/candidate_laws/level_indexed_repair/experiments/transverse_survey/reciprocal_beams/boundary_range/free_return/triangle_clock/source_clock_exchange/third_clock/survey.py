"""Reconstruct the fresh bilateral marks from the original freely paid tickets."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FREE = HERE.parents[2]
lab = run_path(str(FREE / "read.py"))


def survey(seed, mask, pair):
    sites = lab["site_books"](seed, mask)
    reader = lab["Reader"](sites)
    archive = "held-books.json.gz" if seed == 1503 else "books.json.gz"
    flights = lab["load"](FREE / archive)[f"{seed}/{mask}"]["flights"]
    # Each record is an arrival with an identifiable issuer. Our index is used
    # only to walk the local causal links, never as a duration or a clock.
    steps = []
    delivered = {}
    a, b = pair
    located = {}
    after = {a: {}, b: {}}
    for flight, raw in enumerate(flights, 1):
        _, legs = reader.read(raw, 47)
        for ticket, issue, receipt in legs:
            if receipt is None:
                continue
            h, k = issue[0], receipt[0]
            credit = receipt[2]
            idx = len(steps)
            steps.append((h, k, credit, ticket, flight, issue[1], receipt[1]))
            incoming = max(delivered.get(h, 0), delivered.get(k, 0))
            if k == 0:
                if credit in after:
                    located[credit] = idx
                incoming = credit
            delivered[k] = incoming
            if k != 0:
                for mark in (a, b):
                    if incoming >= mark:
                        after[mark].setdefault(k, idx)

    def past(idx):
        # A receipt inherits its own prefix and the prefix at the issuing home.
        # Reversing those two links recovers the latest fresh marker of every home.
        causal = {0}
        last = {}
        for i in range(idx, -1, -1):
            h, k, *_ = steps[i]
            if k in causal:
                last.setdefault(k, i)
                causal.add(h)
        return last

    before = {mark: past(located[mark]) for mark in (a, b)}
    bounds = {}
    for k in sites.keys() - {0}:
        ix = (before[a].get(k), after[b].get(k),
              after[a].get(k), before[b].get(k))
        lo, hi, first, last = [steps[i][2] if i is not None else None for i in ix]
        outer = hi - lo if None not in (lo, hi) else None
        inner = last - first if None not in (first, last) and first <= last else None
        if outer is not None or inner is not None:
            bounds[k] = dict(outer=outer, inner=inner, credits=[lo, hi, first, last])
    return steps, bounds, sites
