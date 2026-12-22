"""Use each sender's own contact word. Check remote comparisons only at seal."""

from collections import Counter
from itertools import groupby
import json

import numpy as np

from ..radial.order import links
from . import receipt

HASH = {
    "1963001": "b72913816d0b288ff9d399575cc0296aced1597fed525115a62f761bc6fb15f2",
    "1973001": "655c00a1786cbcd186011ac2681d7f0cdee5ab343d9f06fd674423462e3ff193",
}


def meters(key):
    path = receipt.HERE / f"{key}.npz"
    if receipt.packet.s.s.digest(path) != HASH[key]:
        raise ValueError("incorrect closing extract")
    with np.load(path, allow_pickle=False) as data:
        m = data["meters"]
        if m.ndim != 2 or m.shape[1] != 4 or not np.isfinite(m).all():
            raise ValueError("bad closings")
        return m


def reply(q, b, contacts, words, seam):
    """Only the sender's next local reading of B and current close on AB."""
    slot = list(contacts).index(b)
    word = int(words[slot])
    presented = word // 9 % 3 == 1 + q
    back = presented and word // 27 == 1 and word // 3 % 3 == 1 + q
    return dict(
        absent=not presented,
        baseline=bool(-q * seam < 0),
        back=back,
        reply_slot=slot + 1,
        reply_word=word,
    )


def origins(before, edges, groups):
    """Reachable nonsingle origins under all outcomes in the fixed order."""
    mask = [1 << i if x != 1 else 0 for i, x in enumerate(before)]
    for group in groups:
        for i, j in edges[group].tolist():
            mask[i] = mask[j] = mask[i] | mask[j]
    return mask


def clean(before, mask, neighbors, a, b):
    return bool(
        before[b] == 1
        and all(
            (j == a or before[j] == 1) and not (mask[j] & ~(1 << a))
            for j in neighbors[b]
        )
    )


def validate(h, words, lab, m):
    """No prediction uses the other closings or certification."""
    neighbors = h["neighbors"]
    edges, layers = links(h, lab)
    records = []
    candidates = zip(receipt.departures(words, lab), m, strict=True)
    for t, group in groupby(candidates, lambda row: row[0][0]):
        before = words[t - 1, :, -1] // 3 % 3
        mask = origins(before, edges, layers[t])
        for (_, a, b, q), (prior, seam, *others) in group:
            if q * prior >= 0.5:
                continue
            local = reply(q, b, lab[t + 1, a], words[t + 1, a], seam)
            certified = clean(before, mask, neighbors, a, b)
            own = -q * float(seam)
            other = [q * float(x) for x in others]
            if own in other:
                raise ValueError("unresolved rank tie")
            count = sum(x > own for x in other)
            if certified:
                final = words[t, :, -1] // 3 % 3
                if final[b] != 1 + q or any(final[j] != 1 for j in neighbors[b]):
                    raise ValueError("broken isolation")
                if list(lab[t + 1, b]).index(a) != count:
                    raise ValueError("wrong priority order")
                if local["absent"] and not count:
                    raise ValueError("false certified notice")
            records.append(
                dict(
                    t=t + 1,
                    a=a,
                    b=b,
                    q=q,
                    signed_prior=q * float(prior),
                    signed_ba=own,
                    signed_others=other,
                    k=count,
                    certified=certified,
                    **local,
                )
            )
    return records


def score(group):
    table = [[0, 0] for _ in range(3)]
    for r in group:
        table[r["k"]][int(r["absent"])] += 1
    return dict(
        n=len(group),
        by_k_present_absent=table,
        transfers_back=sum(r["back"] for r in group),
        errors=dict(
            absence=sum(r["absent"] != bool(r["k"]) for r in group),
            always_yes=sum(r["k"] == 0 for r in group),
            always_no=sum(r["k"] > 0 for r in group),
            seam=sum(r["baseline"] != bool(r["k"]) for r in group),
        ),
    )


def panel(rows):
    return dict(
        all=score(rows),
        certified=score([r for r in rows if r["certified"]]),
        uncertified=score([r for r in rows if not r["certified"]]),
    )


def summary(key):
    h, tape, _, words = receipt.prefix(key)
    m = meters(key)
    cases = validate(h, words, tape["lab"], m)
    counts = Counter(r["a"] for r in cases if r["certified"])
    chosen = min(counts, key=lambda a: (-counts[a], a))
    people = {}
    for a in sorted({0, chosen}):
        own = [r for r in cases if r["a"] == a]
        people[str(a)] = dict(**panel(own), events=own)
    return dict(before_threshold=len(m), **panel(cases), chosen=chosen, homes=people)


if __name__ == "__main__":
    print(json.dumps({k: summary(k) for k in HASH}, indent=2))
