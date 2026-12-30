"""Follow both free phases to a named return; compare all continuing reports."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
EXPERIMENT = run_path(str(HERE.parents[1] / "acquire.py"))
LAB = EXPERIMENT["LABFILE"]
from engine import FIELDS  # noqa: E402 (the enrolled acquisition registers the engine)


def physical(b, u):
    return int(2 * b.a.names[u // 2] + u % 2)


def prepare(level, descending, wide, arm):
    table = LAB["TABLE"]
    bank, coords, _ = EXPERIMENT["PROBE"]["prepare"](
        EXPERIMENT["TEMPLATE"],
        (level, 0, descending, 0),
        wide,
        changes=(),
        hands=tuple(tuple(h for h, _ in lane) for lane in table),
        counts=tuple(k for _, k in table[0]),
    )
    for phase in LAB["ARMS"][arm]:
        for step in (-2, -1):
            EXPERIMENT["PAY"](bank, coords[LAB["ORBIT"][(phase + step) % 8]])
    return bank, coords[LAB["ORBIT"][0]]


def reach(b, h, credit, wide):
    while b.credit[h] < credit:
        assert not b.settled
        b.advance(limit=1, reverse=wide)
    word = int(b.words(h)[-1])
    assert b.credit[h] == credit and word % 8 in (3, 4, 5)
    source = int(b.priority[h, word % 8 - 3])
    # The payer's book can have another issue in this same committed visit.
    # Count the matching directed ticket number on the two local books.
    side = tuple(b.near[source]).index(h)
    source_words = b.words(source)
    paid = np.flatnonzero(source_words % 8 == side)
    seen = np.count_nonzero(b.words(h) % 8 == word % 8)
    source_index = paid[seen - 1]
    assert int(source_words[source_index]) // 8 == word // 8
    source_issue = int(np.count_nonzero(source_words[: source_index + 1] % 8 < 3))
    return [physical(b, source), source_issue, physical(b, h), credit, word // 8]


def canonical_books(b, starts):
    # Payment and receipt ordinals are part of the comparison: compare starts
    # independently as well. Length prefixes distinguish different local books.
    counts = [sha256(), sha256()]
    n = 0
    for u in np.flatnonzero(b.credit + b.debit > starts):
        words = b.words(u)[starts[u] :]
        prefix = physical(b, int(u)).to_bytes(8, "big") + len(words).to_bytes(8, "big")
        for d, stream in zip(counts, (words, words % 8), strict=True):
            d.update(prefix)
            d.update(stream.tobytes())
        n += 1
    return n, [d.hexdigest() for d in counts]


def common_credit(a, b, ac, bc, match_label):
    """Find a positive equal-ordinal receipt from the two continuing books."""
    best = None
    for u in np.flatnonzero((a.credit > ac) & (b.credit > bc)):
        raw = [z.words(u) for z in (a, b)]
        rec = [w[w % 8 >= 3] for w in raw]
        lower = max(ac[u], bc[u])
        upper = min(a.credit[u], b.credit[u])
        if upper <= lower:
            continue
        xs, ys = (row[lower:upper] for row in rec)
        delta = (
            (xs % 8 == ys % 8) & (xs // 8 != ys // 8)
            if match_label
            else xs % 8 != ys % 8
        )
        positions = np.flatnonzero(delta)
        if not len(positions):
            continue
        i = int(lower + positions[0])
        key = (i - min(int(ac[u]), int(bc[u])), physical(a, int(u)), i + 1)
        if best is None or key < best[0]:
            first, other = int(rec[0][i]), int(rec[1][i])
            payers = [
                physical(z, int(z.priority[u, w % 8 - 3]))
                for z, w in ((a, first), (b, other))
            ]
            best = (
                key,
                [
                    physical(a, int(u)),
                    i + 1,
                    *payers,
                    first // 8,
                    other // 8,
                    int(ac[u]),
                    int(bc[u]),
                ],
            )
    if best is None:
        return None
    key, answer = best
    site, ordinal = key[1:]
    u = 2 * next(i for i, home in enumerate(a.a.names) if home == site // 2) + site % 2
    for z in (a, b):
        receipts = z.words(u)
        receipts = receipts[receipts % 8 >= 3][:ordinal]
        last = int(receipts[-1])
        payer = int(z.priority[u, last % 8 - 3])
        side = tuple(z.near[payer]).index(u)
        issues = z.words(payer)
        issues = issues[issues % 8 == side]
        occurrence = np.count_nonzero(receipts % 8 == last % 8)
        assert int(issues[occurrence - 1]) // 8 == last // 8
    return answer


def collect(level, descending, wide):
    arms = (
        ("first", "opposite", "blank", "both")
        if level == 202
        else ("first", "opposite")
    )
    banks = {}
    sample = {}
    h = None
    for arm in arms:
        banks[arm], h = prepare(level, descending, wide, arm)
    credit = 51 if level == 202 else 30
    cut = {arm: reach(b, h, credit, wide) for arm, b in banks.items()}
    first, opposite = banks["first"], banks["opposite"]
    assert cut["first"] == cut["opposite"]
    fields = [k for k in FIELDS if k != "tape"]
    delta = {
        k: int(np.count_nonzero(getattr(first, k) != getattr(opposite, k)))
        for k in fields
    }
    assert {k for k, v in delta.items() if v} == (set() if level == 202 else {"mask"})
    changed = sum(
        not np.array_equal(first.words(u), opposite.words(u))
        for u in np.flatnonzero(first.credit + first.debit)
    )
    assert changed > 0
    starts = {arm: (z.credit + z.debit) for arm, z in banks.items()}
    initial_credits = {arm: z.credit.copy() for arm, z in banks.items()}
    issued = {arm: int(z.debit.sum()) for arm, z in banks.items()}
    old_words = {arm: bytes(z.words(h)).hex() for arm, z in banks.items()}
    # Same experiment as the original free acquisition: no further input.
    late = None
    if wide and level == 202:
        late_tickets = {arm: reach(b, h, 256, wide) for arm, b in banks.items()}
        assert all(
            all(np.array_equal(getattr(z, f), getattr(first, f)) for f in fields)
            for z in banks.values()
        )
        late_starts = first.credit + first.debit
        late_payments = int(first.debit.sum())
    for z in banks.values():
        z.advance(reverse=wide)
    if wide and level == 202:
        late_summary = {a: canonical_books(z, late_starts) for a, z in banks.items()}
        assert len(set(t[1][0] for t in late_summary.values())) == 1
        late = dict(
            tickets=late_tickets,
            summary=late_summary,
            payments=int(first.debit.sum()) - late_payments,
        )
    for arm, z in banks.items():
        n, digests = canonical_books(z, starts[arm])
        sample[arm] = dict(
            ticket=cut[arm],
            earlier=old_words[arm],
            futureObservers=n,
            futurePayments=int(z.debit.sum()) - issued[arm],
            fullDigest=digests[0],
            directionDigest=digests[1],
        )
    assert np.array_equal(starts["first"], starts["opposite"])
    # Direct equality of every fresh word (or, on Level 5, every direction).
    words_disagree = 0
    for u in np.flatnonzero(first.debit + first.credit > starts["first"]):
        x, y = (z.words(u)[starts["first"][u] :] for z in (first, opposite))
        assert np.array_equal(x % 8, y % 8)
        words_disagree += int(not np.array_equal(x, y))
    assert (words_disagree == 0) == (level == 202)
    ref = "blank" if level == 202 else "opposite"
    control = common_credit(
        first, banks[ref], initial_credits["first"], initial_credits[ref], level == 5
    )
    assert control
    return dict(
        cases=sample,
        fields=delta,
        oldBooksDifferent=changed,
        laterBooksDifferent=words_disagree,
        positiveControl=control,
        late=late,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    assert __debug__
    output = {}
    for level in (5, 202):
        for wide in (False, True):
            for desc in (False, True):
                key = f"{level}/{int(desc)}/{int(wide)}"
                output[key] = collect(level, desc, wide)
                print(key, output[key]["positiveControl"], flush=True)
    raw = json.dumps(output, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "returns.json.gz"
    if args.record:
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
