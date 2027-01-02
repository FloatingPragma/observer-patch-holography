"""Exhaust the extra positive funding that leaves two observers' totals intact."""

from collections import Counter
from functools import lru_cache
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIGEST = "c2c2caf7c989869e520a44dc8f85ad4f2630e17f2c020f5f487071232a55e102"
U = (19, 8, 21, 38, 23, 10, 3, 40)
ENDS = {19, 40}
PORT = dict(
    zip(
        U,
        (
            (42, 42, 8),
            (19, 21, 3),
            (42, 38, 8),
            (23, 21, 42),
            (40, 10, 38),
            (23, 42, 3),
            (8, 10, 42),
            (42, 42, 23),
        ),
        strict=True,
    )
)
FIRST = (0, 1, 0, 2, 1, 1, 0, 1)
A = (10, 3, 3, 10, 10, 3)
B = (3, 10, 10, 3, 3, 10)
# Nonempty and empty additions, largest funding, largest sum of new
# receipts, largest increase at any one register. Last two columns count
# gap allocations and maximum coverage with quiet ends at fixed pair cuts.
EXPECTED = (
    (10, 3, 1, 1, 306, 2),
    (10, 3, 1, 1, 306, 2),
    (10, 3, 1, 1, 306, 2),
    (4, 2, 6, 2, 36, 2),
    (54, 5, 15, 3, 11136, 3),
    (6, 2, 1, 1, 66, 2),
    (4, 2, 6, 2, 36, 2),
    (4, 2, 0, 0, 36, 2),
    (10, 3, 6, 2, 306, 3),
    (5, 2, 1, 1, 51, 1),
    (40, 5, 11, 3, 4706, 4),
    (5, 2, 1, 1, 51, 1),
    (5, 2, 1, 1, 51, 1),
    (4, 2, 6, 2, 36, 2),
    (1, 0, 0, 0, 1, 0),
    (10, 3, 1, 1, 306, 2),
    (10, 3, 1, 1, 306, 1),
)


def replay(pr, variant, marked, arm, insert=None):
    """Ordinary half-services. The optional intervention is after purchase four."""
    hand = dict(zip(U, FIRST, strict=True))
    if variant:
        u = U[(variant - 1) // 2]
        hand[u] = (hand[u] + 1 + (variant - 1) % 2) % 3
    mask = dict.fromkeys(U, 0)
    if marked:
        mask[19], mask[40] = 1, 2
    peer = {
        u: sorted(set(neighbors) - {42}, reverse=pr) for u, neighbors in PORT.items()
    }
    plan = [
        Counter({10: 52, 3: 52}) if u is None else Counter({u: 104})
        for u in {"A": A, "B": B, "null": (None,) * 6}[arm]
    ]
    if insert:
        plan.insert(4, Counter(insert))
    all_words = []
    hands = []
    side = 0
    for funds in plan:
        word = {u: bytearray() for u in U}
        idle = 0
        while idle < 2:
            sent = set()
            idle += 1
            for u in U:
                if u % 2 != side:
                    continue
                for _ in range(min(funds[u], 3)):
                    dest = PORT[u][hand[u]]
                    word[u].append(mask[u] * 8 + hand[u])
                    funds[u] -= 1
                    hand[u] = (hand[u] + 1) % 3
                    sent.add((u, dest))
                    idle = 0
            for v in U:
                for slot, u in enumerate(peer[v]):
                    if (u, v) in sent:
                        funds[v] += 1
                        word[v].append(mask[u] * 8 + 3 + slot)
                        mask[v] |= mask[u]
            side = 1 - side
        assert not +funds
        all_words.append(tuple(bytes(word[u]) for u in U))
        hands.append(tuple(hand.values()))
    return tuple(all_words), tuple(hands)


@lru_cache(None)
def extra(hands, grants):
    """Count receipts by routing the additional units serially from clearance."""
    h = list(hands)
    got = Counter()
    for source in grants:
        u = source
        while u != 42:
            i = U.index(u)
            u = PORT[u][h[i]]
            h[i] = (h[i] + 1) % 3
            if u != 42:
                got[u] += 1
    return tuple(h), got


def allowed(hands, sites, prefix=(), first=0):
    """All multisets in roster order until the first extra endpoint receipt."""
    yield prefix
    for i in range(first, len(sites)):
        seq = prefix + (sites[i],)
        _, got = extra(hands, seq)
        if not ENDS.intersection(got):
            yield from allowed(hands, sites, seq, i)


def budgets(hands, sites):
    additions = list(allowed(hands, sites))
    got = [extra(hands, s)[1] for s in additions]
    return additions, (
        len(additions),
        max(map(len, additions)),
        max(c.total() for c in got),
        max(max(c.values(), default=0) for c in got),
    )


def gaps(states, additions):
    """Interventions between consecutive purchases. Count gaps with a receipt."""
    cases = 0
    maxima = [0] * 6
    for seq in additions:
        for at in product(range(5), repeat=len(seq)):
            if any(u == v and i > j for u, v, i, j in zip(seq, seq[1:], at, at[1:])):
                continue
            cases += 1
            live = Counter()
            covered = 0
            quiet = pairs = each = True
            for t, h in enumerate(states[:-1]):
                # Include all earlier extra grants at this purchase's clearance.
                now, earlier = extra(
                    h, tuple(u for u, k in zip(seq, at, strict=True) if k < t)
                )
                if ENDS.intersection(earlier):
                    each = False
                    if t in (1, 3):
                        pairs = False
                _, got = extra(
                    now, tuple(u for u, k in zip(seq, at, strict=True) if k == t)
                )
                if ENDS.intersection(got):
                    quiet = False
                touched = set(got) - ENDS
                covered += bool(touched)
                live.update(touched)
            for i, ok in enumerate((True, quiet, quiet and pairs, quiet and each)):
                if ok:
                    maxima[i] = max(maxima[i], covered)
            one = max(live.values(), default=0)
            maxima[4] = max(maxima[4], one)
            if quiet and pairs:
                maxima[5] = max(maxima[5], one)
    return cases, tuple(maxima)


def controls(pr, marked, arm, original):
    """One observed receipt at 38 or three redistributed receipts."""

    def counts(rows, i):
        return sum((b & 7) >= 3 for row in rows for b in row[i])

    for seq, touched, more in (((21, 21), {38}, {38}), ((10,), {3, 8, 21}, set())):
        changed, _ = replay(pr, 0, marked, arm, seq)
        assert changed[:4] == original[:4]
        assert {u for i, u in enumerate(U) if counts(changed[4:5], i)} == touched
        for i, u in enumerate(U):
            assert counts(changed, i) - counts(original, i) == int(u in more)
            if u in ENDS:
                assert b"".join(row[i] for row in changed) == b"".join(
                    row[i] for row in original
                )
                assert counts(changed[:6], i) - counts(original[:5], i) == int(
                    u in ({19, 40} if more else {40})
                )
    # One more at 21 than the feasible pair must change an endpoint.
    changed, _ = replay(pr, 0, marked, arm, (21, 21, 21))
    assert any(counts(changed, i) > counts(original, i) for i in (0, 7))


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    raw = decompress((HERE / "words.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    seen = set()
    cuts = {}
    for pr, j, m, arm, words in json.loads(raw):
        assert (pr, j, m, arm) not in seen
        seen.add((pr, j, m, arm))
        ref, states = replay(pr, j, m, arm)
        assert ref == tuple(tuple(map(bytes.fromhex, row)) for row in words)
        if arm != "null":
            assert cuts.setdefault(j, states) == states
            if not j:
                controls(pr, m, arm, ref)
        else:
            assert cuts[j][-1] == states[-1]
    assert seen == set(
        product((False, True), range(17), (False, True), ("A", "B", "null"))
    )
    assert cuts[0][-1] == (0, 0, 0, 2, 0, 1, 0, 1)
    for u in (21, 38, 10):
        assert all(ENDS.intersection(extra(cuts[0][i], (u,))[1]) for i in (1, 4))
    coverage = []
    for j, states in sorted(cuts.items()):
        additions, b = budgets(states[-1], tuple(u for u in U if u not in ENDS))
        _, loose = budgets(states[-1], U)
        cases, g = gaps(states, additions)
        assert (*b, cases, g[2]) == EXPECTED[j]
        assert loose[1] <= 8 and loose[2:] == b[2:]
        assert g[1] <= 4 and g[3] <= 2 and g[4] <= 4 and g[5] <= 3
        if not j:
            assert loose == (60, 6, 1, 1)
            assert g == (3, 3, 2, 0, 3, 1)
            assert set(additions) == {
                (21,) * a + (38,) * b + (10,) * c
                for a, b, c in product(range(3), range(2), range(2))
                if a + b <= 2
            }
        ordered = tuple(g[i] for i in (0, 4, 1, 2, 5, 3))
        coverage.append(ordered)
        print(j, b, loose, cases, ordered)
    assert tuple(map(max, zip(*coverage, strict=True))) == (5, 4, 4, 4, 3, 2)
    print("All 204 records and 34 paired comparisons checked.")


if __name__ == "__main__":
    check()
