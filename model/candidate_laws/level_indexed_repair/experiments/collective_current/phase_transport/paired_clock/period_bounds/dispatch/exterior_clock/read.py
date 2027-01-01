"""Recover the 14-receipt laboratory's cuts from W, P and Z. No N input."""

from functools import cache

N, W, P, Z = 33358336, 32670721, 33363969, 33358343
LETTERS = "NWPZ"
LEAVES = (W, P, Z)
FIRST_DOOR = (2, 0, 2, 2)
AT_N = (None, 3, 5, 4)
FROM_N = (None, 5, 3, 3)


def move(start, launches):
    """Replay the registered serial service. Each grant runs to one buyer."""
    hands = list(start)
    events = []
    for letter in launches:
        x = LETTERS.index(letter)
        while True:
            k = hands[x]
            hands[x] = (k + 1) % 3
            events.append((x, (FIRST_DOOR[x] + k) % 3))
            if x == 0:
                x = k + 1
                events.append((x, FROM_N[x]))
            elif k == 0:
                events.append((0, AT_N[x]))
                x = 0
            else:
                break
    return tuple(hands), events


def books(events):
    return tuple(bytes(code for i, code in events if i == x) for x in range(4))


BEGIN, COMMISSION = move((0, 0, 0, 0), "W")
OPENING = books(COMMISSION)


def flags(words):
    """One pair of direction bits per leaf, in W,P,Z order."""
    return tuple((w[0] < 3, w[9] >= 3) for w in words)


def choices(bits):
    """Infer both selected donors. There is no menu input."""
    def selected(active):
        hits = [x for x, bit in zip("WPZ", active, strict=True) if bit]
        if len(hits) > 1:
            raise ValueError("Conflicting leaf reports")
        return hits[0] if hits else "N"

    return selected(a for a, _ in bits) + selected(a ^ b for a, b in bits)


@cache
def transition(start, pair):
    """All forecasts for one of nine starts and sixteen possible pairs."""
    d, e = pair
    mid, events = move(start, "".join(x + "NNNNNN" for x in (d, e, e)))
    candidates = [move(mid, restore) for restore in ("NNNNNNN", "NNNNWWW", "NWWWWWW")]
    (end, tail), = [(t, w) for t, w in candidates if sum((0, 2, 1)[h] for h in t[1:]) == 1]
    events += tail
    position = [0] * 4
    receipts = 0
    confirmed = {}
    for x, code in events:
        position[x] += 1
        if x == 0 and code >= 3:
            receipts += 1
            payer = AT_N.index(code)
            if position[payer] >= 10:
                confirmed.setdefault(payer, receipts)
            if receipts == 14:
                break
    assert receipts == 14 and len(confirmed) == 3
    return end, books(events), tuple(position), max(confirmed.values())


def predict(start, bits):
    """One forecast from the preceding decoded state and three direction pairs."""
    pair = choices(bits)
    end, expected, position, informed = transition(start, pair)
    return pair, end, expected, position, informed


def decode(words):
    """Read full tour words as hex or bytes, keyed by leaf ID or ordered W,P,Z."""
    if isinstance(words, dict):
        words = [words[x] if x in words else words[str(x)] for x in LEAVES]
    if len(words) != 3:
        raise ValueError("Need W, P and Z")
    leaves = tuple(bytes.fromhex(w) if isinstance(w, str) else bytes(w) for w in words)
    if not all(w.startswith(prefix) for w, prefix in zip(leaves, OPENING[1:])):
        raise ValueError("Incorrect commissioning")
    state = BEGIN
    counts = tuple(map(len, OPENING))
    result = []
    while any(len(w) > i for w, i in zip(leaves, counts[1:])):
        first = tuple(w[i:i + 10] for w, i in zip(leaves, counts[1:]))
        if any(len(w) != 10 for w in first):
            raise ValueError("Incomplete leaf report")
        pair, state, expected, cut, informed = predict(state, flags(first))
        # Check the three signed words only after forecasting this entire block.
        if not all(w.startswith(v, i) for w, v, i in zip(leaves, expected[1:], counts[1:])):
            raise ValueError(f"Leaf forecast failed at window {len(result) + 1}")
        prior = 2 + 14 * len(result)
        n, w, p, z = (i + k for i, k in zip(counts, cut))
        # Buyers are passive. Each leaf's last paid path to the cut ends
        # with its own most recent issue to N.
        past = [counts[i] + 1 + expected[i].rindex(FIRST_DOOR[i], 0, cut[i])
                for i in (1, 2, 3)]
        counts = tuple(i + len(v) for i, v in zip(counts, expected))
        result.append(dict(pair=pair, report=state, n_receipt=prior + 14,
                           n_position=n, n_issues=n - (prior + 14 - 1),
                           confirmed_by=prior + informed, w=w, p=p, z=z,
                           w_past=past[0], p_past=past[1], z_past=past[2],
                           w_end=counts[1], p_end=counts[2], z_end=counts[3]))
    if not all(len(w) == i for w, i in zip(leaves, counts[1:])):
        raise ValueError("Incomplete final window")
    return result
