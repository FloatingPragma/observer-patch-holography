"""Paired return tests that eliminate an additive delay at each endpoint."""

from . import arrival, clock, recovery

TRIALS = (
    ((20, 22), ((3, 21), (3, 0), (23, 21), (23, 0))),
    ((12, 36), ((3, 10), (3, 1), (11, 10), (11, 1))),
)


def pulse(reverse, delay):
    """Shift the reverse code by the reply delay and remove the repeated launch."""
    running = (0,) * 12
    signals = [(0,) * 3] + [running] * (delay - 1)
    for i, word in enumerate(reverse[: len(reverse) - delay]):
        if not i:
            word = tuple(bit for v in word for bit in (v, 0, 0, 0))
        running = clock.difference(running, word)
        signals.append(running)
    return tuple(signals)


def inspect_pair(batch, d, i, j, reference):
    quiet = batch.book(opening=0, launch=(0, d))
    pair = (1 << i, d ^ (1 << i))
    plain = batch.book(opening=0, launch=pair)
    sent = arrival.inbox(plain[i])
    first = arrival.changed(arrival.inbox(quiet[j]), arrival.inbox(plain[j]))
    assert arrival.inbox(plain[j]) == arrival.predict(batch.near, i, j, d, "cross")
    reverse = arrival.predict(batch.near, j, i, d, "cross")
    frozen = sum(
        next(
            t
            for t, row in enumerate(arrival.predict(batch.near, a, b, d, "static"), 1)
            if any(row)
        )
        for a, b in ((i, j), (j, i))
    )
    receipts = []
    for lag in (0, 1):
        active = batch.book(opening=0, launch=pair, reflector=j, dwell=lag)
        for h in (i, j):
            word = arrival.count(quiet[h])
            assert (
                reference.setdefault(h, word)
                == word
                == arrival.count(plain[h])
                == arrival.count(active[h])
            )
            peers = tuple(arrival.count(active[k])[:9] for k in batch.near[h])
            assert recovery.recover(peers) == word
        heard = arrival.inbox(active[i])
        extra = tuple(clock.difference(x, y) for x, y in zip(heard, sent, strict=True))
        assert extra == pulse(reverse, first + lag)
        back = arrival.changed(sent, heard)
        ticks = clock.ticks(arrival.count(active[i]))
        receipts.append([back, ticks[back] if back < len(ticks) else None])
    assert receipts[1][0] == receipts[0][0] + 1
    return dict(sender=i, reflector=j, first=first, returns=receipts, frozen=frozen)


def compare(batch):
    panels = []
    for marks, pairs in TRIALS:
        ref = {}
        mask = sum(1 << m for m in marks)
        panel = []
        for d in (clock.CENTRES, clock.CENTRES ^ mask):
            rows = []
            for a, b in pairs:
                forward = inspect_pair(batch, d, a, b, ref)
                reverse = inspect_pair(batch, d, b, a, ref)
                assert forward["returns"] == reverse["returns"]
                assert forward["first"] + reverse["first"] == forward["returns"][0][0]
                rows.extend((forward, reverse))
            panel.append(rows)
        shifts = [
            b["returns"][0][1] - a["returns"][0][1] for a, b in zip(*panel, strict=True)
        ]
        contrast = [
            sum(p * q for p, q in zip(shifts[k::2], (1, -1, -1, 1), strict=True))
            for k in (0, 1)
        ]
        panels.append(dict(marks=list(marks), contrast=contrast, observations=panel))
    return batch.receipt(panels)
