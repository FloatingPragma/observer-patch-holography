"""Read the incoming record at an observer, before its own product is written."""

from itertools import chain, combinations

from . import clock, law, reader

SOURCES = (0, 379571736700643752411232, 47315939091563469078624, 1771247771824257236992)


def inbox(book):
    # The final receipt at position eleven has no further authored response.
    return tuple(
        tuple(
            chain.from_iterable(
                law.packet(word, launch=t == 1) for _, word in entry.received
            )
        )
        for t, entry in enumerate(book[2:], 1)
    )


def count(book):
    return tuple(a ^ b for a, b in (law.products(entry.reply) for entry in book[1:-1]))


def changed(a, b):
    return next(t for t, (x, y) in enumerate(zip(a, b, strict=True), 1) if x != y)


def dwell(batch):
    receipts = []
    for d in (clock.CENTRES, clock.CENTRES ^ clock.SPLIT[-1]):
        for i, j in ((0, 1), (1, 0)):
            silent = batch.book(opening=0, launch=(0, d))
            launch = (1 << i, d ^ (1 << i))
            plain = batch.book(opening=0, launch=launch)
            assert all(not any(row) for row in inbox(silent[j]))
            initial = changed(inbox(silent[j]), inbox(plain[j]))
            for lag in (0, 1):
                echo = batch.book(opening=0, launch=launch, reflector=j, dwell=lag)
                for h in (i, j):
                    assert count(silent[h]) == count(plain[h]) == count(echo[h])
                back = changed(inbox(plain[i]), inbox(echo[i]))
                receipts.append([initial, back, clock.ticks(count(echo[i]))[back]])
    return batch.receipt(receipts)


def predict(near, i, j, d, mode):
    """Expand the incoming comparison using A and the difference, without any pages."""
    a = reader.forecast(near, 0, 1 << i, d, 10, mode)
    diff = (d,) * 11 if mode == "static" else (d,) + reader.free(near, 0, d, 10)
    incoming = []
    for t in range(11):
        bits = []
        for centre in near[j]:
            bits.append(a[t] >> centre & 1)
            if t == 0:
                continue
            for recipient in near[centre]:
                others = [centre] + [k for k in near[centre] if k != recipient]
                bit = 0
                for p, q in combinations(others, 2):
                    for r in range(t):
                        bit ^= ((a[r] >> p) & (diff[t - 1 - r] >> q)) & 1
                        bit ^= ((a[r] >> q) & (diff[t - 1 - r] >> p)) & 1
                bits.append(bit)
        incoming.append(tuple(bits))
    return tuple(incoming)


def front(batch):
    receipts = []
    baseline = None
    for extra in SOURCES:
        d = clock.CENTRES ^ extra
        for i, j in ((0, 29), (29, 0)):
            silent = batch.book(opening=0, launch=(0, d))
            probe = batch.book(opening=0, launch=(1 << i, d ^ (1 << i)))
            observed = inbox(probe[j])
            quiet = inbox(silent[j])
            assert all(not any(row) for row in quiet)
            assert observed == predict(batch.near, i, j, d, "cross")
            frozen = predict(batch.near, i, j, d, "static")
            if baseline is None:
                baseline = silent
            group = {i, j}
            for _ in range(1 if extra == SOURCES[-1] else 2):
                group.update({k for h in group for k in batch.near[h]})
            assert not any(extra >> h & 1 for h in group)
            for h in group:
                assert count(baseline[h]) == count(silent[h]) == count(probe[h])
            arrival = changed(quiet, observed)
            receipts.append(
                dict(
                    start=i,
                    arrival=arrival,
                    ticks=clock.ticks(count(probe[j]))[arrival],
                    static=changed(quiet, frozen),
                    different=sum(
                        x != y
                        for x, y in zip(
                            chain.from_iterable(observed),
                            chain.from_iterable(frozen),
                            strict=True,
                        )
                    ),
                )
            )
    return batch.receipt(receipts)
