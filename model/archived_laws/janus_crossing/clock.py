"""Local counters and controlled returns on fresh settlements of Crossing."""

from itertools import accumulate
from operator import xor
from functools import reduce

from . import reader, recovery

CENTRES = sum(1 << j for j in range(3, 80, 4))
REMOTE = sum(1 << j for j in (40, 41, 44, 48, 51, 55, 66, 72, 75))
SPLIT = (0, 1 << 9, 1 << 21, (1 << 9) | (1 << 21))


def local(trace, home):
    return tuple(word >> home & 1 for word in trace)


def difference(a, b):
    return tuple(x ^ y for x, y in zip(a, b, strict=True))


def ticks(word):
    return tuple(
        accumulate(
            (x != y for x, y in zip(word[:-1], word[1:], strict=True)), initial=0
        )
    )


def release(batch, start, d, reflector=None):
    v = 1 << start
    _, a, b = batch.run(opening=0, launch=(v, d ^ v), reflector=reflector)
    return a, difference(a, b)


def one_way(batch):
    receipts = []
    saved = None
    for d in (CENTRES, CENTRES ^ REMOTE):
        for start, end in ((0, 35), (35, 0)):
            a, delta = release(batch, start, d)
            assert a == reader.forecast(batch.near, 0, 1 << start, d, 10)
            assert delta == (d,) + reader.free(batch.near, 0, d, 10)
            trace = local(a, end)
            position = trace.index(1)
            counter = ticks(local(delta, end))
            if saved is None:
                saved = delta
                assert all(ticks(local(delta, h))[-1] == 5 for h in range(80))
            for h in (start, end, *batch.near[start], *batch.near[end]):
                assert local(saved, h) == local(delta, h)
            static = reader.forecast(batch.near, 0, 1 << start, d, 10, "static")
            free = reader.forecast(batch.near, 0, 1 << start, d, 10, "free")
            receipts.append(
                dict(
                    start=start,
                    arrival=position,
                    ticks=counter[position],
                    active=[i for i, x in enumerate(trace) if x],
                    static=local(static, end).index(1),
                    free=local(free, end).index(1),
                )
            )
    return batch.receipt(receipts)


def returns(batch):
    receipts = []
    for mark in SPLIT:
        d = CENTRES ^ mark
        for start, end in ((0, 1), (1, 0)):
            passive, base = release(batch, start, d)
            active, delta = release(batch, start, d, reflector=end)
            assert delta == base
            # A fresh impulse at the receiver enters once, without the
            # repeated initial condition. Its transfer is T(z)/(1+z).
            arrival = local(passive, end).index(1)
            stop = len(passive) - arrival - 2
            reverse = reader.forecast(batch.near, 0, 1 << end, d, stop)
            predicted = (0,) * (arrival + 1) + tuple(accumulate(reverse, xor))
            assert difference(active, passive) == predicted
            observed = difference(local(active, start), local(passive, start))
            back = observed.index(1)
            assert back == 2 * arrival + 1
            receipts.append(
                dict(
                    start=start,
                    mark=mark,
                    arrival=arrival,
                    back=back,
                    ticks=ticks(local(delta, start))[back],
                    sender=list(local(delta, start)),
                    receiver=list(local(delta, end)),
                )
            )
    return receipts


def round_trip(batch):
    first = returns(batch)
    assert first == returns(batch)
    return batch.receipt(first)


def filtered(word):
    """Retrospective estimate with a seven-entry lag, from just one home."""

    def sample(i):
        return word[i if i >= 0 else -1 - i]

    return tuple(
        reduce(xor, (sample(i + s) for s in (-7, -5, -4, -3, -2, 0, 2, 3, 4, 5, 7)))
        for i in range(len(word) - 7)
    )


def project(near, x):
    fast, _ = reader.transfer(near, 0)
    powers = [x]
    for _ in range(7):
        powers.append(reader.apply(fast, powers[-1]))
    return reduce(xor, (powers[k] for k in (0, 1, 2, 4, 7)))


def clocks(batch):

    counts = []
    successes = 0
    for _ in range(8):
        _, a, b = batch.run(opening=0)
        delta = difference(a, b)
        assert recovery.compare(batch.near, delta) == 0
        direct = tuple(project(batch.near, x) for x in delta)
        active = 0
        for h in range(80):
            word = local(delta, h)
            assert recovery.last_two(word[:9]) == word[9:]
            successes += 2
            check = filtered(word)
            assert check == local(direct[:4], h)
            assert (check[0], check[1]) == (check[3], check[2])
            active += check[0] != check[1]
        counts.append(active)
    return batch.receipt(
        dict(active=counts, predicted=successes, recovered=11 * successes // 2)
    )
