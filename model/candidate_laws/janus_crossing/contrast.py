"""Read a shared launch parity from complete local Crossing books."""

from hashlib import sha256
import json
from pathlib import Path

from ..janus import network
from ..janus_carry.reader import parity, reduce_row
from . import arrival, clock, law, reader, trial, paired

RECORD = Path(__file__).with_name("contrast.json")
SWITCH = 166064215997666033664
BASE = clock.CENTRES ^ 8
SENDERS = (74, 76)
RECEIVERS = (13, 16)
TESTS = tuple(1 << j for j in SENDERS)
BOTH = TESTS[0] ^ TESTS[1]
VIEWS = ((13,), (16,), RECEIVERS)


def mixed(i):
    raw = sha256(f"Crossing contrast {i}".encode("ascii")).digest()
    a = int.from_bytes(raw[-10:], "big") & ~BOTH
    return a | ((i & 1) << 74) | ((i >> 1 & 1) << 76)


def prefix(log):
    """Own launch and the received packets. Later own packets follow locally."""
    return ((law.products(log[1].reply)[0],),) + arrival.inbox(log)


def pack(words):
    result = 0
    for word in words:
        for bit in word:
            result = (result << 1) | bit
    return result


def column(streams, homes, t):
    return pack(word for h in homes for word in streams[h][: t + 1])


def calibrate(samples, homes, t):
    """Pivot on records of unit probes. Keep all invisible changes."""
    basis = {}
    hidden = []
    for i, streams in enumerate(samples):
        residue, x = reduce_row(basis, column(streams, homes, t), 1 << i)
        if residue:
            basis[residue.bit_length() - 1] = residue, x
        else:
            hidden.append(x)
    return basis, hidden


def witness(hidden, query):
    return next((x for x in hidden if parity(x & query)), None)


def decode(logs, basis):
    # A nonzero remainder puts the reading outside this calibration.
    streams = {h: prefix(log) for h, log in logs.items()}
    t = len(next(iter(logs.values()))) - 2
    key, x = reduce_row(basis, column(streams, tuple(sorted(logs)), t), 0)
    if key:
        raise ValueError("Uncalibrated reading")
    return parity(x & BOTH)


def shares(samples, t, homes=RECEIVERS, query=BOTH):
    """Write the requested parity as one question on each of two books."""
    left, right = homes
    rows = []
    width = sum(map(len, samples[0][left][: t + 1]))
    for h in (left, right):
        cols = [column(sample, (h,), t) for sample in samples]
        rows.extend(
            sum(((v >> j) & 1) << i for i, v in enumerate(cols)) for j in range(width)
        )
    key, x = reduce_row(paired.span(rows), query, 0)
    if key:
        raise ValueError("The pair is still invisible")
    return x & ((1 << width) - 1), x >> width


def answer(log, mask):
    return parity(pack(prefix(log)) & mask)


def profile(samples, homes):
    ranks = []
    first = [None] * 3
    for t in range(12):
        basis, hidden = calibrate(samples, homes, t)
        ranks.append(len(basis))
        for i, mask in enumerate((BOTH, *TESTS)):
            if first[i] is None and witness(hidden, mask) is None:
                first[i] = t
    return dict(ranks=ranks, first=first)


def model(near, d, mode):
    return [
        {h: ((int(i == h),),) + arrival.predict(near, i, h, d, mode) for h in RECEIVERS}
        for i in range(80)
    ]


def release(batch, a, d):
    books = batch.book(opening=0, launch=(a, a ^ d))
    # Compare every D entry at all homes with the switched and unswitched predictions.
    _, left, right = trial.signals(books)
    original = (BASE,) + reader.free(batch.near, 0, BASE, 10)
    assert clock.difference(left, right) == tuple(x ^ d ^ BASE for x in original)
    return books


def turns(log, channel):
    """Count oblique turns from the last launch page through the given cut."""
    start = channel * 3
    before = log[1].reply[start + 2]
    p = network.pole(before.q, before.w)
    count = 0
    for entry in log[2:]:
        for page in entry.reply[start : start + 3]:
            q = network.pole(page.q, page.w)
            count += int(q not in (p, network.opp[p]))
            p = q
    return count


def twin(first, seed, d, samples, homes, t, query):
    _, hidden = calibrate(samples, homes, t)
    flip = witness(hidden, query)
    assert flip is not None
    batch = trial.Batch(1, seed)
    changed = release(batch, 1 ^ flip, d)
    assert all(first[h][: t + 2] == changed[h][: t + 2] for h in homes)
    assert parity(flip & query)
    return batch.receipt(
        dict(homes=list(homes), position=t, query=hex(query), flip=hex(flip))
    )


def measure(arm):
    d = BASE ^ (SWITCH if arm else 0)
    bank = trial.Batch(1, 14624000 + 1000 * arm)
    singles = []
    for i in range(80):
        books = release(bank, 1 << i, d)
        if i == 0:
            first = books
        singles.append({h: prefix(books[h]) for h in range(80)})
    samples = [{h: s[h] for h in RECEIVERS} for s in singles]
    assert samples == model(bank.near, d, "cross")
    frozen = model(bank.near, d, "static")
    results = []
    readers = []
    twins = []
    for homes in VIEWS:
        row = profile(samples, homes)
        results.append(
            dict(homes=list(homes), observed=row, frozen=profile(frozen, homes))
        )
        t = row["first"][0]
        if t is not None:
            basis, _ = calibrate(samples, homes, t)
            readers.append((homes, t, basis))
        twins.append(
            twin(first, bank.first, d, samples, homes, 11 if t is None else t - 1, BOTH)
        )
    for query in TESTS:
        twins.append(twin(first, bank.first, d, samples, RECEIVERS, 11, query))

    when = results[-1]["observed"]["first"][0]
    questions = shares(samples, when)
    held = trial.Batch(1, 14626000 + 1000 * arm)
    mixtures = []
    correct = [0] * len(readers)
    counts = {str(t): [0] * 4 for t in ([8, 10] if arm else [10])}
    for i in range(32):
        books = release(held, mixed(i), d)
        reported = tuple(law.products(books[h][1].reply)[0] for h in SENDERS)
        mixtures.append(({h: prefix(books[h]) for h in range(80)}, reported))
        for k, (homes, t, basis) in enumerate(readers):
            guess = decode({h: books[h][: t + 2] for h in homes}, basis)
            correct[k] += int(guess == reported[0] ^ reported[1])
        pair = tuple(
            answer(books[h][: when + 2], x)
            for h, x in zip(RECEIVERS, questions, strict=True)
        )
        assert pair[0] ^ pair[1] == reported[0] ^ reported[1]
        for pos, values in counts.items():
            for j, h in enumerate(RECEIVERS):
                for c in (0, 1):
                    values[2 * j + c] += turns(books[h][: int(pos) + 2], c)
    record = dict(
        calibration=bank.receipt(results),
        twins=twins,
        test=held.receipt(dict(correct=correct, turns=counts)),
    )
    return record, singles, mixtures


def run(arm):
    return measure(arm)[0]


if __name__ == "__main__":
    RECORD.write_text(
        json.dumps([run(i) for i in (0, 1)], indent=2) + "\n", encoding="utf-8"
    )
