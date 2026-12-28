"""Passive reports on a single isolated unit. No report changes a payment."""

from collections import Counter

from ... import Settlement, advance_reserved, prepare, reserve
from .acquire import clear, registration


def setup(seed):
    base = prepare(level=1, seed=seed, stock=4, placement=1, reverse_priority=False)
    mesh, physical = registration(base, 98, 105)
    return base, physical, Settlement(mesh).advance()


def calibration(parent):
    """Use only the last issued doors of the two readers."""

    def last(i):
        return next(int(w) % 8 for w in reversed(parent.words(i)) if w % 8 < 3)

    return last(0), last(parent.a.bea)


class Monitor:
    """One local comparison at 105 and a cumulative flag carried on payments."""

    def __init__(self):
        self.returned = False
        self.flag = False
        self.prefix = []
        self.latest_103 = None

    def payment(self, payer, payee, word, receipt):
        if payer == 105:
            if not self.returned:
                self.flag = True
            self.returned = False
        if payer == 103:
            self.latest_103 = word % 8
        if payee == 105:
            self.returned = payer == 68
        if payer == 98:
            self.prefix.append(word)
        if payee == 98:
            self.prefix.append(receipt)

    def predict(self):
        if self.prefix != [252, 248, 253]:
            return None
        # The second output is a separate proposed report of the latest
        # payment by 103, carried forward by the only moving unit.
        return (2 if self.flag else 3), self.latest_103 == 2


def trial(base, physical, parent, donor, *, live, trace=None):
    """Stop the reader at the prefix. In live mode stop the service there too."""
    grant = int(physical[donor])
    child = reserve(parent, [grant])
    advance_reserved(child, [grant], limit=1 if live else -1)
    at = child.start[:-1] + parent.credit + parent.debit

    def end(h):
        return child.start[h] + child.credit[h] + child.debit[h]

    def read(h):
        assert at[h] < end(h)
        x = int(child.tape[at[h]])
        at[h] += 1
        return x

    def transfer(payer):
        u = int(physical[payer])
        if live and at[u] == end(u):
            advance_reserved(child, limit=1)
        word = read(u)
        assert word % 8 < 3
        payee = int(base.near[payer, word % 8])
        if payee == base.sink:
            return payee, word, None
        receipt = read(int(physical[payee]))
        assert 3 <= receipt % 8 <= 5 and receipt // 8 == word // 8
        assert base.priority[payee, receipt % 8 - 3] == payer
        return payee, word, receipt

    reader = Monitor()
    # The acquisition harness matches tickets. The reader gets only the
    # actual contacts. The grant address is never provided to predict().
    payer = donor
    while len(reader.prefix) < 3:
        payee, word, receipt = transfer(payer)
        if receipt is None:
            break
        reader.payment(payer, payee, word, receipt)
        payer = payee

    frozen = reader.predict()
    if frozen is not None and live:
        assert (
            child.credit[0] == parent.credit[0] + 2
            and child.debit[0] == parent.debit[0] + 1
        )
    if trace is not None and frozen is not None:
        # Audit the route after freezing. Stop at the next receipt or collection.
        assert payer == 98
        while True:
            payee, _, _ = transfer(payer)
            if payee == base.sink:
                break
            trace.append(payee)
            if payee == 98:
                break
            payer = payee
    if live:
        advance_reserved(child)
    assert child.settled
    words = child.words(0)[len(parent.words(0)) :].tobytes()
    assert words.startswith(bytes.fromhex("fcf8fd")) == (frozen is not None)
    if frozen is None:
        return None
    flag_answer, direct = frozen
    first = int(parent.credit[0])
    offset = int(parent.credit[parent.a.bea])
    marks = [int(x) - offset for x in child.front[0, first : int(child.credit[0])]]
    actual = marks[2] if len(marks) > 2 else None
    if direct:
        assert actual == marks[1]
        assert 3 <= words[4] % 8 <= 5
        assert child.a.priority[0, words[4] % 8 - 3] == physical[103]
    return marks[1], flag_answer, actual, direct


def sweep(seed, repetitions):
    base, physical, cold = setup(seed)
    match = calibration(setup(1477)[2])
    tally = Counter()
    errors = []
    for earlier in range(158):
        parent = cold
        for _ in range(repetitions):
            parent = clear(parent, [int(physical[earlier])])
        if calibration(parent) != match:
            continue
        tally["openings"] += 1
        for donor in range(158):
            answers = trial(base, physical, parent, donor, live=False)
            if answers is None:
                continue
            report, flag, actual, direct = answers
            tally["admitted"] += 1
            tally["report"] += actual == (3 if report < 2 else 2)
            tally["flag"] += actual == flag
            tally["direct"] += direct
            if actual != flag:
                errors.append([earlier, donor, report, flag, actual])
    return dict(tally, errors=errors)


def challenge():
    """Repeat one hit and one miss with native stepping and a scalar cold replay."""
    import numpy as np

    from ...reference import run

    cases = []
    for seed, earlier, donor, wanted in [(1477, 1, 37, 2), (1479, 109, 110, 3)]:
        base, physical, cold = setup(seed)
        for k, r in run(cold.a).items():
            assert np.array_equal(getattr(cold, k), r), k
        parent = clear(cold, [int(physical[earlier])])
        assert calibration(parent) == (2, 2)
        trace = []
        result = trial(base, physical, parent, donor, live=True, trace=trace)
        assert result[:3] == (2, 2, wanted)
        if wanted == 2:
            assert trace == [103, 98]
        else:
            assert trace[:3] == [103, 96, 35] and 105 in trace and trace[-1] == 98
        cases.append(result)
    return cases
