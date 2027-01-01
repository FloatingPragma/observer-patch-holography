"""Follow up the non-singleton prefix cases with extra local intake reports."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from prefix import earlier
from journals import acquire, first_thin
from bisect import bisect_left
import json


def intake(opening, u, word, offset):
    # The first issue delimits a completed intake. Its door is not used.
    senders = []
    while word[offset] & 7 >= 3:
        senders.append(int(opening.priority[u, int(word[offset] & 7)-3]))
        offset += 1
    return senders


def answer(bank, p):
    a, s, cut = bank.a, p['launch'], p['cut']
    assert set(p['paid']) == {513, 1025}
    if len(p['predictions']) == 2:
        # 1025 owes one even if silent elsewhere, so its next intake is
        # aligned. Ada does not pay it. Two other arrivals finance issue 3.
        assert p['balance'][1025] == 1 and p['door'][1025] == 1
        assert list(a.near[1025]).index(0) == 0
        assert int(bank.words(0)[0] & 7) == 0
        incoming = intake(a, 1025, bank.words(1025), cut[1025])
        assert len(incoming) == 2 and 0 not in incoming
        return max(p['predictions']), {1025: [incoming]}

    # Ada's next two issues skip Bea. At least 513 and 1025 will pay,
    # so Ada's very next block will begin with a payment to Bea.
    assert not p['predictions'] and int(bank.words(0)[0] & 7) == 2
    assert list(a.near[0]) == [513, 7, 1025]
    assert p['pays_back'][513] == p['pays_back'][1025] == [True]
    more = {}
    for u in (7, 513, 1025):
        incoming = intake(a, u, bank.words(u), cut[u])
        # If Bea had skipped this opportunity her next intake would
        # already include Ada. Seeing two others alone excludes silence.
        assert (0 in incoming) == (u != 7)
        assert len(incoming) == (2 if u == 7 else 3)
        spend = p['balance'][u] + len(incoming)
        paid = min(3, spend)
        assert (list(a.near[u]).index(0) - p['door'][u]) % 3 < paid
        more[u] = [incoming]
        if u == 7:
            next_group = intake(a, u, bank.words(u), cut[u]+len(incoming)+paid)
            assert 0 in next_group and len(next_group) >= 2
            assert (list(a.near[u]).index(0) - p['door'][u] - paid) % 3 < len(next_group)
            more[u].append(next_group)
        else:
            # The prior balance plus Ada's next payment funds all doors.
            assert spend-paid >= 2
    # The initial two payments and next three put Ada at credit s+4.
    return s + 5 + list(a.priority[0]).index(7), more


def check():
    rows = json.loads(Path(__file__).with_name('prefix.json').read_text())
    resolved = []
    for spec in rows[3:]:
        if len(spec['predictions']) == 1:
            continue
        seed, flipped = spec['seed'], spec['reversed_priority']
        bank = acquire(seed, flipped)
        p = earlier(bank.a, {int(u): iter(bank.words(u)) for u in bank.a.priority[0]},
                    int(bank.words(0)[0] & 7))
        expected, extra = answer(bank, p)
        assert first_thin(bank.words(0)) == p['launch']
        turn = bisect_left(bank.front[1, :bank.credit[7]], p['launch'])+1
        returned = bisect_left(bank.front[0, :bank.credit[0]], turn)+1
        assert returned == expected == spec['observed']
        print(seed, flipped, expected, extra, flush=True)
        resolved.append(expected)
    assert len(resolved) == 8


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    check()
