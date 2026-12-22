"""Check complete L0 histories against the reports at the two receivers."""

from random import Random

import pytest

from model.candidate_laws.folio import candidate as folio
from model.executable_model.carrier import federation


def test_contacts_and_openings():
    for level in (0, 1, 2):
        peers = folio.contacts(federation(level))
        for i, row in enumerate(peers):
            assert len(set(row)) == 12
            assert all(i in peers[j] for j in row)
            assert sorted((j - i) % 12 for j in row) == [0] * 6 + [1] * 3 + [11] * 3
    ramp, reflection, blank, smaller = map(folio.opening, folio.SEEDS)
    for opening in (ramp, reflection, blank, smaller):
        assert opening == opening[:12] * 80
        assert sum(opening) == 0
    assert reflection[:12] == [ramp[-i] for i in range(12)]
    assert blank[:12:2] == [-28, 14, 0, 0, 0, 14]
    assert smaller[:12:2] == [-24, -6, 24, 0, 0, 6]


def check_receipts(board, pages, opening, seed, reverse):
    """Replay the choices by scanning all balances instead of using the heap."""
    assert pages == folio.deliver(board, pages, 0) == folio.deliver(board, pages, 19)
    accounts = [record for p in pages for record in p["accounts"]]
    q = [record[0] for record in accounts]
    assert q == opening
    outgoing = [[] for _ in q]
    incoming = [[] for _ in pages]
    for page in pages:
        for event in page["sent"]:
            assert event[0] // 12 == page["home"]
            outgoing[event[0]].append(event)
            if len(event) == 7:
                incoming[event[4] // 12].append(event)
    assert incoming == [p["received"] for p in pages]
    names = [words for p in pages for words in p["names"]]
    peers = folio.contacts(board)
    streams = [Random(f"Folio/{seed}/{i}") for i in range(len(q))]
    paid = [0] * len(q)
    seen = [0] * len(q)
    version = [0] * len(q)
    while any(q):
        active = [i for i, balance in enumerate(q) if balance > 0]
        eligible = [i for i in active if i % 12 not in (2, 10)]
        if not eligible:
            least = min(paid[i] for i in active)
            eligible = [i for i in active if paid[i] == least]
        i = (max if reverse else min)(eligible)
        draws = [streams[i].randrange(144 + paid[i]) for _ in range(4)]
        word = sum(2**k for k, ticket in enumerate(draws) if ticket < 144)
        a, b = [t % 12 if t < 144 else -1 for t in draws[:2]]
        version[i] += 1
        expected = [i, version[i], q[i], word]
        j = -1
        if word == 15:
            j = streams[i].choice(peers[i])
            version[j] += 1
            expected += [j, version[j], q[j]]
            paid[i] += 1
            q[i] -= 1
            q[j] += 1
        assert outgoing[i][seen[i]] == expected
        assert names[i][seen[i]] == [word, a, b, int(a == b >= 0), j]
        seen[i] += 1
    assert version == [record[1] for record in accounts]
    assert seen == list(map(len, outgoing)) == list(map(len, names))
    assert sum(seen) > sum(paid) > 0


def test_refusals_payments_and_priority():
    board = federation(0)
    opening = [1, 0, 1, 0, -2, 0, 0, 0, 0, 0, 0, 0] * board.cells
    low = folio.settle(board, opening, seed=23)
    high = folio.settle(board, opening, seed=23, reverse=True)
    check_receipts(board, low, opening, 23, False)
    check_receipts(board, high, opening, 23, True)
    # The local draws agree in these histories. The incident orders differ.
    assert [p["names"] for p in low] == [p["names"] for p in high]
    assert [p["sent"] for p in low] != [p["sent"] for p in high]


def test_empty_and_invalid_preparations():
    board = federation(0)
    empty = [0] * (12 * board.cells)
    pages = folio.settle(board, empty, seed=23)
    assert all(not p["sent"] and not p["received"] for p in pages)
    for invalid in (empty[:-1], [1] + empty[1:], [0.5, -0.5] + empty[2:]):
        with pytest.raises(ValueError):
            folio.settle(board, invalid, seed=23)
    with pytest.raises(ValueError):
        folio.deliver(board, pages[:-1], 0)
    with pytest.raises(ValueError):
        folio.deliver(board, pages, board.cells)
    with pytest.raises(ValueError):
        folio.run(0)
    with pytest.raises(ValueError):
        folio.run(folio.SEEDS[0], level=-1)
