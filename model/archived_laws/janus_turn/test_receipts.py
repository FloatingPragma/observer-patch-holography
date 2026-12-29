"""Janus Turn delivery and mask checks on a small settlement."""

import json

import pytest

from . import law, reader, trial


@pytest.fixture
def data():
    return law.record(0, law.settle(0, 32, order=2))


def test_all_appearances_are_checked(data):
    reader.validate(data)
    first, second = (data["books"][0][r][2] for r in (1, 2))
    # Keep every author and every genuine payload but move one entry early.
    first.append(second.pop(0))
    first.sort()
    with pytest.raises(ValueError, match="opening delivery"):
        reader.counts(data)


def test_closed_receipts_and_unscored_copies(data):
    book = data["books"][0]
    for word in (book[1][2][0][1], book[1][1][0], book[-1][1][0]):
        word[1] ^= 5  # A legal pair of signs with a changed verdict.
        with pytest.raises(ValueError, match="receipt|delivery"):
            reader.counts(data)
        word[1] ^= 5
    book[-1][1].pop()
    with pytest.raises(ValueError, match="receipt"):
        reader.counts(data)


def test_no_truncation_even_if_all_origins_are_present(data):
    for book in data["books"]:
        book.pop()
    with pytest.raises(ValueError, match="final receipt"):
        reader.counts(data)


def test_contacts_and_reader_names(data):
    with pytest.raises(ValueError, match="screen"):
        reader.counts(data, level=1)
    data["near"][0].reverse()
    with pytest.raises(ValueError, match="contact order"):
        reader.counts(data)
    data["near"][0].reverse()
    data["books"][0], data["books"][1] = data["books"][1], data["books"][0]
    with pytest.raises(ValueError, match="opening delivery"):
        reader.counts(data)


def test_mask_uses_contact_order_without_the_envelope(data):
    # Detector control only. Reverse the route and reassign A to preserve
    # every service partner's signed request. Change both sign labels and B.
    near, books = data["near"], data["books"]
    h, r = 0, 2
    before = tuple(reader.first_pages(near, books, h, r))
    old = books[h][r][0]
    new = [-old[0]]
    for i in range(3):
        k = (i + new[0]) % 3
        a = old[1+2*((k-old[0]) % 3)]
        new.extend((a ^ 3, old[2+2*i] ^ 5))
    books[h][r][0] = new
    for j in near[h]:
        books[j][r+1][1][near[j].index(h)] = new
    reader.validate(data)
    assert tuple(reader.first_pages(near, books, h, r)) == before


def test_single_control_checks_collider_exit(data, monkeypatch):
    def failed_run(*args):
        yield json.dumps(data).encode()
        raise ValueError("Collider run failed")

    monkeypatch.setattr(trial, "run", failed_run)
    with pytest.raises(ValueError, match="Collider run failed"):
        trial.control(None, 0)
