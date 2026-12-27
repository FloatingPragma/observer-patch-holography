"""Visible comparison words, precision of the seven pages and destructive controls."""

from collections import Counter
from itertools import permutations, product
from math import sqrt

import pytest

from .. import law, network
from .reflection import read, requests, rows


def pages(p, menu, poles):
    out = []
    for q, k in zip(menu, poles, strict=True):
        x, y = law.reports(p, q, k)
        out.append(law.Page(x, q, y, x * y))
    return out


def test_each_local_frame_and_both_orientations():
    tested = 0
    for triple in permutations(network.ports, 3):
        try:
            menu = requests(*triple)
        except ValueError:
            continue
        tested += 1
        # The pole weights in law.weight are exact integer pairs. Either
        # orientation of the pole axis has the same weight at each slot.
        for q, column in zip(menu, zip(*rows(menu), strict=True), strict=True):
            assert set(column) == set(menu)
            assert all(law.weight(q, k) == law.weight(menu[0], draw)
                       for k, draw in zip(column, menu[:-1], strict=True))
        for p, poles in product(network.ports, rows(menu)):
            assert read(pages(p, menu, poles)) == p
    assert tested == 120


MENU = requests(0, 1, 7)


def test_seam_alphabet_and_signs():
    # A finite check of the pulse map. This does not execute a new law.
    contacts = 0
    for level, (sphere, *_) in enumerate(network.levels()):
        for h, peers in enumerate(sphere.across.tolist()):
            for j in peers:
                contacts += 1
                for word in product(network.ports, (-1, 1)):
                    assert network.transmit(level, h, j, word) == word
    assert contacts == 300
    for p, poles in product(network.ports, rows(MENU)):
        for mask in product((-1, 1), repeat=7):
            oriented = [network.pole(k, sign) for k, sign in zip(poles, mask, strict=True)]
            book = [law.service(1, 0, 4, p, q, k)
                    for q, k in zip(MENU, oriented, strict=True)]
            assert book == pages(p, MENU, oriented)
            assert read(book) == p


def test_hidden_reflection_and_wrong_sign():
    poles = list(rows(MENU))[1]
    flipped = poles[-1:] + poles[1:-1] + poles[:1]
    assert read(pages(4, MENU, flipped)) == 2
    outcomes = Counter()
    for p, ks in product(network.ports, rows(MENU)):
        book = pages(p, MENU, ks)
        for i, page in enumerate(book):
            other = book.copy()
            other[i] = page._replace(x=-page.x, w=-page.w)
            try:
                guessed = read(other)
            except KeyError:
                outcomes["reject"] += 1
            else:
                assert guessed != p
                outcomes["wrong"] += 1
    assert outcomes == {"reject": 304, "wrong": 200}
    with pytest.raises(ValueError, match="Invalid signs"):
        read([book[0]._replace(w=-book[0].w)] + book[1:])


def test_same_one_page_law_with_independent_hidden_draws():
    for p in network.ports:
        rates = Counter()
        for word in product((-1, 1), repeat=7):
            weight = 1
            book = []
            for w, q in zip(word, MENU, strict=True):
                mu = network.side(p, q) * (1 if law.aligned(p, q) else 1/sqrt(5))
                weight *= (1 + w*mu)/2
                book.append(law.Page(w, q, 1, w))
            try:
                guessed = read(book)
            except KeyError:
                rates["reject"] += weight
            else:
                rates["correct" if guessed == p else "wrong"] += weight
        expected = ((0.34310835056, 0.16583592135, 0.49105572809)
                    if law.aligned(p, MENU[0])
                    else (0.22238699101, 0.24511456180, 0.53249844719))
        assert tuple(rates[k] for k in ("correct", "wrong", "reject")) == pytest.approx(
            expected, rel=0, abs=1e-10)
