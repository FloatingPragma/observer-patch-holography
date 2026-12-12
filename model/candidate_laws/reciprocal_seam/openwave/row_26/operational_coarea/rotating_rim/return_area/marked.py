"""Which owner's incident work survives every spectator variation?"""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import argparse
import json
from math import log

from .....receipts import matches
from ...consensus_code.instrument import CHARGE, load
from .birth import (
    HERE,
    neighbourhood,
    openings,
    ordering,
    release,
    source,
    star_energy,
    stock_banks,
)


def owners(home, peers, outer, close, word):
    sites, bonds = source(home, peers, outer, close, word)
    work = dict.fromkeys([home, *peers], Q(0))
    for (i, j), (w, odd, flux) in zip(bonds, star_energy(sites, bonds), strict=True):
        value = w + odd + flux / 18
        work[i] += value
        if j in work:
            work[j] += value
    return tuple(work.values())


def relative(p, q):
    return float(p) * log(p / q) + float(1 - p) * log((1 - p) / (1 - q))


def tilt(q, banks):
    p0 = q / (7 * (1 - q) + q)
    reference = Q(27, 16) + p0 * Q(245, 16)
    rows = []
    for counts in stock_banks():
        offers = [1 - q, q]
        mass = [
            sum(weights * counts[b] for _, b, _ in book)
            for weights, book in zip(offers, banks, strict=True)
        ]
        p = mass[1] / sum(mass)
        cost = sum(
            weight * counts[word[1]] * work[1]
            for weight, book in zip(offers, banks, strict=True)
            for word, work in book.items()
        ) / sum(mass)
        assert (cost - reference) * 16 / 245 == p - p0
        change = relative(p0, q) - relative(p, q)
        residual = relative(p, p0)
        assert abs(change + residual - float(p - p0) * log(7)) < 1e-14
        rows.append(
            dict(
                y_work=str(cost),
                missing=str(p),
                information_change=round(change, 12),
                penalty=round(residual, 12),
            )
        )
    return dict(pre_birth=str(q), baseline=str(p0), trials=rows)


def panel(home, peers, w):
    outer = neighbourhood(w, home, peers)
    assert {CHARGE[0], CHARGE[4]} == {0} and load(0) == 0 and load(4) == 1
    books = [
        {
            word: owners(home, peers, outer, closed, word)
            for word in openings(2 if closed is None else closed)
        }
        for closed in (None, 0, 2)
    ]
    assert [Counter(row[1] for row in book.values()) for book in books] == [
        {Q(27, 16): 49},
        {Q(17): 7},
        {Q(27, 16): 49},
    ]
    base = books[0][0, 4, 4]
    controls = []
    for word in [(0, 0, 4), (0, 4, 0)]:
        change = [v - u for u, v in zip(base, books[0][word], strict=True)]
        controls.append(list(map(str, change)))
    assert controls == [["33/4", "0", "101/4", "0"], ["33/4", "0", "0", "101/4"]]
    return dict(
        home=home,
        peers=peers,
        work_open_Y_C=[str(next(iter(b.values()))[1]) for b in books],
        counts=list(map(len, books)),
        neutral_changes=controls,
        offers=[tilt(q, books[:2]) for q in (Q(1, 2), Q(31, 256))],
    )


def calculate():
    raw = (HERE / "births.json").read_bytes()
    info = json.loads(raw)
    result = []
    for r in info["rows"]:
        home = r["home"]
        w, priority = release(w_level := {59: 1, 22: 2}[home], home)
        if r["full"]:
            w["enrolled"][:] = True
        slots = ordering(w, home, 0)
        assert slots == r["priorities"]
        result.append(
            dict(
                level=w_level,
                full=r["full"],
                commissioned=panel(home, slots, w),
                archived_priority=panel(home, priority, w),
            )
        )
    return dict(
        source_sha256=sha256(raw).hexdigest(),
        release=info["release"],
        manifests=info["manifests"],
        panels=result,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    result = calculate()
    if p.parse_args().verify:
        assert matches(HERE / "marked.json", result)
        print("Checked all owner work contrasts and finite information changes.")
    else:
        print(json.dumps(result, indent=2))
