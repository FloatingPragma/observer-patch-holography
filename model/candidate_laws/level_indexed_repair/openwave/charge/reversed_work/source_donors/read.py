"""Decode both books, local clock ordinals, funded bids and crossed controls."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[3] / "experiments/particle_identification/photon/charged_target/converted_pair"
OLD = run_path(str(SOURCE / "rest_probe/read.py"))
load, peers, inbound = (OLD[k] for k in ("load", "peers", "inbound"))
R, X, L, W, K, P, D = 32676866, 32676889, 32676876, 32670739, 32676879, 32676871, 32676894


def optical(sense, caught, observed):
    if not caught:
        return {u: "" for u in observed}, 0
    old = load(SOURCE / "opened_x.json.gz")["flights"][f"{sense}/flight/{X}"]
    path = load(SOURCE / "paired_star.json.gz")["trials"][f"{sense}/flight"]
    u, v, a, b = old["pay"]
    assert (u, v) == (D, X) and old["source"] == 1940
    raw = bytes.fromhex(path["prefixes"]["at_D"]) + bytes((a, b))
    route = OLD["decode_prefix"](raw.hex(), old["source"])
    books = {u: bytearray() for u in observed}
    for j, (u, v) in enumerate(zip(route, route[1:])):
        if u in books:
            books[u].append(raw[2 * j])
        if v in books:
            books[v].append(raw[2 * j + 1])
    assert len(books[X]) == 1 and len(route) - 1 in (5167, 5169)
    return {u: words.hex() for u, words in books.items()}, len(route) - 1


def parts(row):
    opening = {int(u): bytes.fromhex(book) for u, book in row["opening"].items()}
    words = defaultdict(bytearray)
    sections = {}
    start = 0
    for phase in ("origin_control", "prepare", "sign", "buyer", "response", "donors", "exterior"):
        end = row["stages"][phase]
        assert start <= end <= len(row["steps"])
        section = row["steps"][start:end]
        for event, u, *args in section:
            ordinal = len(opening[u]) + len(words[u])
            if event in ("refused", "grant"):
                assert args == [ordinal]
            else:
                v, a, b, mark, received = args
                assert event == "paid" and peers(u)[a] == v and 0 <= a < 3
                assert b == 3 + inbound(v).index(u)
                assert mark == ordinal + 1
                assert received == len(opening[v]) + len(words[v]) + 1
                words[u].append(a)
                words[v].append(b)
        sections[phase] = section
        start = end
    assert start == len(row["steps"])
    assert {str(u): b.hex() for u, b in words.items() if b} == row["books"]
    return sections


def jobs(trace):
    return [(e[1], e[2]) for e in trace if e[0] == "paid"]


def grants(trace):
    return [e[1] for e in trace if e[0] == "grant"]


def priced(trace):
    """Every purchased job either cleared on the free offer or failed before a single grant."""
    cost, pos = 0, 0
    while pos < len(trace):
        e = trace[pos]
        if e[0] == "refused":
            kind, u, mark = trace[pos + 1]
            assert [u, mark] == e[1:] and kind == "grant"
            cost += 1
            pos += 2
            assert trace[pos][1] == u
        assert trace[pos][0] == "paid"
        pos += 1
    return cost


def predicted(sign, order, delivered):
    """Forecast the basket prices without reading either priced basket or the response."""
    source, target = (L, W) if sign == "+" else (W, L)
    # Each source's first bid independently fails on zero and clears on one grant.
    # Paying the signed bond leaves the funded issuer with one and its peer with two.
    balance = {source: 1, target: 2, K: 0}
    ready = {L: peers(L).index(W), W: peers(W).index(L)}
    ready[source] = (ready[source] + 1) % 3
    balance[L] += int(delivered)
    for u in ([L, W] if order == "LW" else [W, L]):
        if balance[u] >= 2:
            v = peers(u)[ready[u]]
            balance[u] -= 1
            if v in balance:
                balance[v] += 1
    # Three L issues require 4-hL external grants. W gains one during those
    # issues and then needs 3-hW. K gains one during the same basket.
    assert 1 <= balance[L] <= 3 and 1 <= balance[W] <= 3 and 0 <= balance[K] <= 1
    return 7 - balance[L] - balance[W], 3 - balance[K]


def check():
    rows = load(HERE / "books.json.gz")
    results = {}
    keys = list(product((-1, 1), ("blank", "caught", "held", "substitute"), ("+", "-"), ("LW", "WL")))
    assert set(rows) == {f"{s}/{a}/{p}/{o}" for s, a, p, o in keys}
    reference = {}
    for sense, arm, sign, order in keys:
        row = rows[f"{sense}/{arm}/{sign}/{order}"]
        caught = arm in ("caught", "held")
        cache_key = sense, caught
        if cache_key not in reference:
            reference[cache_key] = optical(sense, caught, set(map(int, row["opening"])))
        old, n = reference[cache_key]
        assert {int(u): b for u, b in row["opening"].items()} == old
        assert n == row["opticalIssues"] == row["opticalReceipts"]
        z = parts(row)
        assert grants(z["origin_control"]) == ([X] if arm == "substitute" else [])
        assert not jobs(z["origin_control"])
        assert grants(z["prepare"]) == [L, W, W]
        assert jobs(z["prepare"]) == [(W, 32670748), (W, 32670742)]
        assert priced(z["prepare"][1:]) == 2
        sign_edge = (L, W) if sign == "+" else (W, L)
        assert jobs(z["sign"]) == [sign_edge] and priced(z["sign"]) == 1
        released = arm in ("caught", "substitute")
        buyer = z["buyer"]
        assert jobs(buyer) == [(R, X)] + ([(X, L)] if released else []) + [(R, P)]
        assert priced(buyer[:3]) == priced(buyer[-3:]) == 1
        assert buyer[:3][-1][1:3] == [R, X] and buyer[-1][1:3] == [R, P]
        middle = buyer[3:-3]
        if arm == "held":
            assert not middle
        else:
            assert len(middle) == 1 and middle[0][:2] == ["paid" if released else "refused", X]
        assert [e[1] for e in z["response"]] == ([L, W] if order == "LW" else [W, L])
        assert all(e[0] in ("refused", "paid") for e in z["response"])
        assert Counter(jobs(z["donors"])) == Counter((u, v) for u in (L, W) for v in peers(u))
        assert Counter(jobs(z["exterior"])) == Counter((K, v) for v in peers(K))
        prices = priced(z["donors"]), priced(z["exterior"])
        results[sense, arm, sign, order] = prices
    # The calibration blank has no K payment during the unfunded opportunities.
    # Its later basket gives K one receipt and its own three jobs cost three
    # grants. These receipts fix K's earlier balance at zero. No reversed-order
    # book or caught trial is used to calibrate the forecast.
    training = parts(rows["1/blank/-/LW"])
    assert all(v != K for u, v in jobs(training["response"]))
    assert sum(v == K for u, v in jobs(training["donors"])) == 1
    assert priced(training["exterior"]) == 3
    for (sense, arm, sign, order), prices in results.items():
        assert prices == predicted(sign, order, arm in ("caught", "substitute"))
    for sense, sign, order in product((-1, 1), ("+", "-"), ("LW", "WL")):
        blank, caught, held, sub = [results[sense, a, sign, order] for a in ("blank", "caught", "held", "substitute")]
        assert caught == sub and blank == held
        for first, other in (("caught", "substitute"), ("blank", "held")):
            a, b = [parts(rows[f"{sense}/{name}/{sign}/{order}"]) for name in (first, other)]
            for stage in ("sign", "buyer", "response", "donors", "exterior"):
                assert jobs(a[stage]) == jobs(b[stage])
                assert grants(a[stage]) == grants(b[stage])
        near, far = (a - b for a, b in zip(blank, caught, strict=True))
        assert near + far == 1
        exported = sign == "+" and order == "LW"
        assert (near, far) == (int(not exported), int(exported))
        print(f"{sense:+} {order} {sign}  donors, K  blank {blank}, caught {caught}")
    odds = []
    for order in ("LW", "WL"):
        plus, minus = (results[1, "blank", s, order][0] - results[1, "caught", s, order][0] for s in ("+", "-"))
        odds.append(Fraction(plus - minus, 2))
    assert odds == [Fraction(-1, 2), Fraction(0)]
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "signed-source-work"
    cells = [[c["value"] for c in f["values"]] for f in deck["frames"]]
    def pair(order, sign, i):
        return " / ".join(str(results[1, arm, sign, order][i]) for arm in ("blank", "caught"))
    assert cells[0] == ["1", "1 grant"]
    assert cells[1] == [pair("LW", "+", 0), pair("LW", "-", 0),
                        ", ".join(pair("LW", s, 1) for s in ("+", "-"))]
    assert cells[2] == [pair("WL", "+", 0), pair("WL", "-", 0), "1 grant"]
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
