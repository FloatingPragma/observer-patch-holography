"""Read the local books, the source signatures and the purchased direction changes."""
from collections import defaultdict
from fractions import Fraction as Q
import gzip
import json
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPTICAL = HERE.parents[1]
RULER = run_path(str(OPTICAL.parents[1] / "recoil/equal_impulse/incoming/common_ruler/read.py"))
X, R, L, U, V, FRESH = 32676889, 32676866, 32676876, 32670739, 32676879, 32676872
ELSE = 32676874
PHASES = U, V, X


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def check_ticket(chart, t):
    u, v, debit, credit, pages = t
    assert set(pages) == {str(u), str(v)} and min(debit, credit) >= 1
    out, inc = (bytes.fromhex(pages[str(site)]) for site in (u, v))
    assert len(out) == len(inc) == 1
    outgoing, incoming = out[0] % 8, inc[0] % 8
    assert outgoing < 3 and 3 <= incoming < 6
    assert out[0] // 8 == inc[0] // 8
    assert chart[str(u)][0][outgoing] == v and chart[str(v)][1][incoming-3] == u
    return out[0] // 8


def port_distance(g, a, b):
    return g[a, a] + g[b, b] - g[a, b] - g[b, a]


def check_meter(book):
    for words in [book["commissioning"], *book["rows"].values()]:
        paid, received = defaultdict(list), defaultdict(list)
        for u, word in words.items():
            for raw in bytes.fromhex(word):
                mask, door = divmod(raw, 8)
                if door < 3:
                    paid[int(u), book["near"][u][door]].append(mask)
                else:
                    received[book["priority"][u][door-3], int(u)].append(mask)
        assert paid == received
    measured, green = RULER["responses"](book)

    def bearings(matrix):
        result = []
        for v in (U, V):
            back = port_distance(matrix, L, X)
            side = port_distance(matrix, L, v)
            dot = (back + side - port_distance(matrix, X, v)) / 2
            assert back > 0 and side > 0 and 0 < dot * dot < back * side and dot > 0
            result.append((dot, back, side))
        return result

    return bearings(measured), bearings(green)


def test_record(row, turns, mode, chart, source, original):
    start = row["start"]
    assert start[str(X)] == original["caught"][str(X)]
    for site in (U, V, L, FRESH):
        assert start[str(site)]["pages"] == {}
    target = {"3": [32677792, 1]} if source == 1 else {"12": [1943, 1]}
    assert start[str(X)]["pages"] == target
    for k, t in enumerate(row["turns"]):
        if k < turns:
            assert t[:2] == [L, PHASES[k]] and check_ticket(chart, t) == 0
        else:
            assert t is None
    ready = row["ready"]
    assert [ready[str(L)][f] for f in ("hand", "stock")] == [turns, 1]
    assert [ready[str(X)][f] for f in ("hand", "stock")] == [0, int(mode != "parked")]
    assert row["collected"] == 2 + int(mode in ("replacement", "parked"))
    expected = ([R, X, L, PHASES[turns]] if mode in ("caught", "replacement")
                else [R, X] if mode == "parked" else [])
    cuts = row["cuts"]
    assert [c["ticket"][:2] for c in cuts] == [list(p) for p in zip(expected, expected[1:])]
    for k, c in enumerate(cuts):
        u, v, debit, credit, _ = c["ticket"]
        reg = c["registers"]
        assert check_ticket(chart, c["ticket"]) == (0 if k == 0 else 15)
        assert reg[str(u)]["debit"] == debit and reg[str(v)]["credit"] == credit
        assert c["active"] == ([v] if reg[str(v)]["stock"] == 2 else [])
        if k == 0:
            assert c["active"] == ([] if mode == "parked" else [X])
        if k == 1:
            assert c["active"] == [L]
        if k == 2:
            assert c["active"] == ([] if v == V else [v])
        if k >= 1:
            assert reg[str(v)]["pages"] == target
    if mode in ("caught", "replacement"):
        assert ready[str(L)]["stock"] == cuts[-1]["registers"][str(L)]["stock"] == 1
        signed = {(X, L): 1, (L, X): -1}
        incoming, outgoing = (signed.get(tuple(c["ticket"][:2]), 0) for c in cuts[1:])
        assert incoming + outgoing == int(turns != 2)
        assert incoming - outgoing == 1 + int(turns == 2)
    if turns == 1 and mode in ("caught", "replacement"):
        q = row["queries"]
        for u in (X, L, V):
            assert q["cleared"][str(u)]["stock"] == 0
            assert q["cleared"][str(u)]["pages"] == target
        for u in (U, FRESH):
            assert q["cleared"][str(u)]["pages"] == {} and q["cleared"][str(u)]["mask"] == 0
        path = [(L, X), (L, U), (V, ELSE), (V, L), (V, FRESH)]
        for (u, v), reply in zip(path, q["replies"], strict=True):
            assert reply["ticket"][:2] == [u, v] and check_ticket(chart, reply["ticket"]) == 15
            assert reply["receiver"]["pages"] == target
        for u in (U, FRESH):
            assert q["final"][str(u)]["pages"] == target
        assert q["collected"] == row["collected"] + 3 + len(path)


def main():
    archive = load(HERE / "books.json.gz")
    authors = load(OPTICAL / "two_analysers/originals/books.json.gz")
    optics = load(OPTICAL / "two_analysers/books.json.gz")
    assert len(archive) == 8
    results = defaultdict(list)
    ideals = {}
    for sense in (-1, 1):
        # Include all earlier donors, analyzers and the full original flight.
        head = [authors[f"{sense}/{source}"]["head"] for source in (1, 13)]
        assert head[0] != head[1]
        def contacts(books):
            return {u: bytes(word % 8 for word in bytes.fromhex(t)) for u, t in books.items()}
        assert contacts(head[0]) == contacts(head[1])
    for width in (3, 4):
        for sense in (-1, 1):
            source_rows = []
            for source in (1, 13):
                key = f"{width}/{sense}/{source}"
                entry = archive[key]
                original = authors[f"{sense}/{source}"]
                assert original["arms"]["release"]["end"][str(L)]["pages"] == original["caught"][str(X)]["pages"]
                assert original["caught"][str(X)]["mask"] == 15
                other = 13 if source == 1 else 1
                assert optics[f"{sense}/{source}"]["rows"]["3/12"]["work"] == optics[f"{sense}/{other}"]["rows"]["3/12"]["work"]
                rows = entry["rows"]
                assert len(rows) == 12
                for turns in range(3):
                    for mode in ("caught", "replacement", "parked", "off"):
                        row = rows[f"{turns}/{mode}"]
                        test_record(row, turns, mode, entry["chart"], source, original)
                        if mode == "replacement":
                            hit = rows[f"{turns}/caught"]
                            assert hit["cuts"] == row["cuts"]
                            if turns == 1:
                                assert hit["queries"]["replies"] == row["queries"]["replies"]
                    if entry["ranges"]:
                        for radius, book in entry["ranges"][str(turns)].items():
                            assert book["stock"][str(L)] == 2 and book["hand"][str(L)] == turns
                            measured, ideal = check_meter(book)
                            if radius in ideals:
                                assert ideal == ideals[radius]
                            ideals[radius] = ideal
                            for k, (dot, back, side) in enumerate(measured):
                                results[radius, k].append(dot * dot / (back * side))
                source_rows.append(rows)
                assert rows == archive[f"{7-width}/{sense}/{source}"]["rows"]
            for k in source_rows[0]:
                a, b = [r[k] for r in source_rows]
                assert [c["ticket"] for c in a["cuts"]] == [c["ticket"] for c in b["cuts"]]
                assert [c["active"] for c in a["cuts"]] == [c["active"] for c in b["cuts"]]
    for radius, geom in sorted(ideals.items()):
        expected = ([(Q(2,9), Q(5,9), Q(5,9))] * 2 if radius == "1" else
                    [(Q(20,99), Q(425,693), Q(59,99)), (Q(128,693), Q(425,693), Q(425,693))])
        assert geom == expected
        print("Aperture", radius, "exact (dot, back², side²)", [[str(v) for v in r] for r in geom])
        for k, v in enumerate((U, V)):
            cos2 = results[radius, k]
            assert len(cos2) == 6
            expected_high = Q(66049, 410881) if radius == "1" else (Q(54289,486416), Q(3721,40804))[k]
            assert max(cos2) == expected_high
            print("Side", v, "squared outward cosine extrema", min(cos2), max(cos2),
                  "reaction factor >=", sqrt(1-max(cos2)))
    print("All 96 mounted controls, source and work calibrations, coast and cleared-source replies verified.")


if __name__ == "__main__":
    assert __debug__
    main()
