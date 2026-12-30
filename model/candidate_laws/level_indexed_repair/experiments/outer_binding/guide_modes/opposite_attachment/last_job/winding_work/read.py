"""Verify the signed sales, free releases and registered changes using only the books."""

from collections import Counter
from hashlib import sha256
from itertools import accumulate, pairwise
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
JOB = run_path(str(HERE.parent / "read.py"))
FORECAST_HASH = "bcc61fa631b88bf99901404c993e9a4fe36a7a5f1f72644a17c7383961b2441b"


def oriented_edges(face):
    return set(pairwise((*face, face[0])))


def prices(cut, faces, chart, stock, hands):
    """Read each bill from its six successful sales and matching receipts."""
    sellers = set().union(*faces)
    assert set(map(int, cut["sales"])) == sellers
    second = {}
    for u in sellers:
        bid = cut["sales"][str(u)]
        JOB["sale"](bid, u, chart, stock.copy(), hands.copy(), 6)
        paid = JOB["decode"](bid["books"])[u]
        assert len(paid) == 6 and list(paid[:3]) == list(paid[3:])
        assert set(paid) == {0, 1, 2}
        second[u] = {
            chart[u][0][w]: charge
            for w, charge in zip(
                paid[3:], list(accumulate(bid["fresh"]))[3:], strict=True
            )
        }
    survey = []
    for face in faces:
        prev = sum(second[u][face[i - 1]] for i, u in enumerate(face))
        nxt = sum(second[u][face[(i + 1) % len(face)]] for i, u in enumerate(face))
        survey.append((prev, nxt))
    return survey


def verify_case(n, trial, expected, data, chart, faces):
    stock = Counter(data["residents"])
    stock[data["source"]] += int(n)
    hands = {u: entry[2] for u, entry in chart.items()}
    JOB["balances"](
        JOB["decode"](trial["preparation"]), chart, stock, hands, data["sink"]
    )
    buyer = data["buyer"]
    assert stock[buyer] == 2 and all(s <= 1 for u, s in stock.items() if u != buyer)
    books = JOB["decode"](trial["release"])
    pos = Counter()
    cuts = {}
    receipts = []
    length = 0
    signed = Counter()

    def check(name):
        cut = trial["cuts"][name]
        assert bytes.fromhex(cut["clock_419"]) == books.get(419, b"")[: pos[419]]
        quote = prices(cut, faces, chart, stock, hands)
        contrasts = [a - b for a, b in quote]
        if name == "opening":
            opening.extend(contrasts)
        changes = [z - o for z, o in zip(contrasts, opening, strict=True)]
        assert changes == expected["price_changes"][name], (n, name, changes)
        for changed, face in zip(changes, faces, strict=True):
            assert changed == -3 * sum(
                signed[u, v] - signed[v, u] for u, v in oriented_edges(face)
            )
        cuts[name] = (quote[0], changes)

    opening = []
    check("opening")
    u = buyer
    while u != data["sink"] and stock[u] > 1:
        assert stock[u] == 2
        slot = books[u][pos[u]]
        pos[u] += 1
        assert slot < 3 and slot == hands[u]
        v = chart[u][0][slot]
        stock[u] -= 1
        hands[u] = (slot + 1) % 3
        if v != data["sink"]:
            receipt = books[v][pos[v]]
            assert 3 <= receipt < 6 and chart[v][1][receipt - 3] == u
            pos[v] += 1
            stock[v] += 1
        signed[u, v] += 1
        length += 1
        if v == 419:
            receipts.append([length, u])
            check(f"receipt_{len(receipts)}")
        u = v
    assert all(pos[v] == len(book) for v, book in books.items())
    assert (length, u, receipts) == (
        expected["transfers"],
        expected["catcher"],
        expected["receipts_at_419"],
    )
    check("settled")
    assert cuts.keys() == trial["cuts"].keys() == expected["price_changes"].keys()
    print(
        n,
        length,
        "transfers; central bids",
        [values[0] for values in cuts.values()],
        "terminal change",
        cuts["settled"][1][0],
    )
    return cuts, signed


def verify():
    forecast = (HERE / "forecast.json").read_bytes()
    assert sha256(forecast).hexdigest() == FORECAST_HASH
    predicted = json.loads(forecast)
    new = json.loads(gzip.decompress((HERE / "sales.json.gz").read_bytes()))
    old = json.loads(gzip.decompress((HERE.parent / "level202.json.gz").read_bytes()))
    chart = {int(u): row for u, row in new["chart"].items()}
    faces = predicted["faces"]
    assert faces[0] == [419, 482, 555, 632, 559, 486] and len(faces) == 7
    assert len(set().union(*faces)) == 24
    for i, face in enumerate(faces):
        assert len(set(face)) == len(face) == 6
        assert all(
            v in chart[u][0] and u in chart[v][0] for u, v in oriented_edges(face)
        )
        if i:
            assert set(face) & set(faces[0]) == set(face[:2])
            assert tuple(face[:2][::-1]) == (faces[0][i - 1], faces[0][i % 6])
    assert new["cases"].keys() == predicted["doses"].keys()
    currents = {}
    for n, trial in new["cases"].items():
        if n in old["cases"]:
            assert trial["preparation"] == old["cases"][n]["preparation"]
            assert trial["release"] == old["cases"][n]["release"]
        cuts, flow = verify_case(n, trial, predicted["doses"][n], new, chart, faces)
        currents[n] = flow
        if n in ("354", "653"):
            _, first = cuts["receipt_1"]
            _, second = cuts["receipt_2"]
            assert [b - a for a, b in zip(first, second, strict=True)] == [-18] + [
                3
            ] * 6
            assert cuts["receipt_3"][1] == first
    # Including every traversed edge, the two original complete releases
    # have the same oriented current although the 354 opening takes 16 more steps.
    a, b = currents["354"], currents["355"]
    assert sum(a.values()) - sum(b.values()) == 16
    assert all(a[u, v] - a[v, u] == b[u, v] - b[v, u] for u, v in a.keys() | b.keys())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
