"""Read both ends of every paid ticket and independently cash the three catchers."""

from collections import Counter
import gzip
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
TARGET = 20
CATCHERS = (23, 27, 115)


def contact_depths(contacts, origin, radius):
    depths = {origin: 0}
    frontier = {origin}
    for k in range(1, radius + 1):
        frontier = {v for u in frontier for v in contacts[str(u)]["doors"]} - depths.keys()
        depths.update(dict.fromkeys(frontier, k))
    return depths


def audit(data):
    contacts = data["contacts"]
    b, c = data["sources"]
    depths = contact_depths(contacts, b, 4)
    assert set(contacts[str(TARGET)]["doors"]) == set(CATCHERS)
    sign = {h: depths[h] - depths[TARGET] for h in CATCHERS}
    assert [depths[h] for h in (27, TARGET, 23, 115)] == [2, 3, 4, 4]

    def ends(ticket):
        payer, payee, put, got, issue, receipt = ticket
        flag, out = divmod(put, 8)
        flag_in, incoming = divmod(got, 8)
        assert flag == flag_in == 0 and 0 <= out < 3 and 3 <= incoming < 6
        u, v = int(payer), int(payee)
        assert contacts[payer]["doors"][out] == v
        assert contacts[payee]["incoming"][incoming - 3] == u
        assert issue >= 1 and receipt >= 1
        return u, v

    def cash(quote, home):
        offer, jobs = quote
        assert offer in (0, 1, 2) and jobs
        assert all(ends(j)[0] == home for j in jobs)
        assert all(j[4] == jobs[0][4] + i for i, j in enumerate(jobs))
        return len(jobs) - offer

    def live(quote, home):
        price, ticket = quote
        assert price in (0, 1)
        u, v = ends(ticket)
        assert u == home
        return u, v

    audits = {}
    assert set(data["rows"]) == {"B", "C"}
    for name, row in data["rows"].items():
        bids = [q[0] for q in row["start"]]
        assert bids == ([1, 2] if name == "B" else [2, 1])
        for h, (_, ticket) in zip((b, c), row["start"], strict=True):
            assert ends(ticket)[0] == h
        assert len(row["pilots"]) == 3
        for offer, ticket in row["pilots"]:
            u, v = ends(ticket)
            assert offer == 1 and u in CATCHERS and v not in (b, c, TARGET)
        results = {}
        for load in (TARGET, 23, 27):
            for kick in (0, 1):
                events = {}
                for timing, book in row["arms"][f"{load}/{kick}"].items():
                    assert timing in ("early", "late") and book["source"] == row["start"]
                    assert cash(book["before"], TARGET) == 0
                    assert cash(book["afterLaunch"], TARGET) == 1
                    assert cash(book["loaded"], TARGET) == 1 + kick
                    assert cash(book["ending"], TARGET) == 0
                    assert book["loaded"] == [0, book["issued"]]
                    live_events = []
                    if load == TARGET:
                        assert book["launch"] is None
                    else:
                        assert live(book["launch"], load) == (load, TARGET)
                        live_events.append(book["launch"][1])
                    if kick:
                        assert live(book["kick"], 115) == (115, TARGET)
                        live_events.append(book["kick"][1])
                    else:
                        assert book["kick"] is None
                    payees = Counter(ends(j)[1] for j in book["issued"])
                    assert set(payees) <= set(CATCHERS)
                    caught = {
                        h: cash(book["caughtAfter"][str(h)], h)
                        - cash(book["caughtBefore"][str(h)], h)
                        for h in CATCHERS
                    }
                    assert all(caught[h] == payees[h] for h in CATCHERS)
                    assert sum(caught.values()) == 1 + kick
                    results[load, kick, timing] = sum(sign[h] * caught[h] for h in CATCHERS)
                    live_events += book["issued"]
                    live(book["guide"], TARGET)
                    live_events.insert(0 if timing == "early" else len(live_events), book["guide"][1])
                    events[timing] = Counter(ends(j) for j in live_events)
                    # Only actual payouts enter this order, including the guide.
                    from_target = [j[4] for j in live_events if int(j[0]) == TARGET]
                    assert from_target == list(range(from_target[0], from_target[0] + len(from_target)))
                assert events["early"] == events["late"]
        for timing in ("late", "early"):
            for kick in (0, 1):
                assert len({results[h, kick, timing] for h in (TARGET, 23, 27)}) == 1
            audits[name, timing] = [results[TARGET, k, timing] for k in (0, 1)]
    assert audits == {("B", "late"): [1, 0], ("C", "late"): [1, 2],
                      ("B", "early"): [-1, 0], ("C", "early"): [1, 0]}
    for timing in ("late", "early"):
        contrasts = [a[1] - a[0] for a in (audits["B", timing], audits["C", timing])]
        print(f"Guide {timing}: B3 {contrasts[0]:+d}, C3 {contrasts[1]:+d}, B minus C {contrasts[0]-contrasts[1]:+d} signed jobs.")
    print("Three cashing stations confirm +1 work from the kick in every arm. Both moving-minus-parked contrasts are zero.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit(json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes())))
