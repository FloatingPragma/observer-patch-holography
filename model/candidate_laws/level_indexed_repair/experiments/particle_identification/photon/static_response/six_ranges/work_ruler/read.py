"""Price both held purchases from the two endpoint notebooks of each transfer."""

from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from predict import BOOKS, forecast, from_survey, load, L  # noqa: E402
from sympy import diag  # noqa: E402


def price(level, mode, targets, source):
    survey = load(f"survey{level}.json.gz")
    data = load(f"{mode}{level}.json.gz")
    sites, chart, hands = (survey[k] for k in ("sites", "chart", "initial"))
    active = sorted(({0, 1, 2, 3, 4, 5} - set(targets)) | {6, 7, 9})
    doors = [
        [sites.index(v) if v in sites else None for v in chart[str(u)][0]]
        for u in sites
    ]
    incoming = [chart[str(u)][1] for u in sites]

    def cost(bid, t):
        assert len(bid) in (2, 3)
        attempts, paid = bid[:-1], bid[-1]
        assert all(a == {"status": 8, "books": {}} for a in attempts)
        side = hands[t]
        u = sites[t]
        v = chart[str(u)][0][side]
        assert paid == {
            "status": 0,
            "books": {
                str(u): f"{side:02x}",
                str(v): f"{3 + chart[str(v)][1].index(u):02x}",
            },
        }
        return len(attempts)

    dark, bids = data["dark"]
    assert dark == {} and [cost(b, t) for b, t in zip(bids, targets, strict=True)] == [
        2,
        2,
    ]
    start = tuple(hands[t] for t in active)
    seen = set()
    receipts = [0, 0]
    for pages, bids in data["shots"]:
        opening = tuple(hands[t] for t in active)
        assert opening not in seen
        seen.add(opening)
        path = BOOKS["path_from_books"](
            pages, source, hands, active, sites, incoming, doors
        )
        for k, (bid, t) in enumerate(zip(bids, targets, strict=True)):
            saving = 2 - cost(bid, t)
            assert saving == int(path[-1] == t)
            receipts[k] += saving
    assert tuple(hands[t] for t in active) == start
    n = len(seen)
    return n, tuple(receipts), tuple(Q(v, n) for v in receipts)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (1, 202):
        predicted, loss, _ = from_survey(level)
        assert loss == (Q(2, 3), Q(2, 3), Q(1), Q(2, 3), Q(1), Q(1))
        both = []
        visits = []
        for mode, targets, source in (("screened", (0, 3), 5), ("exposed", (4, 5), 1)):
            n, counts, rates = price(level, mode, targets, source)
            both.extend(rates)
            visits.append(([str(cost) for cost in counts], str(n)))
            print(level, mode, n, counts, rates)
        assert tuple(both) == predicted
        assert tuple(both) == (Q(3, 8), Q(1, 8), Q(8, 107), Q(21, 107))
        deck = json.loads((HERE / "replay.json").read_text())
        assert deck["id"] == "work-ruler-catcher-prices" and deck["rows"] == [
            "OW-20",
            "OW-26",
        ]
        values = [tuple(v["value"] for v in f["values"]) for f in deck["frames"]]
        assert values == [("15", ", ".join(map(str, loss)))] + [
            (" / ".join(counts), n) for counts, n in visits
        ]
        # Each single switched-off return changes the exposed purchase; the
        # screened control agrees in every comparison, including no returns.
        for changed in ((), (0, 1), (0, 3), (1, 3)):
            control = (L + diag(*(1 - Q(i in changed, 3) for i in range(6)))).inv()
            assert forecast(control, (0, 3), 5) == tuple(both[:2])
            assert forecast(control, (4, 5), 1) != tuple(both[2:])


if __name__ == "__main__":
    main()
