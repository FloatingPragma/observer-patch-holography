"""Read the tagged return and each independent clock at P on the same journal."""

from bisect import bisect_right
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DATES = run_path(str(HERE / "dates.py"))
P = DATES["P"]


def one_price(trials, chart, home):
    assert all(not trial for trial in trials[:-1])
    paid = {int(h): bytes.fromhex(v) for h, v in trials[-1].items()}
    (outgoing,) = paid[home]
    assert outgoing % 8 < 3
    other = chart[home][0][outgoing % 8]
    (incoming,) = paid[other]
    assert set(paid) == {home, other}
    assert incoming // 8 == outgoing // 8
    assert incoming % 8 == 3 + chart[other][1].index(home)
    return len(trials) - 1


def side(shot, chart, n, source):
    pages = {int(h): bytes.fromhex(book) for h, book in shot["words"].items()}
    y, p, o = 199, 12, 208
    c = source

    def receipt(home, sender, bit=0):
        return P["payments"](pages[home], 3 + chart[home][1].index(sender), bit)

    def issue(home, dest, bit=0):
        return P["payments"](pages[home], chart[home][0].index(dest), bit)

    # This validates signatures of every transfer with two enrolled ends.
    bound, span, stride, _, _ = P["read"](shot, chart, n)
    assert span == n - 2 and stride == 1
    arrivals = receipt(p, y, 16)
    assert len(arrivals) == len(issue(y, p, 16)) == n
    stamps = {}
    for donor in (15, 25):
        pilot = receipt(p, donor)
        labels = [bisect_right(pilot, j) for j in arrivals]
        assert all(v - u in (0, 1) for u, v in pairwise([0, *labels]))
        assert labels[-1] == len(pilot) == len(issue(donor, p))
        if shot["donor"] == donor:
            assert labels == list(range(1, n + 1))
        stamps[donor] = labels
    opening, closing = [
        one_price(shot[k], chart, c) for k in ("openingSource", "closingSource")
    ]
    assert opening in (1, 2) and closing == 1
    # Opening native service costs 2-stock in this range. Verify the account
    # balance against the independent closing bid. C itself received no grant.
    stock = 2 - opening
    holdings = []
    for w in pages[c]:
        stock += 1 if w % 8 >= 3 else -1
        assert stock >= 0
        holdings.append(stock)
    assert c not in map(int, shot["fund"]) and max(0, 2 - stock) == closing
    # O received the marked Y reply, then issued its next payment to C.
    # Identify that receipt on C's own book; the final relay is outside the cut.
    replies = receipt(o, y, 16)
    sends, hears = issue(o, c), receipt(c, o)
    indices = [bisect_right(sends, j) for j in replies]
    assert len(replies) == n and len(hears) == len(sends) == n
    assert indices == list(range(1, n + 1))
    matched = [holdings[hears[i]] for i in indices[:-1]]
    assert min(matched) >= 2
    return stamps, opening, bound


def main():
    old = P["load"](HERE.parent / "echo-202-1025.json.gz")
    # Register C by the identified source on O's original signed exit.
    setup = P["load"](DATES["CONTROL"].parent.parent / "books.json.gz")["14"]
    runs = {}
    for n in (513, 1025):
        data = P["load"](HERE / f"side-{n}.json.gz")
        assert data["chart"] == old["chart"]
        chart = {int(h): row for h, row in data["chart"].items()}
        for name, case in data["cases"].items():
            guide, occupied = name.split("/")
            c, _, _, _, outside = setup["trials"][guide][occupied]["members"]
            assert case["ids"][2] == outside
            exit_index = setup["roster"][str(outside)]["doors"].index(c)
            source = chart[208][0][exit_index]
            assert source == 185
            for shot in case["pulses"]:
                donor = shot["donor"]
                core = {12, 197, 199, 201, 202, 208}
                assert {int(h): g for h, g in shot["fund"].items()} == dict.fromkeys(
                    core | ({donor} if donor else set()), 3090
                )
                if n == 1025 and donor is None:
                    (previous,) = old["cases"][name]["pulses"]
                    assert all(
                        shot["words"][h] == v for h, v in previous["words"].items()
                    )
                if n == 1025:
                    prefix = runs[513, name, donor][0]
                    assert all(
                        shot["words"][h].startswith(v) for h, v in prefix.items()
                    )
                stamps, price, _ = side(shot, chart, n, source)
                assert price == 2 - int(occupied)
                runs[n, name, donor] = shot["words"], stamps
        for donor in (None, 25, 15):
            for guide in ("ring", "bypass"):
                prices = [runs[n, f"{guide}/{k}", donor][1][25] for k in (0, 1)]
                deltas = [b - a for a, b in zip(*prices, strict=True)]
                earliest = next((j for j, d in enumerate(deltas, 1) if d), None)
                expected = {
                    "ring": {None: (857, 18), 25: (None, 0), 15: (884, 18)},
                    "bypass": {None: (947, 0), 25: (None, 0), 15: (978, 0)},
                }
                decision = expected[guide][donor] if n == 1025 else (None, 0)
                assert (earliest, deltas[-1]) == decision
                print(
                    n,
                    guide,
                    "extra donor",
                    donor,
                    "P's last donor-25 count",
                    prices[0][-1],
                    prices[1][-1],
                    "first divergence",
                    earliest,
                )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
