"""Buy the six-range work comparison again on the clocked experiment's cold openings.

Before purchasing: select the three near 0→1/2/3 direct/native/1/now openings
and *all* near 0→5 divided/native/2/now returning circuit openings from the
archived experiments. Freeze their ring hands, occupied stations and clock
priming before the motors receive funding. On independent copies give 96
grants to either named endpoint, leave a third copy dark, and clear the
ordinary repair completely. Motor residents respond normally to any deposits,
but receive no purchased drive. Verify endpoint issues against neighbouring
receipt pages and measure D²=[C(A|A)+C(B|B)−C(A|B)−C(B|A)]/288.
Compare the measured numerators across the seven openings on each level,
to the original work purchases and to the caller's original elapsed ticks.
Run a complete Level 1 sphere and two physical Level 202 collars. This tests
the original mounted startup, prior to the clocks' first drive, not their state
midway through an active flight.
"""

from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "read.py"))
BOOKS = HERE / "matched_work.json.gz"


def enrol(level):
    panels = {}
    for filename, mode in (
        (f"books{level}.json.gz", "direct/native/1/now"),
        (f"circuits{level}.json.gz", "third/native/2/now"),
    ):
        archive = READER["archive"](HERE / filename)
        for key, panel in archive["panels"].items():
            if (
                mode.startswith("direct")
                and key in {f"near/0/{b}" for b in (1, 2, 3)}
                or mode.startswith("third")
                and key.startswith("near/0/5/")
            ):
                panels[key] = (panel, mode, archive)
    assert len(panels) == 7
    return panels


def acquire(level, width):
    import numpy as np

    driver = run_path(str(HERE / "acquire.py"))
    service = driver["SERVICE"]
    mesh, ids, original = driver["BENCH"]["mount"](level, width)
    loc = [ids[u] for u in original["sites"]]
    ring = loc[:6]

    def physical(u):
        if u == mesh.sink or u < 0:
            return -1
        return int(2 * int(mesh.names[u // 2]) + u % 2) if level == 202 else int(u)

    groups, chart = {}, {}
    for key, (panel, mode, _) in enrol(level).items():
        a, b = map(int, key.split("/")[1:3])
        gear = mode.split("/")[0]
        meters = driver["mount_meters"](mesh, ring, a, b, divided=(gear == "third"))
        assert [[physical(idx) for idx in c] for c in meters.clocks] == panel["runs"][
            mode
        ]["clocks"]
        stock = np.zeros_like(mesh.stock)
        stock[ring] = 1
        hand = np.zeros_like(mesh.hand)
        hand[loc[:12]] = original["initial"]
        for earlier in original["groups"]["near/0"][: panel["shot"]]:
            for slot, words in earlier.items():
                u = loc[int(slot)]
                hand[u] = (int(hand[u]) + sum(w < 3 for w in bytes.fromhex(words))) % 3
        meters.prepare(stock, hand)
        names = sorted({ring[a], ring[b], *mesh.near[ring[a]], *mesh.near[ring[b]]})
        for u in names:
            chart[str(physical(u))] = [
                [physical(v) for v in row] for row in (mesh.near[u], mesh.priority[u])
            ]
        data = dict(
            occupied=sorted(physical(u) for u in np.flatnonzero(stock)),
            hand={str(physical(u)): int(hand[u]) for u in np.flatnonzero(hand)},
            runs={},
        )
        for label, src in (("blank", None), ("A", ring[a]), ("B", ring[b])):
            start = stock.copy()
            if src is not None:
                start[src] += 96
            bank = service.Settlement(replace(mesh, stock=start, hand=hand)).advance()
            assert bank.settled
            if level == 202:
                for u, port in zip(*np.nonzero(bank.sent), strict=True):
                    if mesh.near[u, port] == mesh.sink:
                        assert service.drain(service.chart(physical(u))[port] // 2), (
                            "widen collar"
                        )
            assert int(bank.stock.sum()) == int(start.sum())
            data["runs"][label] = {
                str(physical(u)): bank.words(u).tobytes().hex() for u in names
            }
            if src is None:
                assert not len(bank.tape)
        groups[key] = data
    return dict(chart=chart, groups=groups)


def decode_opening(original, trial, shot, chart, hardware_chart):
    sites = original["sites"]
    hands = dict(zip(sites, original["initial"]))
    prior = Counter()
    for row in original["groups"]["near/0"][:shot]:
        for slot, words in row.items():
            prior[sites[int(slot)]] += sum(w < 3 for w in bytes.fromhex(words))
    for u, count in prior.items():
        hands[u] = (hands.get(u, 0) + count) % 3
    stocked = set(sites[:6])
    for receiver, rim, motor in trial["clocks"]:
        # The range record only needs neighbourhoods of A and B, whereas the
        # operating clock books also name the divider's independently bonded motor.
        doors = chart[str(rim)][0]
        position = doors.index(receiver) + int(motor != rim)
        hands[rim] = position % 3
        stocked.update((rim, motor))
        if rim != motor:
            hands[motor] = hardware_chart[str(motor)][0].index(rim)
    return stocked, {str(u): n for u, n in hands.items() if n}


def endpoint_prices(data, chart, a, b, hand):
    issues, credits = Counter(), Counter()
    for home, page in data.items():
        u = int(home)
        doors, incoming = chart[home]
        next_door = hand.get(home, 0)
        for word in bytes.fromhex(page):
            assert word < 6
            if word < 3:
                assert word == next_door
                issues[u, doors[word]] += 1
                next_door = (next_door + 1) % 3
            else:
                credits[incoming[word - 3], u] += 1
    for edge in issues.keys() | credits.keys():
        if a in edge or b in edge:
            assert issues[edge] == credits[edge] and -1 not in edge
    return tuple(sum(issues[u, v] for v in chart[str(u)][0]) for u in (a, b))


def verify(level, evidence):
    raw, _, earlier = READER["reference"](level)
    archive = enrol(level)
    assert set(archive) == set(evidence["groups"])
    sites = raw["sites"]
    chart = evidence["chart"]
    results = {}
    for key, (panel, mode, flight) in archive.items():
        a, b = map(int, key.split("/")[1:3])
        A, B = sites[a], sites[b]
        run = panel["runs"][mode]
        bundle = evidence["groups"][key]
        stock, hand = decode_opening(raw, run, panel["shot"], chart, flight["chart"])
        assert sorted(stock) == bundle["occupied"] and hand == bundle["hand"]
        for u in (A, B):
            assert chart[str(u)] == raw["chart"][str(u)]
        expected_pages = {str(v) for u in (A, B) for v in (u, *chart[str(u)][0])}
        assert set(bundle["runs"]) == {"blank", "A", "B"}
        prices = {}
        for source, pages in bundle["runs"].items():
            assert set(pages) == expected_pages
            prices[source] = endpoint_prices(pages, chart, A, B, hand)
        assert prices["blank"] == (0, 0) and not any(bundle["runs"]["blank"].values())
        aa, ba = prices["A"]
        ab, bb = prices["B"]
        numerator = aa + bb - ab - ba
        entries, _ = READER["clocked_books"](run, sites[:6], flight["chart"], "native")
        path, words = READER["science_path"](entries, sites[:6], run["clocks"], A)
        assert path[:-1] == tuple(sites[i] for i in panel["route"])
        issue, receipt, close = words[A]
        assert [issue[0], receipt[0], close[0]] == [True, False, True]
        print(
            f"{key} opening {panel['shot']}, A|A B|B A|B B|A {aa, bb, ab, ba}, "
            f"matched squared numerator {numerator}, earlier {earlier['near'][a][b]}, "
            f"caller return/close {receipt[2] - issue[2], close[2] - issue[2]}"
        )
        results[key] = (
            (aa, bb, ab, ba),
            numerator,
            receipt[2] - issue[2],
            close[2] - issue[2],
        )
    # Check the two distinct degeneracies directly from independent measurements.
    two, three = (results[f"near/0/{i}"] for i in (2, 3))
    assert two[1] != three[1] and two[2:] == three[2:]
    four, six = (results[f"near/0/5/{j}"] for j in (17, 28))
    assert four[:2] == six[:2] and four[2] != six[2] and four[3] != six[3]
    caller = str(sites[0])
    short_book, long_book = (
        bytes.fromhex(evidence["groups"][f"near/0/5/{j}"]["runs"]["A"][caller])
        for j in (17, 28)
    )
    assert short_book[:20] == long_book[:20]
    assert short_book[20] >= 3 and long_book[20] < 3
    # For a common launch phase f in a uniform tick, an elapsed count n
    # allows [n-f, n+1-f]. Retain endpoints, including an ambiguous tie.
    adjacent = results["near/0/1"]
    assert (adjacent[2:], two[2:], three[2:]) == ((0, 1), (2, 3), (2, 3))
    for other in (two, three):
        for index in (2, 3):
            # The far/near lower bound is minimal at f=0 on these panels.
            far_count, near_upper = other[index], adjacent[index] + 1
            assert far_count > near_upper
            assert other[1] * near_upper**2 < adjacent[1] * far_count**2
    print(
        "On her own purchase, Ada's entry 21 is a receipt on the four-contact route"
        " and an issue on the six-contact route."
    )
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Use assertions. --acquire buys the full native comparison.")
    if sys.argv[1:]:
        results = {"1": acquire(1, 4), "202": acquire(202, 18)}
        assert results["202"] == acquire(202, 24), "Physical collars differ"
        raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
        if not BOOKS.exists():
            with BOOKS.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(BOOKS.read_bytes()) == raw
    paid = READER["archive"](BOOKS)
    assert set(paid) == {"1", "202"}
    for level in (1, 202):
        print(f"Level {level}")
        verify(level, paid[str(level)])
