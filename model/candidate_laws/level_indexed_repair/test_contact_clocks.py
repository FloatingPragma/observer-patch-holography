"""Check both sides of the forecast boundary on ordinary settled books."""

from collections import Counter
import gzip

from .experiments.collective_current.flight_clocks.contact_clocks import (
    compare,
    forecast,
    panels,
    pointer,
    rank,
    score,
)
from .experiments.collective_current.flight_clocks.contact_clocks.storage import check
from .experiments.collective_current.flight_clocks.contact_clocks.storage.balance import read


def test_recomputed_forecast_and_held_receipts():
    path = panels.HERE / "forecast.json.gz"
    assert panels.encode(forecast.results()) == gzip.decompress(path.read_bytes())
    totals = score.evaluate()["total"]
    assert totals["panels"] == 192 and totals["short"] == 4
    assert totals["tests"] == 49574 and totals["signed_unaligned"] == 18
    assert (totals["signed"], totals["forward"], totals["control"]) == (44802, 41698, 0)
    assert all(totals[key + "_errors"] == 0 for key in ("signed", "forward", "control"))
    assert totals["signed_parts"] == 91342 and totals["forward_parts"] == 86330
    assert (totals["triple"], totals["triple_called"]) == (20740, 19580)
    assert totals["triple_disagree"] == totals["next_tie"] == 0
    assert totals["has_next"] == 44794 and totals["mixed"] == 7222
    assert [totals[key + "_miss"] for key in ("both", "neither", "repeat")] == [
        8636, 43388, 8542
    ]
    assert [totals[key + "_miss"] for key in ("credit", "intake", "serial", "pulse")] == [
        27894, 24510, 25256, 25602
    ]


def test_rank_and_single_unit_certificate():
    assert rank.audit() == {
        (3, 0): 128, (6, 0): 128, (2, 0): 94, (2, 1): 8,
        (2, 2): 4, (2, 4): 10, (2, 6): 2, (2, 7): 2,
    }
    # Two equal directed delays imply twice one of them around this circuit.
    u, v, w = (0, 1), (1, 1), (0, 2)
    a, b = (0, 1), (1, 0)
    g = {u: [(v, a, 1)], v: [(u, a, -1), (w, b, 1)], w: [(v, b, -1)]}
    assert compare.ratios(g, u, v, {}, False)(w) is None
    assert compare.ratios(g, u, v, {b: {a: -1, b: 1}}, False)(w) == 2


def test_receiving_tail_is_unnecessary_and_no_station_is_shared():
    checked = 0
    for sites in panels.archive():
        for panel in panels.panels({h: row["near"] for h, row in sites.items()}):
            data = panels.disclose(sites, panel)
            if isinstance(data, int):
                continue
            checked += 1
            right, books, _ = data[1]
            n = len(books[right])
            assert not books[right][-1][0]
            cut = dict(sites)
            cut[right] = dict(sites[right], words=sites[right]["words"][:2 * n])
            assert panels.disclose(cut, panel) == data
            # Neither comparison contains the sender.
            assert panel[0] not in data[0][1].keys() | books.keys()
            assert data[0][1].keys().isdisjoint(books)
    assert checked == 188


def test_an_independent_listener_dates_the_contrast():
    config, sites = next(
        (p, s) for p, s in zip(panels.settings(), panels.archive(), strict=True)
        if p["level"] == 202 and p["stock"] == 6 and not p["reverse_priority"]
    )
    assert config["seed"] == 7453
    for left in (8, 10):
        first, second = panels.disclose(sites, (3, left, 0))
        assert first[2][500] == 1501
        # Reveal just one later query to the estimator, without a pulse rank.
        query = (*first[:2], first[2][:2] + [1501])
        assert compare.prepare(query, second)() == [[(500, False), (500, True)]]
        for home, region, _ in (first, second):
            books, credits = panels.private(sites, region, home, 3, {1, 2, 501})
            assert credits == [1, 4, 1501]
            g, _, marks = compare.links(books, home, False)
            a, b, c = (marks[j] for j in credits)
            assert compare.ratios(g, a, b, compare.calibrate(g), False)(c) == 500
            sizes = Counter(marks.values())
            assert (sizes[a], sizes[b], sizes[c]) == (3, 3, 2 if home == 0 else 3)


def test_free_capture_and_tied_readings():
    assert check.check() == {"free": 72, "tied_pairs": 6}


def test_storage_against_separate_returns():
    sizes, _, calls, controls = read.audit()
    assert sum(sizes[g] for g in ("single", "corners", "marked")) == 22932
    assert [calls["marked", k] for k in range(5)] == [8, 16, 24, 16, 8]
    assert controls["blank", 4] == 72


def test_no_tail_is_needed_for_the_two_returns():
    roles = {u: u for u in (7, 29, 33)}

    def prefix():
        yield (33, 8)
        yield None
        yield (29, 1)
        yield (7, 2)
        yield None
        raise AssertionError("Reader used a later entry")

    assert read.two_references(roles, prefix()) == 3


def test_hidden_modular_pointer():
    guesses = pointer.series(True)
    pointer.check_digest(panels.encode(guesses))
    assert pointer.grade(guesses, True) == {
        "tests": 9817, "called": 9021, "affine_errors": 5771,
        "fixed_bit_errors": 2102, "sector_errors": 0, "winding_errors": 0,
    }
