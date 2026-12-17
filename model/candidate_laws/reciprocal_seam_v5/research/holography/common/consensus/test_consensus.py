"""Repeat all interval proofs, compare against the native law and test the public decoder."""

import json
from itertools import combinations

from .history import histories, study
from .native import decode, run
from .response import HERE, certify, load


def read(key):
    return json.loads((HERE / (key + ".json")).read_text())


def test_all_senders():
    proof, grid = certify()
    assert proof == read("certificate") and grid == read("rates")
    assert len(grid) == 15 and sum(proof["trees"]["counts_by_visible"].values()) == 35
    assert proof["seven"]["lower_e15"] > 104_000_000
    assert (
        min(c["thirteen"]["lower_e15"] for c in proof["senders"].values()) > 374_000_000
    )


def test_native():
    trial = run()
    original = read("counts")
    assert trial["rates_sha256"] == original["rates_sha256"]
    grid = read("rates")
    for key, item in original["senders"].items():
        assert len(item["counts"]) == 432
        for i, hits in enumerate(item["counts"]):
            assert decode(original["n"], hits, grid[key]) == [i]
        assert trial["senders"][key]["maximum_error"] < 1e-11
        assert len(decode(1, 1, grid[key])) == 432


def test_public():
    report, book = study()
    assert report == read("history") and book == read("public")
    assert (report["public"], report["raw"]) == (1150, 1536)
    assert report["observed_identifying_terminal_singles"] == [1106]
    assert report["minimum_fixed"] == 4
    assert report["adaptive_all"] == {"0": 53, "1": 139, "2": 226, "3": 14}
    assert report["has_doubles_in_every_case"]
    assert report["public_bits"] == 9.3125
    reg, words, _ = load()
    logs, _, _ = histories()
    sites = reg["sites"]
    five = {785, 790, 796, 1106, 1118}
    assert {tuple(x) for x in report["terminal_minima"]} == set(
        combinations(sorted(five), 4)
    )
    for field, group in zip(words, book, strict=True):
        rows = [tuple(map(int, x[0])) for x in group.values()]
        assert set(rows) == set(logs[field])
        assert len({sum(r[32:]) for r in rows}) == 1
        for i, s in enumerate(sites):
            if s not in five:
                assert len({r[32 + i] for r in rows}) == 1
        if len(rows) == 5:
            assert all(
                sum(r[32 + sites.index(i)] == 1 for i in five) == 1 for r in rows
            )
        for row, weight, _, steps in group.values():
            live = [g for g, *_ in group.values()]
            for step in steps:
                live = [g for g in live if g[step] == row[step]]
            assert live == [row] and logs[field][tuple(map(int, row))] == weight
