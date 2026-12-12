"""Reconstruct service routes independently from the finite successor rows."""

from itertools import permutations
import json

from model.candidate_laws.reciprocal_seam.openwave.row_28.moving_surface.cap import (
    relay,
)


def data():
    saved = json.loads((relay.HERE / "relay.json").read_bytes())
    edges = {}
    for row in saved["successor_rows"]:
        v, i, *targets = map(int, row.split())
        assert (i, v) not in edges and v < saved["tip"]
        edges[i, v] = [(j, v + 1) for j in targets]
    return saved, edges


def test_routes():
    rec, edges = data()
    home = rec["observer"]
    peers = rec["neighbors"][str(home)]
    result = relay.routes(home, peers, edges)
    assert rec["routes"] == json.loads(json.dumps(result))
    for a, b in permutations(peers, 2):
        assert set(rec["neighbors"][str(a)]) & set(rec["neighbors"][str(b)]) == {home}
    assert [r["ordinary"]["return_path"][-1][1] for r in result] == [4] * 6
    assert [
        (r["withheld"]["return_path"] or [(None, None)])[-1][1] for r in result
    ] == [6, 10, 6, 6, None, None]


def test_forward_tags_by_version():
    rec, edges = data()
    home = rec["observer"]
    for path in rec["routes"]:
        a, b = path["first"], path["second"]
        for cut in (True, False):
            # Track all paths at each version, irrespective of earliest receipt.
            tags = {(a, False)}
            first = None
            for v in range(1, rec["tip"]):
                tags = {
                    (j, passed or j == b)
                    for i, passed in tags
                    if passed or not cut or i != home
                    for j, _ in edges.get((i, v), ())
                }
                if (home, True) in tags:
                    first = v + 1
                    break
            result = path["withheld" if cut else "ordinary"]["return_path"]
            assert first == (result[-1][1] if result else None)
    # A second common peer in a synthetic control transmits around home.
    assert relay.leg(
        {(a, 1): [(home, 2), (0, 2)], (0, 2): [(b, 3)]}, (a, 1), b, home
    ) == [(a, 1), (0, 2), (b, 3)]
