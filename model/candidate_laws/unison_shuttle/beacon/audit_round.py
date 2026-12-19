"""Independent closed-trip estimates using receiver 1279 on five L3 deliveries."""

from hashlib import sha256
import json
from math import fsum, isclose
from pathlib import Path
import sys

import numpy as np
from scipy.stats import norm

from ...chime import sphere
from ..transit import audit_carriers, audit_trail, surveys
from . import audit_pair

HERE = Path(__file__).parent
LIMIT = float(norm.isf(0.01 / 60))
WIDE = float(norm.isf(0.01 / 180))
SEEDS = (*audit_pair.SEEDS, "1130007")


def trace(words, lab, event):
    """Concatenate backward station intervals, including same-station visits."""
    origin = event["origin"]
    other = event["other"]
    start, stop = event["local"]
    first, last = event["remote"]
    assert 1 <= start < first <= last < stop < words.shape[1] and origin != other
    assert stop - start == event["elapsed"]
    assert last - first == event["intermediate"]
    assert (first - start) + (stop - last) == event["net"]
    at = stop
    route = [origin]
    while at > start:
        segment = audit_carriers.previous(
            words, lab, at - 1, route[-1], 1 + event["sign"]
        )
        assert segment is not None and len(segment) > 1
        at -= len(segment) - 1
        route.extend(segment[1:])
    assert at == start and route[-1] == origin
    route.reverse()
    assert len(route) == stop - start + 1
    visits = [(t, h) for t, h in enumerate(route, start) if h in audit_carriers.HOMES]
    assert visits[0] == (start, origin) and visits[-1] == (stop, origin)
    assert visits[1] == (first, other) and visits[-2] == (last, other)
    assert all(h == other for _, h in visits[1:-1])
    return route


def reversal(D, readings, homes, start, stop, sign):
    q, g, peers = readings
    rows = np.arange(start - 1, stop)
    # At a label shared by both paths, the coefficient cancels exactly.
    reverse = homes[::-1]
    value = sign * fsum(g[rows, homes] - g[rows, reverse])
    prediction = int(sign * np.sum(q[rows, homes] - q[rows, reverse]))
    different = np.asarray(homes) != reverse
    adjacent = np.any(peers[homes] == np.asarray(reverse)[:, None], axis=1)
    # Each home has three meters. A common edge enters twice with the
    # same sign after subtraction, replacing 1² + 1² by 2².
    squares = int(6 * different.sum() + 2 * (different & adjacent).sum())
    weight = np.zeros((len(rows), len(peers)), dtype=np.int64)
    labels = np.arange(len(homes))
    weight[labels, homes] += sign
    weight[labels, reverse] -= sign
    edge = (D.T @ weight.T).T
    assert not np.any(edge.sum(axis=0)) and int((edge**2).sum()) == squares
    return dict(**audit_pair.summary(value, squares, edge), prediction=prediction)


def history(root, source):
    assert (
        sha256((root / "manifest.json").read_bytes()).hexdigest() == source["manifest"]
    )
    if not source["returns"]:
        return []
    info, tape, digest = surveys.open_survey(root, 1279)
    assert digest == source["manifest"] and source["closes"] == info["passes"]
    _, parent, _, _ = audit_carriers.lineage(info, tape, info["passes"])
    assert sha256(parent.tobytes()).hexdigest() == source["parent"]
    words = sphere._codes(info).reshape(len(info["faces"]), info["passes"], 3)
    graph = audit_pair.geometry(info)
    q = audit_trail.observations(info, tape, info["passes"])
    result = []
    for event in source["returns"]:
        start, stop = event["local"]
        sign = event["sign"]
        homes = trace(words, tape["lab"], event)
        scores = audit_pair.passage(graph, q, words, tape, homes, start, stop, sign)
        scores["reverse"] = reversal(graph[1], q, homes, start, stop, sign)
        # Replace the two previous trial budgets for every nonempty weight.
        for values in scores.values():
            if values["squares"]:
                values["floor"] = 3 * max(0, values["z"] - LIMIT) ** 2
                values["wider_floor"] = 3 * max(0, values["z"] - WIDE) ** 2
        result.append(dict(homes=homes, event=event, **scores))
    return result


def run(*roots, selection=None):
    if selection is None:
        selection = json.loads((HERE / "returns.json").read_bytes())
    assert (
        selection["plan"] == sha256((HERE / "RETURN_PLAN.md").read_bytes()).hexdigest()
    )
    assert tuple(selection["stations"]) == audit_carriers.HOMES
    assert set(selection["histories"]) == set(SEEDS)
    out = {}
    for seed, root in zip(SEEDS, roots, strict=True):
        out[seed] = history(root, selection["histories"][seed])
        print(seed, len(out[seed]), "whole returns checked at 1279", flush=True)
    assert sum(map(len, out.values())) == 5
    return out


def verify(data):
    report = json.loads((HERE / "round.json").read_bytes())
    assert report["plan"] == sha256((HERE / "ROUND_PLAN.md").read_bytes()).hexdigest()
    selected = (HERE / "returns.json").read_bytes()
    assert report["returns"] == sha256(selected).hexdigest()
    assert isclose(report["critical"], LIMIT, abs_tol=1e-11)
    assert isclose(report["wider"], WIDE, abs_tol=1e-11)
    assert set(data) == set(report["histories"]) == set(SEEDS)
    error = 0.0
    for seed, rows in data.items():
        source = json.loads(selected)["histories"][seed]
        assert [r["event"] for r in rows] == source["returns"]
        for actual, saved in zip(rows, report["histories"][seed], strict=True):
            assert (
                actual["event"] == saved["event"] and actual["homes"] == saved["homes"]
            )
            for metric in ("path", "quiet", "near", "reverse"):
                for key, value in actual[metric].items():
                    target = saved[metric][key]
                    if isinstance(value, float):
                        assert isclose(value, target, abs_tol=1e-8, rel_tol=1e-10), (
                            seed,
                            metric,
                            key,
                            value,
                            target,
                        )
                        error = max(error, abs(value - target))
                    else:
                        assert value == target, (seed, metric, key, value, target)
    print("All 20 contrasts, maximum absolute difference", error)


if __name__ == "__main__":
    verify(run(*map(Path, sys.argv[1:])))
