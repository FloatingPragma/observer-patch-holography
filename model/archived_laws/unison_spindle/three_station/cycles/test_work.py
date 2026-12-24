"""Rebuild the paths from home slots and the covariance from raw read indices."""

import json
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.linalg import solve_triangular
from scipy.sparse import coo_matrix

from ....unison_weave.continuity import endpoints
from . import work

SAVED = json.loads((work.HERE / "work.json").read_bytes())
rec = work.tracks.records


def trace(info):
    # Follow each initial charge or newly separated like pair by its own
    # slots. At a transfer resume immediately after the partner's receipt.
    code = rec.sphere._codes(info).astype(int)
    slots, _ = endpoints(info)
    starts = [(h, 0) for h, v in enumerate(info["initial_loads"]) if v != 1]
    starts += [
        (int(h), int(i) + 1)
        for h, i in zip(*np.nonzero(np.isin(code // 9, [0, 8])), strict=True)
    ]
    for h, i in starts:
        story = []
        while i < code.shape[1]:
            u, v, x, y = (int(code[h, i] // k % 3) for k in (27, 9, 3, 1))
            assert u != 1
            if v != 1:
                break
            slot = i % 3
            b = info["partners"][h][slot]
            f = int(x - u if h < b else y - v)
            story.append((h, i // 3 + 1, int(slots[h, slot]), f, u - 1, slot))
            if f:
                assert y == u and x == 1
                i = 3 * (i // 3) + info["partners"][b].index(h)
                h = b
            i += 1
        yield story


def episodes(info, whole):
    trips, rows = [], []
    for story in trace(info):
        start = {}
        for i, (h, t, e, f, q, s) in enumerate(story):
            if f:
                continue
            if whole and (
                s != 2 or i < 2 or any(x[0] != h or x[3] for x in story[i - 2 : i])
            ):
                continue
            if h in start:
                j = start[h]
                moves = [(r[1], r[2], r[3]) for r in story[j + 1 : i] if r[3]]
                if moves:
                    if moves[0][0] > 1 and moves[-1][0] < info["passes"]:
                        trips.append((h, story[j][1:3], (t, e), moves))
                        rows.append(
                            [1, len(moves), i - j - len(moves), t - story[j][1], q]
                        )
                    start = {}
            start[h] = i
    return trips, np.asarray(rows)


def verify_budget(rows, earlier, later, meters, n, ref):
    # Independent observation matrix, including diagonal cancellations.
    X = np.column_stack([rows[:, :4] * (rows[:, 4, None] == q) for q in (-1, 1)])
    N = len(X)
    arr = (
        np.column_stack(
            (2 * (earlier @ meters) + n, (later - earlier) @ meters, 12 * X)
        )
        / 12
    )
    floors = []
    for i in range(32):
        lo = i / 32
        M = ((2 - lo) * earlier + lo * later) / 12
        cov = ((M @ M.T) * 1.5).toarray()
        C = np.linalg.cholesky(cov)
        Y = solve_triangular(C, arr, lower=True)
        Y = Y[:, :2] - Y[:, 2:] @ np.linalg.lstsq(Y[:, 2:], Y[:, :2], rcond=None)[0]
        a, b = Y.T
        val = np.clip(-a @ b / (b @ b), lo, lo + 1 / 32)
        floors.append(np.linalg.norm(a + b * val) ** 2)
    assert ref["df"] == N - np.linalg.matrix_rank(X)
    np.testing.assert_allclose(min(floors), ref["floor"], rtol=1e-10)


def verify(info, tape, signs, report):
    _, _, flux, _, _, _, o, c, z, B = rec.balance.observations(info, tape, signs)
    n_edges = o.shape[1]
    for panel in ("hold", "whole", "reverse"):
        ref = report[panel]
        trips, rows = episodes(info, panel == "whole")
        if panel == "reverse":
            trips = [x for x in trips if len(x[3]) == 2]
        assert work.digest(trips) == ref["digest"]
        if not trips:
            continue
        n = np.array([len(x[-1]) for x in trips])
        assert n.sum() == ref["moves"]
        r = []
        for i, (_, _, _, trip) in enumerate(trips):
            for t, e, f in trip:
                assert f == flux[t - 1, e]
                r.append((i, (t - 2) * n_edges + e, f))
        i, j, f = np.array(r).T
        A, L = [
            coo_matrix((f, (i, j + lag)), shape=(len(trips), c.size)).tocsr()
            for lag in (0, n_edges)
        ]
        Y = (np.roll(o, -1, axis=0) + c) / 2
        if panel == "hold":
            verify_budget(rows, A, L, Y.ravel(), n, report["account"])
        for label, M, d in [("first", A / 6, n.sum() / 12), ("mid", (A + L) / 12, 0)]:
            w = np.asarray(M.sum(0)).ravel()
            for col, y in [
                ("closing", c),
                ("opening", np.roll(o, -1, axis=0)),
                ("both", Y),
            ]:
                sample = ref[label][col]
                var = (1.5 if col == "both" else 3) * (w @ w)
                np.testing.assert_allclose(
                    [w @ y.ravel() + d, var],
                    [sample["value"], sample["se"] ** 2],
                    atol=1e-10,
                )
            if panel == "reverse":
                # The unknown initial value cancels between opposite transfers.
                R = np.zeros_like(c)
                for _, _, _, ((t, e, f), (u, j, g)) in trips:
                    assert not np.any(flux[t : u - 1, e])
                    for k in range(t, u + 1):
                        R[k - 1, e] += (
                            f
                            * (
                                int(k < u)
                                if label == "first"
                                else (1 if k in (t, u) else 2) / 2
                            )
                            / 6
                        )
                weights = R @ B
                sample = ref[label]["loop"]
                np.testing.assert_allclose(
                    [np.sum(weights * z), np.sum(weights**2) * 39 / 25],
                    [sample["value"], sample["se"] ** 2],
                    atol=1e-9,
                )
        gap = (np.asarray(L.sum(axis=0)).reshape(c.shape) @ B) / 12
        np.testing.assert_allclose(
            np.sum(gap * z), ref["price_gap"]["loop"]["value"], atol=1e-10
        )


def test_included():
    info, tape, signs, _ = rec.booking.receive(work.HERE.parents[1] / "records/L2-6093")
    verify(info, tape, signs, work.score(info, tape, account=True))


def test_pinned_cycles():
    data = json.loads((work.HERE.parent / "settlements/000/home.json").read_bytes())
    case = SAVED["L3-1804"]
    assert case["record"] == data["records_sha256"]
    for label in ("whole", "hold"):
        trips, _ = episodes(data, label == "whole")
        assert work.digest(trips) == case[label]["digest"]
    refs = [SAVED[k] for k in work.larger.KEYS]
    assert sum(x["hold"]["returns"] for x in refs) == 2048
    assert sum(x["whole"]["returns"] for x in refs) == 65
    for name, bound in [("whole", 14.58), ("hold", 265.14)]:
        totals = work.total(refs, name)
        for price in ("first", "mid"):
            m = totals[price]["both"]
            assert m["value"] - 5 * m["se"] > bound
            assert totals[price] == SAVED["external"][name][price]
    for ref in refs:
        for price in ("first", "mid"):
            g = ref["hold"][price]["both"]
            assert g["value"] > 5 * g["se"]
        assert ref["changed_signs"] > 0
    e = work.budget.combine([r["account"] for r in refs])
    assert e["df"] == 2016 and e["upper_tail"] < 2e-6
    assert abs(e["floor"] - SAVED["external"]["floor"]) < 1e-8


def test_bad_moves():
    info, tape, _, _ = rec.booking.receive(work.HERE.parents[1] / "records/L2-6093")
    mesh = rec.reader.layout(info)
    trips, _ = episodes(info, False)
    bad = trips[0]
    with pytest.raises(ValueError, match="duplicate"):
        work.measure(mesh, tape, [bad, bad])
    with pytest.raises(ValueError, match="open return"):
        work.measure(mesh, tape, [(*bad[:3], bad[-1][:-1])])


if __name__ == "__main__":
    for key in work.larger.KEYS:
        info, tape, signs, receipts = work.larger.read(
            Path(sys.argv[1]), "spindle", key
        )
        assert receipts == SAVED[key]["receivers"]
        verify(info, tape, signs, SAVED[key])
        print(key, "OK", flush=True)
