"""Read consecutive charge tracks, then open the electrical reports separately."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu
from scipy.stats import norm

from ...causal_clock import records
from ...seal_survey import larger

HERE = Path(__file__).parent
CUT = float(norm.isf(0.01 / (2 * 512)))


def follow(info):
    """Only transaction contacts. Restart both tags after an equal meeting."""
    mesh = records.reader.layout(info)
    words = records.words(info, mesh)
    order = np.concatenate(mesh.visits)
    assert sorted(order) == list(range(len(mesh.pair)))
    live = {}
    paths = []

    def start(h, q, t, e):
        live[h] = dict(sign=q, birth=[t, e, h], events=[], moves=0)

    for h, r in enumerate(info["initial_loads"]):
        if r != 1:
            start(h, r - 1, 0, None)
    for tick, row in enumerate(words, 1):
        for f in order[(row[order, :2] != 1).any(1)]:
            e = int(f)
            a, b = map(int, mesh.pair[e])
            u, v, x, y = map(int, row[e])
            if u == 1:
                a, b, u, v, x, y = b, a, v, u, y, x
            assert live[a]["sign"] == u - 1
            if v != 1:
                assert live[b]["sign"] == v - 1
                for h, q in [(a, u - 1), (b, v - 1)]:
                    p = live.pop(h)
                    p["end"] = [tick, e, h, "like" if v == u else "opposite"]
                    paths.append(p)
                    if v == u:
                        start(h, q, tick, e)
                continue
            assert b not in live
            p = live.pop(a)
            dest = b if x == 1 else a
            p["events"].append([tick, e, a, b, dest])
            p["moves"] += int(a != dest)
            live[dest] = p
    for h, p in live.items():
        p["end"] = [info["passes"], None, h, "consent"]
        paths.append(p)
    assert {h: p["sign"] for h, p in live.items()} == {
        h: q - 1 for h, q in enumerate(info["final_loads"]) if q != 1
    }
    return paths, mesh


def cuts(track):
    t, _, h = track["birth"]
    end, _, last, why = track["end"]
    closing = {}
    for label, _, a, _, b in track["events"]:
        assert h == a
        closing[label] = h = b
    assert h == last
    h = track["birth"][2]
    rows = []
    for k in range(max(1, t), end + int(why == "consent")):
        h = closing.get(k, h)
        rows.append([k, h])
    return rows


def inventory(info):
    paths, mesh = follow(info)
    chosen = {}
    for sign, name in [(-1, "vacancy"), (1, "double")]:
        group = [p for p in paths if p["sign"] == sign]
        for mode in ["moves", "closes"]:
            best = min(
                group,
                key=lambda p: (
                    -(p["moves"] if mode == "moves" else len(cuts(p))),
                    p["birth"],
                ),
            )
            if mode == "closes" and best is chosen[name]:
                continue
            chosen[name if mode == "moves" else name + "_closes"] = best
    return chosen, mesh


def readings(info, tape, mesh):
    a, b = mesh.pair.T
    n = mesh.n
    columns = np.arange(len(a))
    D = csc_matrix(
        (
            np.r_[np.ones(len(a)), -np.ones(len(b))],
            (np.r_[a, b], np.r_[columns, columns]),
        ),
        shape=(n, len(a)),
    )
    inverse = splu((D[:-1] @ D[:-1].T).tocsc())
    codes = records.sphere._codes(info).astype(int)
    delta = (codes[:, 2::3] // 3 % 3).T - np.asarray(info["initial_loads"])
    assert (delta.sum(1) == 0).all()
    close = (D @ tape["close"].T).T
    mean = (D @ ((tape["lo"][1:] + tape["hi"][1:]) / 2).T).T

    def contrast(start, q, rows):
        data, covectors = [], []
        for t, h in rows:
            s = np.zeros(n)
            s[h] += q
            s[start] -= q
            g = np.r_[inverse.solve(s[:-1]), 0.0]
            direction = D.T @ g
            np.testing.assert_allclose(D @ direction, s, atol=1e-11)
            if t <= len(mean):
                covectors.append(g)
            R = float(direction @ direction)
            data.append(
                [
                    t,
                    h,
                    R,
                    float(g @ (delta[t - 1] - s)),
                    float(g @ close[t - 1]),
                    float(g @ mean[t - 1]) if t <= len(mean) else None,
                ]
            )
        # Both instruments on exactly the same cuts for the stronger rivals.
        # Contrasts are independent of any fixed divergence offset.
        G = np.asarray(covectors)
        index = np.array([t - 1 for t, _ in rows if t <= len(mean)])

        def control(H, ix):
            w = (D.T @ H.T).T
            R = np.sum(w * w, axis=1)
            rows = [
                [
                    t + 1,
                    None,
                    r,
                    0.0,
                    r + g @ (close[t] - delta[t]),
                    r + g @ (mean[t] - delta[t]),
                ]
                for t, r, g in zip(ix, R, H, strict=True)
            ]
            return {
                label: estimate(rows, cols)
                for label, cols in [("close", [4]), ("opening", [5]), ("both", [4, 5])]
            }

        diff = np.diff(G, axis=0)
        return dict(
            static=control(G - G.mean(0), index),
            lag=control(diff - diff.mean(0), index[1:]),
            start=start,
            data=data,
            close=estimate(data, [4]),
            opening=estimate(data, [5]),
            both=estimate(data, [4, 5]),
        )

    return contrast


def estimate(data, columns):
    rows = [(r[2], r[j] - r[3]) for r in data for j in columns if r[j] is not None]
    R = sum(w for w, _ in rows)
    if R == 0:
        return None
    se = float(np.sqrt(3 / R))
    beta = sum(x for _, x in rows) / R
    return dict(
        count=len(rows),
        active=int(sum(w > 0 for w, _ in rows)),
        beta=beta,
        se=se,
        z={
            label: (beta - v) / se
            for label, v in (("rest", 0), ("moving", 1), ("opposite", -1))
        },
    )


def read(root, key):
    info, tape, _, receipts = larger.read(root, "spindle", key)
    chosen, mesh = inventory(info)
    compare = readings(info, tape, mesh)
    for p in chosen.values():
        p["meter"] = compare(p["birth"][2], p["sign"], cuts(p))
    out = dict(
        receipts=receipts,
        record=info["records_sha256"],
        writes=info["passes"],
        tracks=chosen,
    )
    if key == "L3-1804":
        p = chosen["vacancy"]
        moves = [(t, e, a, b) for t, e, a, b, d in p["events"] if a != d]
        trip = json.loads((HERE.parent / "routes.json").read_bytes())[key]["best"][0]
        j = moves.index((199, 1722, 494, 495))
        assert [list(m) + [-1] for m in moves[j : j + 12]] == trip["moves"]
        assert dict(cuts(p))[198] == 494
        out["relay"] = dict(
            before=j,
            after=len(moves) - j - 12,
            prior=compare(p["birth"][2], -1, [[k, h] for k, h in cuts(p) if k < 199]),
            later=compare(494, -1, [[k, h] for k, h in cuts(p) if k > 201]),
            meter=compare(494, -1, [[k, h] for k, h in cuts(p) if 199 <= k <= 201]),
        )
    return out


if __name__ == "__main__":
    data = {k: read(Path(sys.argv[1]), k) for k in larger.KEYS}
    (HERE / "tracks.json").write_text(
        json.dumps(dict(threshold=CUT, cases=data), allow_nan=False).replace(
            "], [", "],\n["
        )
        + "\n"
    )
