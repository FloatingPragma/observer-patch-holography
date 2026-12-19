"""Independent local-slot tracking and a second electrical reduction from the release."""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import factorized

from ....unison_weave.continuity import endpoints
from . import tracks as tr

SAVED = json.loads((tr.HERE / "tracks.json").read_bytes())
CASES = SAVED["cases"]


def local(info, p):
    # Only the current holder's own next contact decides the continuation.
    slot, _ = endpoints(info)
    words = tr.records.sphere._codes(info)
    t, e, h = p["birth"]
    q = p["sign"] + 1
    j = 0
    if t:
        j = 3 * (t - 1) + list(slot[h]).index(e)
        assert words[h, j] // 9 == 4 * q
        j += 1
    seen = []
    while j < words.shape[1]:
        t = j // 3 + 1
        k = j % 3
        e = slot[h, k]
        n = info["partners"][h][k]
        u, v, x, y = [int(words[h, j]) // digit % 3 for digit in [27, 9, 3, 1]]
        assert u == q
        if v != 1:
            assert [t, e, h, "like" if v == q else "opposite"] == p["end"]
            break
        who = h if x == q else n
        seen.append([t, e, h, n, who])
        if who != h:
            assert y == q
            j = 3 * (t - 1) + info["partners"][n].index(h)
            h = n
        j += 1
    else:
        assert p["end"] == [info["passes"], None, h, "consent"]
    assert seen == p["events"]


def test_included_path():
    info = json.loads((tr.HERE.parent / "settlements/000/home.json").read_bytes())
    case = CASES["L3-1804"]
    assert case["record"] == info["records_sha256"]
    for p in case["tracks"].values():
        local(info, p)
    r = case["relay"]
    assert r["before"] + 12 + r["after"] == case["tracks"]["vacancy"]["moves"]
    assert r["meter"]["both"]["z"]["rest"] < 2
    assert r["meter"]["data"][-1][:3] == [201, 494, 0.0]


def test_projections():
    cut = SAVED["threshold"]
    for r in CASES.values():
        for p in r["tracks"].values():
            m = p["meter"]
            assert tr.cuts(p) == [d[:2] for d in m["data"]]
            for name, cols in [("both", [4, 5]), ("close", [4]), ("opening", [5])]:
                rows = [
                    (d[2], d[i] - d[3])
                    for d in m["data"]
                    for i in cols
                    if d[i] is not None
                ]
                R, v = np.sum(rows, axis=0)
                np.testing.assert_allclose(
                    [m[name]["beta"], m[name]["se"]], [v / R, (3 / R) ** 0.5]
                )
                for k in [m, m["static"]]:
                    assert k[name]["z"]["rest"] > cut > abs(k[name]["z"]["moving"])
            assert (
                m["lag"]["both"]["z"]["rest"]
                > cut
                > abs(m["lag"]["both"]["z"]["moving"])
            )


def replay(folder):
    # Ground the other end, address 0. Compute each stronger alternative directly
    # as a change of source and evaluate edge-space noise by its potential drop.
    for key, case in CASES.items():
        info, tape, _, pins = tr.larger.read(folder, "spindle", key)
        assert pins == case["receipts"]
        slots, pol = endpoints(info)
        D = csc_matrix(
            (pol.ravel(), (np.repeat(np.arange(1280), 3), slots.ravel())),
            shape=(1280, 1920),
        )
        solve = factorized((D[1:] @ D[1:].T).tocsc().astype(float))
        codes = tr.records.sphere._codes(info).astype(int)
        u = (codes[:, 2::3] // 3 % 3).T
        mesh = tr.records.reader.layout(info)
        stories = tr.records.trace(mesh, tr.records.words(info, mesh))
        for name, p in case["tracks"].items():
            local(info, p)
            if name in ("vacancy", "double"):
                assert (
                    max(len(x) for x in stories if x[0][-1] == p["sign"]) == p["moves"]
                )
            m = p["meter"]
            cuts = m["data"]
            index = np.array([d[0] - 1 for d in cuts])
            pos = np.array([d[1] for d in cuts])
            delta = u[index] - np.asarray(info["initial_loads"])
            assert np.all(u[index, pos] == 1 + p["sign"])
            src = np.eye(1280)[pos] * p["sign"]
            src[:, m["start"]] -= p["sign"]
            paired = index < len(u) - 1
            for label, S in [
                ("base", src),
                ("static", src[paired]),
                ("lag", np.diff(src[paired], axis=0)),
            ]:
                if label != "base":
                    S = S - S.mean(0)
                skip = int(label == "lag")
                pot = np.array([np.r_[0.0, solve(x[1:])] for x in S])
                w = (D.T @ pot.T).T
                R = (pot * S).sum(1)
                i = index[skip : skip + len(R)]
                rest = delta[skip : skip + len(R)] - S
                signal = np.sum(w * tape["close"][i], axis=1)
                b = (pot * rest).sum(1)
                j = i < len(u) - 1
                o = (tape["lo"][i[j] + 1] + tape["hi"][i[j] + 1]) / 2
                second = (w[j] * o).sum(1)
                if label == "base":
                    np.testing.assert_allclose(
                        np.array([r[2:5] for r in cuts]),
                        np.c_[R, b, signal],
                        atol=1e-10,
                    )
                    np.testing.assert_allclose(
                        second, [r[5] for r in cuts if r[5] is not None], atol=1e-10
                    )
                else:
                    for reader, obs in [
                        ("close", signal),
                        ("opening", second),
                        ("both", (signal + second) / 2),
                    ]:
                        target = m[label][reader]
                        variance = 1.5 if reader == "both" else 3
                        np.testing.assert_allclose(
                            [target["beta"], target["se"]],
                            [(obs - b).sum() / sum(R), (variance / sum(R)) ** 0.5],
                            atol=1e-10,
                        )
        print(key, "checked", flush=True)


if __name__ == "__main__":
    replay(Path(sys.argv[1]))
