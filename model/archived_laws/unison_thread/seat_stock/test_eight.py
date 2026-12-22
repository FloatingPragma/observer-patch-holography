"""Check all terminal branches directly against the agreed Thread records."""

from collections import Counter, defaultdict
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from model.candidate_laws.chime.sphere import _codes
from model.candidate_laws.unison_thread.passage import settle

HERE = Path(__file__).parent
VIEW = HERE / "eight_view"
KEY = "L2-1552002"
SEATS = (295, 294, 292, 213, 293, 300, 212, 221)
LEFT = (295, 295, 294, 295, 294, 292, 213)
RIGHT = SEATS[1:]
SLOTS = (0, 1, 1, 2, 2, 2, 2)
EDGES = (342, 337, 204, 339, 208, 33, 206)
# First cancellation close, reading home, and count of earlier like encounters.
RELEASE = {
    295: (28, 295, 1),
    294: (12, 301, 2),
    292: (19, 302, 1),
    213: (12, 301, 2),
    293: (21, 202, 2),
    300: (26, 275, 0),
    212: (27, 295, 1),
    221: (12, 301, 2),
}


def _ordinary():
    info, tape, h = settle.read(KEY)
    w = _codes(info).reshape(320, 21, 3).transpose(1, 0, 2)
    # Rebuild permanent offer addresses from the two faces on each side.
    faces = defaultdict(list)
    for i, (a, b, c) in enumerate(info["faces"]):
        for edge in ((a, b), (b, c), (c, a)):
            faces[tuple(sorted(edge))].append(i)
    low, high = np.array([faces[e] for e in sorted(faces)]).T
    addr = np.full((320, 320), -1)
    addr[low, high] = addr[high, low] = np.arange(480)
    np.testing.assert_array_equal(addr[LEFT, RIGHT], EDGES)
    return info, addr, dict(word=w, hand=h, **tape)


def _custody(w, lab, hand):
    """Follow origin 274 until cancellation, then its neutral hand to close."""
    place = 274
    path = []
    live = True
    like = 0
    for t, visits in enumerate(lab):
        k = 0
        while k < 3:
            a, b, c = (int(w[t, place, k]) // z % 3 for z in (27, 9, 3))
            assert a == 1 + live
            if live and b == 2:
                # Carrier identity after such an encounter uses the hand rule.
                assert t >= 5
                like += 1
            if live and b == 0:
                live = False
            if c != a and (a + b) % 2:
                prev, place = place, visits[place, k]
                (k,) = np.flatnonzero(visits[place] == prev)
            k += 1
        path.append(int(place))
        if not live:
            assert abs(hand[t, place]) == 1
            assert (len(path), place, like) == RELEASE[path[4]]
            return path
        assert hand[t, place] == 0
    raise AssertionError("opening excess survived in a net deficit")


def _tree(data):
    # The second home of each listed edge is a new entrant. In particular
    # 221 enters single despite opening this write doubled.
    w, lab, hand = (data[k] for k in ("word", "lab", "hand"))
    assert lab[4, LEFT, SLOTS].tolist() == list(RIGHT)
    assert lab[4, RIGHT, SLOTS].tolist() == list(LEFT)
    assert w[4, 295, 0] // 27 == 2 and w[4, 221, 0] // 27 == 2
    assert np.all(w[4, RIGHT, SLOTS] // 27 == 1)
    # At each depth exactly one active branch. Forecast before reading outputs.
    pos = 295
    for i, j, e, k in zip(LEFT, RIGHT, EDGES, SLOTS, strict=True):
        assert w[4, i, k] // 27 == 1 + (pos == i)
        if i == pos:
            pos = min(i, j) if data["lo"][4, e] > data["hi"][4, e] else max(i, j)
    assert (w[4, SEATS, 2] // 3 % 3).tolist() == [1 + (p == pos) for p in SEATS]
    path = _custody(w, lab, hand)
    assert path[:5] == [137, 137, 292, 295, pos]
    return pos


def test_ordinary_terminal_tree():
    _, _, data = _ordinary()
    assert _tree(data) == 293
    assert (data["lo"][4, EDGES] > data["hi"][4, EDGES]).tolist() == [
        False,
        False,
        False,
        True,
        False,
        False,
        True,
    ]


def _whole(info, addr, data, n):
    """Verify both versions of every split and the last mixed population."""
    w, lab, hand = (data[k] for k in ("word", "lab", "hand"))
    assert w.shape == lab.shape == (n, 320, 3) and w.max() <= 80
    assert hand.shape == (n, 320) and np.isin(hand, [-1, 0, 1]).all()
    assert np.all(np.sort(lab) == np.sort(info["neighbors"]))
    win = np.unpackbits(data["winner"], axis=1)
    assert win.shape == (n, 480)
    assert np.all(win[:6] == (data["lo"] > data["hi"]))
    t = np.arange(n)[:, None, None]
    homes = np.arange(320)[None, :, None]
    edge = addr[homes, lab]
    a, b, x, y = (w.astype(int) // k % 3 for k in (27, 9, 3, 1))
    assert np.all(a[0, :, 0] == info["initial_loads"])
    assert np.all(a[:, :, 1:] == x[:, :, :-1])
    assert np.all(a[1:, :, 0] == x[:-1, :, 2])
    assert np.all(x == (a + b + (win[t, edge] ^ (homes > lab))) // 2)
    # Address each side separately in the permanent seam frame.
    pairs = np.empty((n, 480, 2), int)
    pairs[t, edge, (homes > lab).astype(int)] = w
    assert np.all(
        pairs[t, edge, (homes < lab).astype(int)] == 27 * b + 9 * a + 3 * y + x
    )
    final = x[:, :, 2]
    assert np.all((hand != 0) == ((a != x).any(2) & (final == 1)))
    assert np.all(final[:-1].max(1) == 2) and np.all(final.min(1) == 0)
    assert final[-1].max() == 1 and np.count_nonzero(final[-1] == 0) == 18
    assert np.count_nonzero((a == 2) & (b == 0)) == 41
    # Only six closing panels were exported. These fix priority through 7.
    peers = np.asarray(info["partners"])
    left = np.arange(320)[:, None]
    d = final[:6, :, None] - final[:6, peers]
    merit = d * np.sign(peers - left) * data["close"][:, addr[left, peers]] - abs(d) / 2
    expected = np.take_along_axis(peers[None], np.argsort(-merit, kind="stable"), 2)
    assert np.array_equal(lab[0], peers) and np.array_equal(lab[1:7], expected)
    return pairs[4, :, 0] // 3 % 3 - pairs[4, :, 0] // 27


def test_every_intervention_and_custody():
    info, addr, prior = _ordinary()
    meta = json.loads((VIEW / "manifest.json").read_bytes())
    for k, p in (
        ("prior", settle.ROOT / "manifest.json"),
        ("source", settle.ROOT / (KEY + ".npz")),
        ("plan", HERE / "PLAN.md"),
    ):
        assert meta[k] == sha256(p.read_bytes()).hexdigest()
    cases = meta["cases"]
    assert list(cases) == [f"{i:03}" for i in range(128)]
    assert cases["000"]["seals"][:2] == settle.cases(settle.ROOT)[KEY]["seals"]
    seats, settings, words = Counter(), set(), set()
    local = defaultdict(set)
    common = prior["lo"] > prior["hi"]
    with ZipFile(VIEW / "recordings.zip") as archive:
        assert archive.namelist() == [k + ".npz" for k in cases]
        for mask, (key, row) in enumerate(cases.items()):
            assert row["setting"] == mask and row["strict"] == 41
            seals, n = row["seals"], row["writes"]
            assert [s["receiver"] for s in seals] == [0, 319, 294, 295]
            assert len({s["active_sha256"] for s in seals}) == 1
            assert all(s["last_repair"] == n < s["seal"] for s in seals)
            blob = archive.read(key + ".npz")
            assert sha256(blob).hexdigest() == row["file"]
            with np.load(BytesIO(blob)) as src:
                d = dict(src)
            gain = _whole(info, addr, d, n)
            if mask == 0:
                ordinary, g0 = d, gain
                for k, v in prior.items():
                    np.testing.assert_array_equal(v[: len(d[k])], d[k])
            for k, end in zip(
                ("word", "lab", "hand", "rate", "close"), (4, 5, 4, 5, 4)
            ):
                np.testing.assert_array_equal(d[k][:end], ordinary[k][:end])
            # Both offers swap, including offers on the branch that stays idle.
            flips = np.zeros((5, 480), bool)
            flips[4, EDGES] = (mask >> np.arange(7)) % 2 == 1
            for k, other in (("lo", "hi"), ("hi", "lo")):
                expected = np.where(flips, prior[other][:5], prior[k][:5])
                assert np.array_equal(d[k][:5], expected)
            win = np.unpackbits(d["winner"], axis=1)
            settings.add(bytes(win[4, EDGES]))
            win[:5] ^= flips
            m = min(n, len(common))
            assert np.array_equal(win[:m], common[:m])
            if n > m:
                common = win
            # The same earlier field and measurement errors give unit central
            # response to signed gain at this close and the next two offers.
            for k, t in (("close", 4), ("lo", 5), ("hi", 5)):
                np.testing.assert_allclose(
                    d[k][t] - ordinary[k][t], gain - g0, atol=2e-14, rtol=0
                )
            seat = _tree(d)
            seats[seat] += 1
            if seat in (213, 221):
                assert n == 47
                # No remote records or end-of-settlement symbols.
                symbols = np.column_stack(
                    [d[k][:36, 295] for k in ("lab", "word", "hand")]
                )
                local[seat].add(tuple(map(tuple, symbols)))
            words.add(d["word"][4].tobytes())
    assert seats == Counter({j: 16 for j in SEATS})
    assert len(settings) == 128 and len(words) == 8
    (first,), (second,) = local[213], local[221]
    assert first[:35] == second[:35]
    assert first[35][:6] == (292, 293, 294, 30, 40, 40)
    assert second[35][:6] == (293, 294, 292, 40, 40, 40)
