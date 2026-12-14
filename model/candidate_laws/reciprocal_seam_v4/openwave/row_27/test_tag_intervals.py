"""Check the continuing trial against one fixed first colour and a sign reading."""

import json

import numpy as np

from . import tag_intervals as m

DATA = json.loads(m.OUT.read_bytes())


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=3e-13)


def test_continue_both_records():
    # Colour symmetry permits one first tag. Derive the two gates directly
    # and advance without replacing anything between counts 3 and n.
    eye = np.eye(27)
    idx = np.arange(27).reshape((3,) * 3)
    a, b = [eye[idx.swapaxes(i, i + 1).ravel()] for i in (1, 0)]
    gates = [(eye + 1j * s) / np.sqrt(2) for s in (a, b)]
    x = np.diag([1, 0, 0])
    detector = np.kron(np.eye(9), x)
    odd = (eye - a) / 2
    signs = m.c.a
    for k, r in DATA["trials"].items():
        p = m.c.prepare()[1] @ m.c.SPECTRUM if k == "reference" else 4 / 13
        pair = (1 - p) * signs.EVEN / 6 + p * signs.ODD / 3
        for j, arm in enumerate(("after_blank", "after_tag")):
            y = np.kron(x if j else np.eye(3) / 3, pair)
            for g in (*gates, gates[0]):
                y = g @ y @ g.conj().T
            hit = r["first_match"][-1][j]
            close(hit, (5 + 3 * p) / 12 if j else 1 / 3)
            for mark, col, f in [
                (detector, "hit_and_match", hit),
                (eye - detector, "miss_and_match", 1 - hit),
                (eye, "without_first_read", 1),
            ]:
                z = mark @ y @ mark
                close(np.trace(z), f)
                t = 3
                for row in r["second"]:
                    while t < row["send"]:
                        g = gates[t % 2]
                        z = g @ z @ g.conj().T
                        t += 1
                    u = np.trace(z @ odd)
                    close(row[arm][col], [f / 3, (5 * f + 3 * u) / 12])


def test_windows_and_controls():
    m.c.d.check(m.run(), DATA)
    assert DATA["proper_clock_ratio"] is None
    for r in DATA["trials"].values():
        close(r["first_match"][:-1], 1 / 3)
        rows = {row["send"]: row for row in r["second"]}
        assert {n: a["read"] for n, a in rows.items()} == {
            63: 65,
            64: 67,
            65: 67,
            66: 69,
            128: 131,
        }
        for row in rows.values():
            for label in ("after_tag", "after_blank"):
                a = row[label]
                close(a["second_match"][:-1], 1 / 3)
                close(a["second_match"][-1][0], 1 / 3)
                close(
                    np.add(a["hit_and_match"], a["miss_and_match"]),
                    a["second_match"][-1],
                )
                for name in ("hit_and_match", "miss_and_match"):
                    blank, tag = a[name]
                    assert tag - blank > 0.05
            close(
                row["after_tag"]["without_first_read"],
                row["after_blank"]["without_first_read"],
            )
        for label in ("after_tag", "after_blank"):
            close(
                rows[64][label]["second_match"][-1], rows[65][label]["second_match"][-1]
            )
            assert (
                abs(
                    rows[64][label]["second_match"][-1][1]
                    - rows[64][label]["without_first_read"][1]
                )
                > 0.00026
            )
        # Per-phase equal travel time in bins (k−1,k] implies a ratio in
        # ((D-1)/n,(D+1)/n). A single phase-independent value fails.
        for n in (64, 128):
            dt = rows[n]["read"] - 3
            assert ((dt - 1) / n, (dt + 1) / n) == (1 - 1 / n, 1 + 1 / n)
        assert (
            rows[64]["read"] - rows[63]["read"] - 1
            >= rows[65]["read"] - rows[64]["read"] + 1
        )
