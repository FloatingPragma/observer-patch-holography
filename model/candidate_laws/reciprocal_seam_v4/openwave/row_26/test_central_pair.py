"""Cross-check the central records with full colour words and held 288 trials."""

import json
import numpy as np

from . import central_pair as c, six_radii as s
from ..row_27 import echo_depth


def test_sources_and_held_prediction():
    data = json.loads(c.OUT.read_bytes())
    assert c.read() == data
    for name, d, ref in c.cases():
        row = data["trials"][name]
        q, flux, p, *_ = s.scores(d)
        _, flux2, p2, *_ = s.scores(d, 0)
        assert c.pack(q[:3]) == row["energy_end_to_centre"] == c.pack(q[3:][::-1])
        assert c.pack(q.sum()) == row["Q_change"]
        assert c.pack((p + p2) / 2) == [row["pressure"]] * 6
        assert c.pack([flux, flux2]) == [[0] * 7] * 2
        assert c.pack(s.RADII * (s.COUNTS @ q) / 4) == row["D"]
        a, _, b = echo_depth.local(d, 0, 5, reference=ref)
        assert c.pack(b - a) == row["predicted_288_five"]


def test_full_words_and_nulls():
    digits = np.indices((3,) * 6).reshape(6, -1)
    ids = 3 ** np.arange(5, -1, -1)
    hit = digits[2] == 1
    support = np.flatnonzero((digits[2] < 2) & (digits[3] < 2))
    flip = (
        support
        + (1 - 2 * digits[2, support]) * ids[2]
        + (1 - 2 * digits[3, support]) * ids[3]
    )
    for name, d, ref in c.cases():
        idle = c.pack([ref, 2 * d[2, 3].real])
        for z in (-1j, 1j):
            assert c.pack(c.observe(d, ref, z, last=s.EYE)) == idle
            assert c.pack(c.observe(d, ref, z, sites=range(6))) == idle
            if name in ("outer", "middle"):
                assert not d[2:4, 2:4].any()
            v = np.eye(729, dtype=complex)[:, ids]
            v *= z ** (hit.astype(int) + (digits[3] == 1))[:, None]
            for j in [0, 2, 4, 1, 3]:
                v = (v + 1j * v[s.SWAP[j]]) / (1 + 1j)
            h = ref + np.trace(v[hit].conj().T @ v[hit] @ d).real
            x = np.trace(v[flip].conj().T @ v[support] @ d).real
            assert c.pack([h, x]) == c.pack(c.observe(d, ref, z))


def test_sharp_starts():
    for start, key in [(2, "even_inner"), (3, "inner")]:
        for side in [False, True]:
            rho, _ = c.central_record.pulse_table(start, side)
            assert np.array_equal(rho, dict(s.launches())["dephased" if side else key])


def test_arbitrary_diagonal_background():
    # Enumerate the 729 words with independent registered swaps.
    from fractions import Fraction as R

    digits = np.indices((3,) * 6).reshape(6, -1)
    for row in c.diagonal_backgrounds():
        members = np.flatnonzero(
            np.all(
                [
                    np.sum(digits == i, axis=0) == n
                    for i, n in enumerate(row["occupations"])
                ],
                axis=0,
            )
        )
        for perm in s.SWAP:
            assert np.array_equal(np.sort(perm[members]), members)
            same = R(int(np.sum(perm[members] == members)), len(members))
            repeat = (1 + same) / 8 + R(1, 2)
            assert repeat == R(row["repeat"])
            delta = (1 - same) / 2 - R(1, 3)
            for name, d, ref in c.cases():
                if ref != 1 / 3:
                    continue
                out = c.trial(d, ref)
                (lo, x), (hi, y) = np.array(out["pair"]) / c.UNIT
                p = float((1 - same) / 2) + out["rates"][2] / c.UNIT
                recovered = 6 * x + y + 2 * (lo - hi) + 16 * (p - 1 / 3)
                assert (
                    abs(recovered - out["Q_change"] / c.UNIT - 16 * float(delta))
                    < 1e-13
                )
    # Solo protocol, with the path through 290 reconstructed in all 729 words.
    for _, d, ref in c.cases():
        hit = np.indices((3,) * 6).reshape(6, -1)[2] == 1
        for a, b in [(1, 1), (-1, 1), (1, 1j), (1j, 1)]:
            v = np.eye(729, dtype=complex)[:, 3 ** np.arange(5, -1, -1)]
            for z, edges in [(a, (0, 2, 4)), (b, (1, 3))]:
                v[hit] *= z
                for j in edges:
                    v = (v + 1j * v[s.SWAP[j]]) / (1 + 1j)
            h = ref + np.trace(v[hit].conj().T @ v[hit] @ d).real
            assert c.pack(h) == c.pack(c.observe(d, ref, a, b, (2,))[0])
