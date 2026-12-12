"""Two tests at the lower single on footprint 79044661257994."""

import argparse
from itertools import product
import json
from pathlib import Path
import subprocess

import numpy as np
from sympy import I, Rational, SparseMatrix, eye, zeros

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from ....electric import CHARGE_THIRDS as Q, repair_terms, swap_term
from ...row_01.regional_moments import calibrated_turns
from ..catalogue_balance import listeners as l

HERE = Path(__file__).parent
SOURCE = "8eb608970003b10b545c3a53aa3fdf0a4059ac1a283bf253e68fb5349ff2a974"
N = (0, 1, 1, 1, 1, 1, 2)
V, U, L, D = 0, 4, 5, 6


def columns():
    for a, b in product(range(7), repeat=2):
        for op, terms in (
            ("repair", repair_terms(a, b)),
            ("exchange", [swap_term(a, b)]),
        ):
            for t in terms:
                assert t.flux == Q[t.left] - Q[a] == Q[b] - Q[t.right]
                assert N[t.left] + N[t.right] == N[a] + N[b]
                assert 2 * t.amplitude in (-1, 1, 2)
                yield [
                    op,
                    a,
                    b,
                    t.left,
                    t.right,
                    t.flux,
                    *(t.collar or (None, None)),
                    int(2 * t.amplitude),
                ]


def echo():
    # Common incoming field. Orthogonal material, flux and collar labels.
    records, entries = {}, {}
    for op, a, b, x, y, f, coin, collar, twice in columns():
        if op == "repair":
            j = records.setdefault((x, y, f, coin, collar), len(records))
            entries[j, 7 * a + b] = twice
    w = SparseMatrix(len(records), 49, entries) / 2
    assert w.T * w == eye(49)
    j = zeros(49).row_join(w.T).col_join(w.row_join(eye(w.rows) - w * w.T))
    assert j.T == j and j * j == eye(j.rows)
    labels = list(product(range(7), repeat=2)) + list(records)
    loads = [N[t[0]] + N[t[1]] for t in labels]
    assert all(loads[i] == loads[k] for i, k in j.todok())
    return j


def different_loads(j):
    # Grant coherence between two inputs with the same charge and partner.
    # Both the source and the extra mixing detector are sensitivity controls.
    l0, d0 = 7 * L + V, 7 * D + V

    def outputs(z):
        v = zeros(j.rows, 1)
        v[l0], v[d0] = z, z**2
        return j * v

    def bins(v):
        return [abs(a) ** 2 / 2 for a in v]

    def mixer(v):
        # Undo the echo and project on (L,V + D,V)/sqrt(2).
        x = j.T * v
        return abs(x[l0] + x[d0]) ** 2 / 4

    records = [outputs(z) for z in [1, I, -1, -I]]
    expected = bins(records[0])
    assert sum(expected) == 1 and all(bins(v) == expected for v in records)
    p = [mixer(v) for v in records]
    assert p == [1, Rational(1, 2), 0, Rational(1, 2)]
    return dict(
        unchanged_bins=len(expected),
        nonzero_bins=sum(1 for x in expected if x),
        external_mixer_plus=[str(x) for x in p],
    )


def phases(sign):
    """Compile all antipodal words. Include the determinant at the double."""
    if sign == 0:
        return np.ones(7, complex)
    _, frame = oriented_cell_frames()
    turns, _, measured = calibrated_turns()
    assert tuple(measured) == Q
    words = []
    for p in range(12):
        (q,) = (j for j in range(12) if frame[:, j] == -frame[:, p])
        i = int(sign < 0)
        w = turns[2 * q + i] @ turns[2 * p + i]
        np.testing.assert_allclose(
            w, np.eye(2) * np.exp(-1j * sign * np.pi / 6), atol=1e-13, rtol=0
        )
        words.append([w[0, 0], w[1, 1], np.linalg.det(w)])
    z = np.ones(7, complex)
    z[U:] = words[0]
    return z


def fringe(lead, sign=0, offset=1, pulse_h=False, marked=False):
    # The order bit is erased coherently unless a separate path marker survives.
    pulse = phases(sign)
    out = {}
    for case in lead["cases"]:
        if case["wait"] != 1 or case["atH"] != U:
            continue
        assert all(case["same"]) and case["probability"] == 0.5
        arms = []
        for order in ["early", "late"]:
            a, h, b, c = case[order]["held"]
            assert (a, h, b, c) == ((V, U, L, V) if order == "early" else (V, V, D, V))
            assert swap_term(b, V).flux == 3
            z = offset ** sum(N[s] for s in (a, h, b, c))
            arms.append(z * pulse[b] * (pulse[h] if pulse_h else 1))
        # Both orders end with the same strict output, including each coin.
        for axis, ref in [("X", 1), ("Y", 1j)]:
            bins = [0.0, 0.0]
            for t in repair_terms(D, V):
                if t.right != U:
                    continue
                assert t.left == L and t.flux == 0
                e, d = complex(t.amplitude) * np.array(arms)
                for k, s in enumerate([1, -1]):
                    bins[k] += (
                        abs(e) ** 2 + abs(d) ** 2
                        if marked
                        else abs(e + s * ref * d) ** 2
                    ) / 4
            assert abs(sum(bins) - 0.5) < 1e-13
            out[axis] = [round(float(p), 12) for p in bins]
    assert set(out) == {"X", "Y"}
    return out


def witness():
    # The sharp non-weak label can be any colour. The cut change is the same.
    moves = {swap_term(L, c).flux for c in range(7) if Q[c] == 1}
    mirror = sorted({q - Q[U] for q in Q})
    assert moves == {4} and -4 not in mirror
    assert swap_term(L, V).flux == -swap_term(U, D).flux == 3
    # Even an arbitrary common transformed starting charge fails one of the two contacts.
    assert all(not {q - 3, q - 4}.issubset(Q) for q in Q)
    return dict(
        first=1553752664,
        neighbour=1553752996,
        slots=[0, 2],
        change=moves.pop(),
        reversed_from_upper=mirror,
        weak_control=[3, -3],
        archived_blank=[1553752664, 1553752667, 3, -3],
        archived_colour=[1553752999, 1553752996, 4, -4],
    )


def verify_source(collider):
    get = l.native(l.ARCHIVE, collider.resolve() / "docs/LSS")
    l.geometry(get)
    a, peers, _, reverse, row, e = get(l.A)
    b, adjacent, _, back, other, f = get(peers[0])
    assert (a, b, reverse[0], adjacent[2], back[2]) == (
        1553752664,
        1553752996,
        2,
        l.A,
        0,
    )
    assert (row[4] >> 4, other[6] >> 4, row[7] & 1, (other[7] >> 2) & 1) == (0, 0, 1, 1)
    assert (row[1], e[6], other[1], f[6]) == (1, -3, 1, 1)
    # Two distinct sharp bookings on the same rim, both restored.
    for i, t, expected in [(l.A, l.B, 3), (adjacent[1], peers[0], 4)]:
        x, links, _, rev, r, u = get(i)
        y, back_links, _, back_rev, s, v = get(t)
        assert (x, y) == ((a, 1553752667) if expected == 3 else (1553752999, b))
        m, n = u[7], v[7]
        assert 0 <= m < 3 and 0 <= n < 3
        assert (links[m], rev[m], back_links[n], back_rev[n]) == (t, n, i, m)
        assert ((r[7] >> m) & (s[7] >> n) & 1) and (r[1], u[6]) == (1, -3)
        assert (u[3], v[3], u[4], v[4]) == (expected, -expected, 0, 0)
        assert v[6] - u[6] == expected
    data = json.loads(subprocess.check_output(["node", HERE / "columns.mjs", collider]))
    assert sorted(columns()) == sorted(data)


def run():
    lead = json.loads(l.checked((l.HERE / "supplier.json").read_bytes(), SOURCE))
    assert lead["manifest_sha256"] == l.MANIFEST and lead["lead"] == 79044661257994
    j = echo()
    settings = dict(
        idle={},
        positive=dict(sign=1),
        negative=dict(sign=-1),
        both=dict(sign=1, pulse_h=True),
        copied=dict(sign=1, marked=True),
    )
    readings = {k: fringe(lead, **kw) for k, kw in settings.items()}
    shifted = {k: fringe(lead, offset=1j, **v) for k, v in settings.items()}
    assert readings == shifted
    return dict(
        release=l.RELEASE,
        run=l.RUN,
        manifest_sha256=l.MANIFEST,
        lead=lead["lead"],
        supplier_sha256=SOURCE,
        scope="Coherent replicas. Joint probabilities with H upper.",
        echo_dimension=j.rows,
        echo_nonzero=len(j.todok()),
        fringes=readings,
        unchanged_with_quarter_turn_per_load=readings == shifted,
        supplied_coherence=different_loads(j),
        mirror_test=witness(),
        rest_energy=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    verify_source(args.collider)
    receipt = HERE / "readings.json"
    data = json.dumps(run(), indent=2) + "\n"
    if args.verify:
        assert receipt.read_text() == data
    else:
        receipt.write_text(data)
