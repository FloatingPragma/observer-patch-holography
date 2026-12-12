"""Infer a transfer ratio from source signs alone. Run with -m or pytest."""

from hashlib import sha256
from itertools import product
from pathlib import Path
from struct import pack
import argparse
import json

import numpy as np

from model.experiments.joined_seam.replay import charged_write
from model.candidate_laws.reciprocal_seam.openwave.row_04.local_copies import read
from model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit import acquire


ROOT = Path(__file__).resolve().parents[2]
BITS = np.array(list(product((0, 1), repeat=3)))
FLIP = [4, 2, 1]


def signs(raw):
    # The published axis order is I, X, Y, Z. Read six single-site signs.
    t = np.asarray(raw).reshape(4, 4, 4)
    return np.array(
        [a[1, 0, 0] + 1j * a[2, 0, 0] for a in (t, t.swapaxes(0, 1), t.swapaxes(0, 2))]
    )


def first(z, a, b):
    # Only the first two sites enter. Work on the unwrapped branch.
    slope = np.log(z[1] / z[0])
    xx = -slope.real / (b[1] - b[0])
    xd = -slope.imag / (a[1] - a[0])
    predicted = z[0] * np.exp(-xx * (b[2] - b[0]) - 1j * xd * (a[2] - a[0]))
    return xx, xd, predicted


def second(z, p, i):
    # At sites i=0,1 compare the two orders at 1-i. Site 2 is a control.
    curvature = np.angle(z[2] * z[0] * z[1].conj() ** 2)
    np.testing.assert_allclose(curvature[::2], curvature[1::2], atol=3e-10, rtol=0)
    lo, hi = curvature[::2]
    cross = p[i, 1 - i]
    return (hi - lo) / (2 * cross), (hi + lo) / (2 * (p[i, i] + cross))


def material():
    # No electric data in this assignment. Absorb the minus of the first order.
    terms = charged_write(6, 0)
    for coin in [0, 1]:
        assert terms[coin, 2, 5, 4] * 2 == -1 and terms[coin, 2, 4, 5] * 2 == 1
    assert len(terms) == 4


def provenance(contacts, ratio):
    # A separate audit after inference. In the archive a shot key selects
    # the weak order, not the completed load or the sign of the collar.
    source = ROOT / "row_23/pair_response/readings.json"
    assert (
        acquire.digest(source)
        == "2c92ad405dd496d43e79952b96cafcccc10df4eb57bfe1bb778a7b38dbc75ac4"
    )
    column = json.loads(source.read_bytes())["strict_columns"]["double_to_vacancy"]
    for term in column["terms"]:
        bit = int(term["left"] == "upper weak")
        assert bit == int(term["right"] == "lower weak")
        assert term["amplitudeHalves"] == 2 * bit - 1
        assert (term["changeThirds"] != 0) == bool(bit)
    seed = 2026120113
    with np.load(
        ROOT.parent / "runs" / f"level1-seed{seed}.npz", allow_pickle=False
    ) as bank:
        for i, j in contacts:
            (s,) = np.flatnonzero(bank["neighbors"][i] == j)
            r = bank["reverse"][i, s]
            archived = bank["electric"]
            assert archived[i, s] == -archived[j, r]
            shot = sha256(b"reciprocal-seam-electric\0" + pack("<4Q", seed, 0, i, j))
            bit = shot.digest()[0] & 1
            inferred = (1 + (2 * bit - 1) * ratio) / 2
            assert abs(inferred - archived[i, s] / (-int(archived[i, 5]))) < 1e-10
            print(
                "archive",
                (i, j),
                "shot-zero order",
                bit,
                "outward",
                int(archived[i, s]),
            )


def replay(mounted=False):
    material()
    t, c, area, div, contacts, digest = acquire.chart(1, mounted)
    assert contacts == {(1, 3): 1, (10, 11): 1, (25, 66): 1}
    latest = read.HERE / "result.json"
    older = ROOT / "row_23/released_onset/records.json"
    assert (
        acquire.digest(latest)
        == "d8a690bf012f555dc2d793f616f591a601c22262406ed9573ccd6cb469d70e21"
    )
    assert (
        acquire.digest(older)
        == "82b5a7fa61678a1aeb1699ff5e298abc8513364dae501f0fdc5f0262a960dfb7"
    )
    new, old = [json.loads(f.read_bytes()) for f in (latest, older)]
    assert new["archive_sha256"] == digest
    assert new["manifest_sha256"] == old["manifest_sha256"] == acquire.PINS[0]
    edges = [t.seams.index(k) for k in sorted(contacts)]
    C = c.toarray()
    p = (C[edges] / area) @ C[edges].T / 9
    assert p[0, 1] < 0 and np.all(p[2, :2] == 0)
    # A unit parent inventory. Neutrality fixes the equal returns.
    q = np.zeros(len(t.owners))
    assert new["guards"] == [0, 2, 4, 5, 6, 7, 8, 9, 12]
    q[[i for i, _ in sorted(contacts)]] = -1
    q[new["guards"]] = 1 / 3
    e = np.linalg.lstsq(div.toarray(), q, rcond=None)[0]
    assert max(abs(div @ e - q)) < 1e-12 and max(abs(C.T @ e)) < 1e-12
    a = 1 + 2 * e[edges]
    # Chart-only visibility, independent of the action conversion.
    M = C / np.sqrt(area)
    k, V = np.linalg.eigh(M.T @ M)
    assert abs(k[0]) < 1e-12 < k[1] and k[-1] < 9
    k = k[1:]
    b = ((M[edges] @ V[:, 1:]) ** 2 / np.sqrt(k * (1 - k / 36))).sum(axis=1) / 6
    z = signs(new["source"])
    xx, xd, third = first(z, a, b)
    assert abs(third - z[2]) < 2e-11 and abs(xd) > 0.01
    print("source signs", z, "held error", abs(third - z[2]), "x/d", xx / xd)
    provenance(contacts, xx / xd)

    # Compare the two older directions, retaining every spectator order.
    observed = []
    for i, owners in enumerate(sorted(contacts)):
        groups = {
            tuple(row["other_words"]): row["counts"][:3]
            for row in old["arms"]
            if row["owners"] == list(owners)
        }
        x, plus, minus = (
            np.array([groups[bs] for bs in product((0, 1), repeat=2)]).transpose(
                2, 1, 0
            )[:3]
            / old["divisions"]
        )
        g = 2 * x - 1 + 1j * (minus - plus)
        observed.append(g)
        assert np.max(abs(abs(g[1]) - abs(z[i]))) < 3e-11
        if i < 2:
            u, v = second(g, p, i)
            print("two intervals", owners, "x/d", u / v)
            np.testing.assert_allclose([u, v], [xx, xd], atol=3e-10, rtol=0)
        else:
            assert np.max(abs(g - g[:, :1])) < 3e-11

    # A different calculation drives all eight histories through the modal law.
    f = read.loc.Field(C, area, t.seams, 1)
    R = f.u[edges] / np.sqrt(f.k)
    gradient = np.eye(3) - R @ R.T

    def forward(u, v, n, background, scale=1, bias=0):
        j = u + (v - u) * BITS
        alpha = j @ f.write[:, edges].T
        turn = f.phase**n
        price = (j * (j @ gradient + 2 * background)).sum(axis=1)
        angle = scale * (-n * price / 108 + abs(alpha) ** 2 @ turn.imag)
        return read.tomography(np.sqrt(scale) * alpha * (turn - 1), angle + bias)

    for u, v in [
        (0, 3),
        (3, 0),
        (0.75, 2.25),
        (1, 2),
        (1.5, 1.5),
        (-1.5, 4.5),
        (-1, 1),
    ]:
        x, d = v - u, v + u
        raw = forward(u, v, 1, d * e[edges])
        report = signs(raw) * 0.8 * np.exp(0.3j)
        aa, bb, held = first(report, a, b)
        assert abs(held - report[2]) < 2e-11
        expected = [x * x / 108, x * d / 108]
        np.testing.assert_allclose([aa, bb], expected, atol=2e-11, rtol=0)
        assert (abs(aa - abs(bb)) < 1e-10 and aa > 1e-9) == (u * v == 0)
        for i in [0, 1]:
            keep = np.where(BITS[:, i] == 0)[0]

            def conditional(n, offset):
                rho = read.pointer(forward(u, v, n, offset))
                return 8 * rho[keep + FLIP[i], keep]

            bank = np.array(
                [conditional(n, np.array([1.0, -2.0, 3.0])) for n in range(3)]
            )
            np.testing.assert_allclose(second(bank, p, i), expected, atol=2e-10, rtol=0)
            if u == 0:
                np.testing.assert_allclose(raw, new["source"], atol=1e-11, rtol=0)
                np.testing.assert_allclose(
                    [conditional(n, 0) for n in range(3)],
                    observed[i],
                    atol=3e-11,
                    rtol=0,
                )
            if u == 0.75:
                bank[2] *= np.exp(0.002j)
                assert abs(second(bank, p, i)[1] - bb) > 0.01

    # After exploring the ambiguity, compute the offsets from just the chart,
    # the prepared background and the control's action conversion.
    quarter = forward(0.75, 2.25, 1, 3 * e[edges], 4)
    alias = forward(0.75, 2.25, 1, 3 * e[edges], 4, BITS @ a / 12)
    assert max(abs(signs(quarter) - z)) > 0.05
    np.testing.assert_allclose(alias, new["source"], atol=1e-11, rtol=0)
    print(
        "all 64 signs, quarter with changed scale and site phases",
        np.max(abs(np.subtract(alias, new["source"]))),
    )
    # Match both preparations across all three waits with local phase changes.
    for vacuum in (np.zeros(3), 3 * e[edges]):
        for n in range(3):
            response = n * np.eye(3) - (n == 2) * p
            bias = BITS @ (response.sum(axis=1) + 2 * n * vacuum / 3) / 12
            np.testing.assert_allclose(
                forward(0, 3, n, vacuum),
                forward(0.75, 2.25, n, vacuum, 4, bias),
                atol=1e-11,
                rtol=0,
            )


def test_source_signs():
    replay()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", action="store_true")
    replay(parser.parse_args().archive)
