"""Replay archived SWAP and polarization records and compare a signed energy analyzer."""

from functools import cache
import json

import numpy as np
from scipy.spatial.transform import Rotation

from workspace import USB, digest, result
from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model.carrier import federation
from model.experiments.mamenas_visser_formation.deep import schedule
from model.experiments.mamenas_visser_formation.reference import BASE, operators

POP = np.array([x.bit_count() for x in range(256)])
READS = 256


@cache
def rotation(p, q, k, s):
    sl = slice(3 * s, 3 * s + 3)
    a = operators(p, q, k, 8)[s][sl, sl]
    assert np.max(abs(a.imag)) < 1e-13
    return a.real


def service(stock, sectors, p, q, a, b, counts):
    for n in np.unique(counts):
        if n == 0:
            continue
        at = counts == n
        ends = np.concatenate((a[at], b[at]))
        for s in (0, 1):
            group = ends[sectors[ends] == s]
            stock[group] = stock[group] @ rotation(p, q, int(n), s).T


def survey(stock, sector, rng, only_port=None):
    n = len(stock)
    samples = []
    for s in (0, 1):
        ids = []
        probs = []
        for p in range(12):
            if only_port is not None and p != only_port:
                continue
            edge = (
                (4, 5)
                if only_port is not None
                else next(e for e in mv.LABELLING if p in e)
            )
            sl = slice(3 * s, 3 * s + 3)
            v = Rotation.from_matrix(
                mv.seam_kraus(edge, np.sqrt(2))[s][sl, sl].real
            ).as_rotvec()
            g = np.linalg.norm(v)
            modes = np.linalg.eigh(1j * mv.hat(v / g))[1]
            loc = np.where((np.arange(n) % 12 == p) & (sector == s))[0]
            one = abs(stock[loc] @ modes.conj()) ** 2
            mirror = abs(stock[loc].conj() @ modes.conj()) ** 2
            np.testing.assert_allclose(one, mirror[:, ::-1], atol=2e-14, rtol=0)
            if len(loc):
                probs.append(one)
                ids.extend(loc)
        ps = np.concatenate(probs) if probs else np.empty((0, 3))
        d = ps[:, -1] - ps[:, 0]

        def read(p):
            # Independent copies of the archived material, conditional on each observed word.
            neg = rng.binomial(READS, p[:, 0].clip(0, 1))
            z = rng.binomial(
                READS - neg,
                np.divide(
                    p[:, 1],
                    p[:, 1] + p[:, 2],
                    out=np.zeros(len(p)),
                    where=(p[:, 1] + p[:, 2]) > 0,
                ).clip(0, 1),
            )
            return [int(neg.sum()), int(z.sum()), int((READS - neg - z).sum())]

        samples.append(
            dict(
                sector=s,
                ports=len(ps),
                angle_radians=g,
                exact_mean_signed=float(g * d.mean()) if len(ps) else 0.0,
                exact_rms_of_local_mean=float(g * np.sqrt(np.mean(d * d)))
                if len(ps)
                else 0.0,
                native_line_counts=read(ps),
                conjugate_line_counts=read(ps[:, ::-1]),
            )
        )
    return samples


def replay_one(level, haar, meter_rng):
    name = f"L{level}.{'haar' if haar else 'deep'}.native.npz"
    path = USB / name
    fingerprint = json.loads((USB / "manifest.json").read_text())["files"][name][
        "sha256"
    ]
    assert digest(path) == fingerprint
    board = federation(level)
    c = board.cells
    seq, _ = schedule(board)
    rng = np.random.default_rng(BASE + 100 + level)
    with np.load(path) as d:
        sectors = ((d["words"][:, None] >> np.arange(12)) & 1).ravel()
        ab = d["AB_minus_masks"]
        clicks = d["polarization_click_words"]
        if haar:
            z = d["source_amplitudes"]
            axis = np.take_along_axis(
                z.reshape(-1, 2, 3), sectors[:, None, None], axis=1
            ).reshape(-1, 3)
            axis /= np.linalg.norm(axis, axis=1)[:, None]
            stock = axis.copy()
            for p in range(0, 12, 2):
                a = 12 * np.arange(c) + p
                b = a + 1
                service(
                    stock,
                    sectors,
                    p,
                    p + 1,
                    a,
                    b,
                    POP[d["first_matching_AB_minus_masks"][:, p // 2]],
                )
        else:
            axis = np.zeros((board.n, 3), complex)
            axis[:, 0] = 1
            stock = axis.copy()
    rows = []
    for sweep in range(16):
        order = seq if sweep % 2 == 0 else [*reversed(seq[:-1]), seq[-1]]
        for grouping in order:
            for p, q, a, b, ids in grouping:
                ov = abs(np.einsum("ni,ni->n", stock[a].conj(), stock[b])) ** 2 * (
                    sectors[a] == sectors[b]
                )
                negative = (
                    rng.random((len(a), 8)) < np.clip((1 - ov) / 2, 0, 1)[:, None]
                )
                np.testing.assert_array_equal(
                    np.packbits(negative, axis=1, bitorder="little")[:, 0],
                    ab[sweep, ids],
                )
                service(stock, sectors, p, q, a, b, negative.sum(axis=1))
        y = 1 - abs(np.einsum("ni,ni->n", axis.conj(), stock)) ** 2
        polar = rng.random((2, c, 12)) < np.clip(y.reshape(c, 12), 0, 1)
        np.testing.assert_array_equal(polar @ (1 << np.arange(12)), clicks[sweep])
        if sweep in (0, 3, 7, 15):
            rows.append(
                dict(
                    sweep=sweep + 1,
                    all_registered_axes=survey(stock, sectors, meter_rng),
                    probe_five_axis_four_five=survey(
                        stock, sectors, meter_rng, only_port=5
                    ),
                )
            )
        if not haar:
            assert np.max(abs(stock.imag)) == 0.0
    return dict(
        file=name,
        sha256=fingerprint,
        archive_signs_reproduced=ab.size * 8,
        archive_polarization_clicks_reproduced=clicks.size * 12,
        rows=rows,
    )


def run():
    rng = np.random.default_rng(190039992)
    return dict(
        copies_per_site=READS,
        seed=190039992,
        surveys=[
            replay_one(level, haar, rng) for level in (0, 2) for haar in (False, True)
        ],
    )


if __name__ == "__main__":
    result("row19_overlap/formation", run())
