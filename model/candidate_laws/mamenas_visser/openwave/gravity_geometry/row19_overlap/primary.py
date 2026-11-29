"""A randomized initial native repair and third-port response on archived formation cells."""

import hashlib
import json
import math

import numpy as np

from workspace import USB, result
from model.candidate_laws.mamenas_visser import candidate as mv
from scipy.spatial.transform import Rotation
from formation import rotation

BLOCK = 2**18
COPIES = 16
ALPHA = 0.01
LOGS = np.array([math.log(4 / 3), math.log(2 / 3), math.log(2)])
MAX_TESTS = 35
PORT = 5


def gather(level, rng):
    n = 20 * 4**level
    path = USB / f"L{level}.internal"
    assert path.stat().st_size == n * 9
    a = np.memmap(path, mode="r", dtype=np.uint8, shape=(n, 9))
    startstop = (
        [(0, n)]
        if level <= 6
        else [
            (
                f * (n // 20) + (n // 20 - BLOCK) // 2,
                f * (n // 20) + (n // 20 - BLOCK) // 2 + BLOCK,
            )
            for f in range(20)
        ]
    )
    count = int(sum(hi - lo for lo, hi in startstop))
    edges = [(j, e) for j, e in enumerate(mv.LABELLING) if PORT in e]
    assert tuple(mv.LABELLING[0]) == (0, 1)
    axes = []
    gs = []
    for s in (0, 1):
        r = rotation(4, 5, 8, s)
        v = Rotation.from_matrix(r).as_rotvec()
        gs.append(float(np.linalg.norm(v)))
        axes.append(v / gs[s])
    gs = np.array(gs)
    hfile = hashlib.sha256()
    hist = np.zeros(3, np.int64)
    full = np.zeros((8, 2), np.int64)
    original = np.zeros((3, 3), np.int64)
    spins = np.zeros((3, 2, 3), np.int64)
    xmodel = np.zeros(3)
    abmodel = np.zeros((3, 2))
    for lo, hi in startstop:
        for off in range(lo, hi, 2**15):
            raw = a[off : min(off + 2**15, hi)]
            hfile.update(raw.tobytes())
            y = raw.astype(np.uint32)
            word = y[:, 0] + (y[:, 1] << 8)
            ab = y[:, 2] + (y[:, 3] << 8) + (y[:, 4] << 16) + (y[:, 5] << 24)
            out = y[:, 6] + (y[:, 7] << 8) + (y[:, 8] << 16)
            v0 = word & 1
            v1 = (word >> 1) & 1
            five = (word >> PORT) & 1
            diff = v0 != v1
            active = ab & 1
            assert not np.any((~diff) & active.astype(bool))
            code = diff.astype(int) + active
            hist += np.bincount(code, minlength=3)
            full += np.bincount(
                2 * (4 * v0 + 2 * v1 + five) + active, minlength=16
            ).reshape(8, 2)
            cols = [out >> p & 1 for p in (PORT, PORT + 12)]
            for i in range(3):
                mask = code == i
                original[i] += np.array(
                    [
                        np.sum(v[mask], dtype=np.int64)
                        for v in (cols[0], cols[1], cols[0] & cols[1])
                    ],
                    np.int64,
                )
            stock = np.zeros((len(word), 3))
            stock[:, 0] = 1
            for j, (p, q) in edges:
                repaired = ((ab >> j) & 1).astype(bool)
                for s in (0, 1):
                    ids = repaired & (five == s)
                    # Contract the three spin components explicitly on these
                    # large survey blocks to avoid the platform's tall-matrix BLAS kernel.
                    stock[ids] = np.einsum("ij,nj->ni", rotation(p, q, 8, s), stock[ids])
            qx = np.clip(1 - stock[:, 0] ** 2, 0, 1)
            xmodel += np.bincount(code, weights=qx, minlength=3)
            for s in (0, 1):
                ids = five == s
                m = code[ids]
                q = np.clip(1 - (stock[ids] @ axes[s]) ** 2, 0, 1)
                even = rng.binomial(COPIES, q)
                up = rng.binomial(even, 0.5)
                for slot, marks in enumerate((even - up, COPIES - even, up)):
                    spins[:, s, slot] += np.bincount(
                        m, weights=marks, minlength=3
                    ).astype(np.int64)
                abmodel[:, s] += np.bincount(m, weights=q, minlength=3)
    assert hist.sum() == count
    # Each address gives one bounded term per instrument, including all equal-sector controls.
    # First-sweep cells service their internal contacts before all intercell contact.
    width = math.sqrt(math.log(2 * MAX_TESTS / ALPHA) / (2 * count))
    signed_weights = np.array([0, -1, 1])
    px = signed_weights @ original / count
    spin_delta = (
        signed_weights @ (spins[:, :, 0] + spins[:, :, 2]) @ gs / (count * COPIES)
    )
    signed_spin = (
        signed_weights @ (spins[:, :, 2] - spins[:, :, 0]) @ gs / (count * COPIES)
    )
    xu_full = signed_weights @ xmodel / count
    abs_full = signed_weights @ abmodel @ gs / count
    info = float(hist @ LOGS / count)
    # Conditional analyzer-copy noise for source-to-measurement verification.
    assert abs(px[0] - xu_full) <= 2 * width and abs(px[1] - xu_full) <= 2 * width
    assert (
        abs(spin_delta - abs_full) <= 2 * max(gs) * width
        and abs(signed_spin) <= 2 * max(gs) * width
    )
    return dict(
        level=level,
        addresses=count,
        address_blocks=startstop,
        read_block_sha256=hfile.hexdigest(),
        file_archive_sha256=json.loads((USB / "manifest.json").read_text())["files"][
            path.name
        ]["sha256"],
        sector_0_1_5_then_active_counts=full.tolist(),
        initial_frequency_counts=hist.tolist(),
        observed_conditional_information_log_score=info,
        log_score_99=[info - width * np.ptp(LOGS), info + width * np.ptp(LOGS)],
        archived_port5_A_B_both=original.tolist(),
        archived_polarization_causal_effect=px.tolist(),
        archived_individual_polarization_99=[
            [x - 2 * width, x + 2 * width] for x in px[:2]
        ],
        word_predicted_polarization_causal_effect=xu_full,
        extra_spectral_lines=spins.tolist(),
        spectral_radians=gs.tolist(),
        native_absolute_line_causal_effect=spin_delta,
        abs_line_99=[
            spin_delta - 2 * max(gs) * width,
            spin_delta + 2 * max(gs) * width,
        ],
        word_predicted_absolute_line_effect=abs_full,
        native_signed_mean_effect=signed_spin,
        signed_mean_effect_exact=0,
    )


def run():
    rng = np.random.default_rng(19006530)
    rows = [gather(level, rng) for level in (0, 1, 2, 6, 12, 13)]
    return dict(
        seed=19006530,
        conditional_single_cell_information=0.75 * math.log(4 / 3),
        extra_reads_per_cell=COPIES,
        signed_estimator="native first booking minus forcing the first turn quiet on every cell; ordinary later rebooking",
        rows=rows,
    )


if __name__ == "__main__":
    result("row19_overlap/primary", run())
