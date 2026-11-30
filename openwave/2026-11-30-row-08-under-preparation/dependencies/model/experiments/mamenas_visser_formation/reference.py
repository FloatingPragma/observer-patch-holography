"""Independent density-matrix execution on RER's deposited 20-, 80- and 320-cell boards."""

import argparse
from functools import cache
from pathlib import Path

import numpy as np
from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import carrier
from .geometry import check_receipt
from .reader import read

MASK = 2**64 - 1
SCALE = 2**53
BASE = 2026112900
X = np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
Y = np.roll(X, 3)
PLUS = (X + Y) / np.sqrt(2)
EFFECT = np.eye(6) - np.outer(X, X) - np.outer(Y, Y)
GEN = mv.generators(*mv.port_vectors())


def word(seed, cell, tag):
    z = ((seed ^ (512 * cell + tag)) + 0x9E3779B97F4A7C15) & MASK
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
    return z ^ (z >> 31)


def draw(seed, cell, tag, probability):
    return (word(seed, cell, tag) >> 11) / SCALE < np.clip(probability, 0, 1)


@cache
def operators(p, q, m, shots=1):
    setting = np.sqrt(min(2.0, 4.0 * m / shots))
    if (min(p, q), max(p, q)) in mv.LABELLING:
        return mv.seam_kraus((p, q), setting)
    return mv.kraus(mv.seam_unitary(mv.seam_terms(GEN[p], GEN[q]), setting))


def direct(folder, level, follow=False):
    board = carrier.federation(level)
    seed = BASE + level
    logs = [read(folder, level, c) for c in range(board.cells)]
    rho = np.zeros((board.n, 6, 6), dtype=complex)
    incoming = np.outer(PLUS, PLUS)
    blank = np.outer(X, X)
    records = 0
    for c, r in enumerate(logs):
        w = word(seed, c, 0)
        for p, bit in enumerate(r["first_sectors"]):
            assert bit == (w >> p) & 1
            density = mv.channel(operators(p // 2 * 2, p // 2 * 2 + 1, 0), incoming)
            prob, rho[12 * c + p] = mv.lueders(density, mv.SECTORS[bit])
            assert (
                abs(prob - 0.5) < 2e-14
                and abs(np.trace(rho[12 * c + p] @ EFFECT)) < 1e-14
            )
            records += 1

    def service(a, b, cell_key, tag):
        aa, bb = rho[a], rho[b]
        assert (
            abs(np.trace(aa @ aa).real - 1) < 1e-12
            and abs(np.trace(bb @ bb).real - 1) < 1e-12
        )
        negative = draw(seed, cell_key, tag, (1 - np.trace(aa @ bb).real) / 2)
        ops = operators(a % 12, b % 12, int(negative))
        rho[a], rho[b] = mv.channel(ops, aa), mv.channel(ops, bb)
        return 1 - 2 * int(negative)

    for c, r in enumerate(logs):
        for i, (p, q) in enumerate(carrier.CELL_SEAMS):
            assert service(12 * c + p, 12 * c + q, c, 1 + i) == r["internal_AB_sign"][i]
            records += 1
        for p in range(12):
            prob = mv.probability(rho[12 * c + p], EFFECT)
            for lab, offset in (("A", 32), ("B", 48)):
                assert draw(seed, c, offset + p, prob) == r["internal_reader_" + lab][p]
                records += 1
    routing = {
        (12 * c + entry["port"], 12 * entry["peer_cell"] + entry["peer_port"]): j
        for c, r in enumerate(logs)
        for j, entry in enumerate(r["external"])
    }
    assert sorted((a, b) for a, b in routing if a < b) == board.external
    for a, b in board.external:
        c, other = a // 12, b // 12
        j, k = routing[a, b], routing[b, a]
        for visit in range(4):
            sign = service(a, b, c, 80 + 4 * j + visit)
            for pos, owner, slot in ((a, c, j), (b, other, k)):
                rec = logs[owner]["external"][slot]
                assert rec["AB_sign"][visit] == sign
                records += 1
                if visit in (0, 3):
                    for lab in range(2):
                        tag = 112 + 4 * slot + (0 if not visit else 2) + lab
                        key = (
                            "readers_after_visit_1"
                            if not visit
                            else "readers_after_visit_4"
                        )
                        assert rec[key][lab] == draw(
                            seed, owner, tag, mv.probability(rho[pos], EFFECT)
                        )
                        records += 1
    for pos, aa in enumerate(rho):
        label = logs[pos // 12]["final_sectors"][pos % 12]
        assert abs(mv.probability(aa, mv.SECTORS[label]) - 1) < 1e-12
        records += 1
    second_records = 0
    if follow:
        for c, r in enumerate(logs):
            rr = r["second_sweep"]
            for i in reversed(range(30)):
                p, q = carrier.CELL_SEAMS[i]
                assert (
                    service(12 * c + p, 12 * c + q, c, 192 + i)
                    == rr["internal_AB_sign_by_seam"][i]
                )
                second_records += 1
            for p in range(12):
                prob = mv.probability(rho[12 * c + p], EFFECT)
                for lab, offset in (("A", 224), ("B", 240)):
                    assert (
                        draw(seed, c, offset + p, prob)
                        == rr["internal_reader_" + lab][p]
                    )
                    second_records += 1
        for a, b in board.external:
            c, other = a // 12, b // 12
            j, k = routing[a, b], routing[b, a]
            for visit in range(4):
                sign = service(a, b, c, 272 + 4 * j + visit)
                for pos, owner, slot in ((a, c, j), (b, other, k)):
                    rec = logs[owner]["second_sweep"]["external"][slot]
                    assert rec["AB_sign"][visit] == sign
                    second_records += 1
                    if visit in (0, 3):
                        key = f"readers_after_visit_{visit + 1}"
                        for lab in range(2):
                            tag = 304 + 4 * slot + (0 if visit == 0 else 2) + lab
                            assert rec[key][lab] == draw(
                                seed, owner, tag, mv.probability(rho[pos], EFFECT)
                            )
                            second_records += 1
        for pos, state in enumerate(rho):
            label = logs[pos // 12]["final_sectors"][pos % 12]
            assert abs(mv.probability(state, mv.SECTORS[label]) - 1) < 1e-11
            second_records += 1
    # A blank source has exact +SWAP and the identity unitary at every change of address.
    for p in range(12):
        for q in range(12):
            assert np.allclose(mv.channel(operators(p, q, 0), blank), blank, atol=1e-14)
    result = dict(
        level=level,
        cells=board.cells,
        compared_records=records,
        mismatches=0,
        full_deposited_external_seam_set_matches=True,
    )
    if follow:
        result.update(
            second_sweep_records=second_records,
            total_compared_records=records + second_records,
        )
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("--follow", action="store_true")
    args = ap.parse_args()
    out = [direct(args.folder, level, args.follow) for level in range(3)]
    name = "density_follow_reference.json" if args.follow else "density_reference.json"
    check_receipt(args.folder / name, out)
    print(out)
