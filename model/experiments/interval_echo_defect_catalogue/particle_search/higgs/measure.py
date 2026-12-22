"""Read the scalar radius, reject the shell vacuum and release the same frame."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.special import betaincinv

from model.candidate_laws.interval_echo import candidate
from model.executable_model import federation
from model.experiments.interval_echo_consensus.signed_effects.sequential import (
    compare,
    grid_weights,
)
from model.experiments.interval_echo_gauge.scalar_grammar import measure as scalar
from model.experiments.interval_echo_gauge.scalar_grammar.shell_line import (
    apparatus,
    measure as shell,
)
from model.experiments.interval_echo_gauge.scalar_grammar.shell_line.sampling import (
    multinomial,
)

HERE = Path(__file__).resolve().parent
SHOTS = 2**22
WAITS = (0, 16, 64)
SOURCES = {"radial": 0.5, "phase": 0.8 + 0.6j, "shell": 1}
FLIGHTS = ("native", "half_exchange", "cut_between_cells")


def four_radii(archive):
    """Cancel the entire single-copy density matrix at four existing radii."""
    radii = (Q(0), Q(1, 2), Q(1), Q(3, 2))
    weights = [Q(x, 13) for x in (-4, 15, -24, 13)]
    for power in range(3):
        assert sum(w * r**power / (1 + r * r) for w, r in zip(weights, radii)) == 0
    panels = {
        Q(str(row["h"][1][0])): row
        for row in archive["quartic"]
        if row["h"][0] == [0, 0] and row["h"][1][1] == 0 and not row["repeated_address"]
    }
    low = high = estimate = 0.0
    for r, w in zip(radii, weights, strict=True):
        row = panels[r]
        raw = row["raw"]
        shots = archive["shots"]
        assert sum(n for i, j, k, n in raw) == shots
        num = sum(
            n * (1, 2, 0)[k] * (-1) ** ((i == 2) + (j == 2)) for i, j, k, n in raw
        )
        den = sum(n for i, j, k, n in raw if i == j == 2)
        interval = apparatus.ratio_interval(
            num / shots, den / shots, 4 * archive["unit_error"]
        )
        np.testing.assert_allclose(interval, row["interval"], rtol=0, atol=1e-12)
        ends = [float(w) * x for x in interval]
        low += min(ends)
        high += max(ends)
        estimate += float(w) * num / den
    ideal = sum(w * Q(3, 2) * (r * r - 1) ** 2 for r, w in zip(radii, weights))
    assert 0 < low < float(ideal) < high
    return dict(
        radii=list(map(str, radii)),
        weights=list(map(str, weights)),
        shell_combination=str(ideal),
        sampled=estimate,
        simultaneous_99_interval=[low, high],
        minimum_uniform_error=str(ideal / sum(map(abs, weights))),
    )


def source_branches():
    analyzer = scalar.execute(scalar.reader(("pair", 1, 2, 0)))
    mode = analyzer.conj().T[:, 2]
    minus = np.array([0, -1, 1]) / np.sqrt(2)
    np.testing.assert_allclose(
        np.outer(mode, mode.conj()), np.outer(minus, minus), atol=2e-13
    )
    h = sum(
        scalar.native(candidate.KAPPA)["contact", i, j]
        for i, j in combinations(range(3), 2)
    )
    uniform = np.ones((3, 3)) / 3
    np.testing.assert_allclose(
        h, 16 * uniform + 17.5 * (np.eye(3) - uniform), atol=2e-13
    )
    uniform_word = scalar.ry(0, 2, -2 * np.arctan2(1, np.sqrt(2))) + scalar.ry(
        0, 1, -np.pi / 2
    )
    energy_read = scalar.execute(scalar.inverse(uniform_word))
    np.testing.assert_allclose(
        np.outer(energy_read[0].conj(), energy_read[0]), uniform, atol=2e-13
    )
    rng = np.random.default_rng(708400)
    arms, summary = {}, {}
    for label, z in SOURCES.items():
        prepared = apparatus.state((0, z))
        selected = mode * (analyzer @ prepared)[2]
        probability = np.linalg.norm(selected) ** 2
        expected = 0.0 if label == "shell" else 0.1
        np.testing.assert_allclose(
            np.outer(selected, selected.conj()),
            expected * np.outer(minus, minus),
            atol=2e-13,
        )
        low_weight = np.linalg.norm(uniform @ prepared) ** 2
        exact_low = Q(2, 3) if label == "shell" else Q(3, 5)
        np.testing.assert_allclose(low_weight, float(exact_low), atol=2e-13)
        np.testing.assert_allclose(probability, expected, atol=2e-13)
        value = Q(27, 32) if label == "radial" else Q(0)
        np.testing.assert_allclose(
            float(value), shell.STRENGTH * (abs(z) ** 2 - shell.RADIUS**2) ** 2
        )
        energy_counts = multinomial(
            rng, SHOTS, grid_weights(abs(energy_read @ prepared) ** 2)
        )
        assert sum(energy_counts) == SHOTS
        arms[label] = selected if expected else np.zeros(3, complex)
        summary[label] = dict(
            lower_component=[float(np.real(z)), float(np.imag(z))],
            quartic=str(value),
            herald_probability=str(Q(str(expected))),
            energy_weights_at_16_and_35_over_2=[str(exact_low), str(1 - exact_low)],
            energy_analyzer_port_counts=energy_counts.tolist(),
        )
    vacuum = apparatus.state((0, 1))
    survival = abs(np.vdot(vacuum, expm(-2j * np.pi * h / 3) @ vacuum)) ** 2
    np.testing.assert_allclose(survival, 1 / 9, atol=2e-13)
    return arms, summary


def release_matrix(board, addresses, flight):
    """Assemble every open physical contact and the original private degree terms."""
    loc = {p: i for i, p in enumerate(addresses)}
    law = candidate.native_law
    exchange, contrast = law.local_term_parts()
    columns = np.eye(law.DIM)[:, [law.SRC.index(w) for w in ((1, 0), (0, 1))]]
    h = np.diag(8.0 * (6 - board.degree[addresses]))
    blocks = {}
    for strength in (0, 0.5, 1):
        full = strength * exchange + 8 * contrast
        block = columns.T @ full @ columns
        expected = 8 * np.eye(2) + strength * np.array([[1, -1], [-1, 1]]) / 2
        np.testing.assert_allclose(full @ columns, columns @ expected, atol=2e-13)
        blocks[strength] = block
    for a, b in board.seams:
        if a not in loc or b not in loc:
            continue
        scale = 0.5 if flight == "half_exchange" else 1
        if flight == "cut_between_cells" and a // 12 != b // 12:
            scale = 0
        ix = [loc[a], loc[b]]
        h[np.ix_(ix, ix)] += blocks[scale]
    assert np.allclose(h, h.T)
    return h


def release(arms, geometry):
    board = federation(0)
    references = {
        r
        for site in geometry["ternary_read_paths"].values()
        for address in site
        for path, r in address
    }
    assert references == {48, 82, 170, 226}
    addresses = [i for i in range(board.n) if i not in references]
    source, receiver = [
        [addresses.index(i) for i in geometry["triangles"][k]]
        for k in ("source", "receiver")
    ]
    rng = np.random.default_rng(708401)
    banks = []
    tail = 0.01 / (2 * len(SOURCES) * len(FLIGHTS) * len(WAITS))
    for flight in FLIGHTS:
        h = release_matrix(board, addresses, flight)
        h -= np.eye(len(h)) * (np.trace(h) / len(h))
        energies, modes = eigh(h)
        if flight == "cut_between_cells":
            owners = np.array(addresses) // 12
            assert np.all(h[owners[:, None] != owners] == 0)
        for t in WAITS:
            phase = np.exp(-1j * t * energies)
            transfer = (modes[receiver, :] * phase) @ modes[source, :].conj().T
            direct = expm_multiply(-1j * t * csr_matrix(h), np.eye(len(h))[:, source])[
                receiver
            ]
            np.testing.assert_allclose(transfer, direct, rtol=0, atol=2e-12)
            if t == 0 or flight == "cut_between_cells":
                np.testing.assert_allclose(transfer, 0, atol=2e-13)
                transfer = np.zeros((3, 3))
            rows = {}
            for label, branch in arms.items():
                accept = np.vdot(branch, branch).real
                received = abs(transfer @ branch) ** 2
                law = np.r_[1 - accept, received, accept - sum(received)]
                weights = grid_weights(law)
                counts = multinomial(rng, SHOTS, weights)
                assert counts.sum() == SHOTS
                hits = int(counts[1:4].sum())
                # Correct for the difference between grid sampling and the computed law.
                grid_error = 5 / int(weights.sum())
                lo = (
                    max(0, float(betaincinv(hits, SHOTS - hits + 1, tail)) - grid_error)
                    if hits
                    else 0
                )
                hi = (
                    min(
                        1,
                        float(betaincinv(hits + 1, SHOTS - hits, 1 - tail))
                        + grid_error,
                    )
                    if hits < SHOTS
                    else 1
                )
                rows[label] = dict(
                    counts=counts.tolist(),
                    remote_per_start=float(received.sum()),
                    remote_given_herald=float(received.sum() / accept)
                    if accept
                    else None,
                    remote_interval_99=[lo, hi],
                )
            np.testing.assert_allclose(
                rows["radial"]["remote_per_start"],
                rows["phase"]["remote_per_start"],
                rtol=0,
                atol=2e-13,
            )
            banks.append(dict(flight=flight, wait=t, sources=rows))
    late = {b["flight"]: b["sources"] for b in banks if b["wait"] == 64}
    for label in ("radial", "phase"):
        lower = late["native"][label]["remote_interval_99"][0]
        assert lower > max(
            late[arm][label]["remote_interval_99"][1]
            for arm in ("half_exchange", "cut_between_cells")
        )
        assert lower > late["native"]["shell"]["remote_interval_99"][1]
    return dict(
        parked_standards=sorted(references),
        open_ports=len(addresses),
        shots_per_bank=SHOTS,
        bins=[
            "source refusal",
            *[r[1] for r in geometry["address_clicks"]],
            "herald and empty receiver 010101",
        ],
        banks=banks,
    )


def study():
    archived = shell.HERE / "results.json"
    archive = json.loads(archived.read_bytes())
    geometry = apparatus.transport()
    assert json.loads(json.dumps(geometry)) == archive["geometry"]
    arms, summary = source_branches()
    return dict(
        shell_receipt_sha256=sha256(archived.read_bytes()).hexdigest(),
        single_frame_energy=four_radii(archive),
        source_settings=summary,
        vacuum_return_at_two_pi_over_three="1/9",
        free_release=release(arms, geometry),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = study()
    path = HERE / "results.json"
    if parser.parse_args().write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        compare(json.loads(path.read_text()), result)
    print("Verified the four-radius energy test and 27 complete release banks.")
