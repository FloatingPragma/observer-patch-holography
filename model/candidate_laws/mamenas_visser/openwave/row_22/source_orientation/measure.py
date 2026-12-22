"""Acquire fixed-reference cycle and independent Cartesian counts after gateway transfer."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest
from ..transported_phase import measure as transport
from ..transported_phase.archive import extract

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
SINGLE_SHOTS = 2**22
PURITY_SHOTS = 2**23
REFERENCE_SHOTS = 2**24
PLANES = ((0, 1), (0, 2), (1, 2))
SEEDS = (302281, 302283)
ROOTS = np.exp(2j * np.pi * np.arange(3) / 3)
I27 = np.eye(27)
CYCLE = I27.reshape(3, 3, 3, 27).transpose(2, 0, 1, 3).reshape(27, 27)
HALF_TURN = np.diag([1, -1, -1])


def circle_effects():
    effects = [(I27 + root.conjugate() * CYCLE + root * CYCLE.T) / 3 for root in ROOTS]
    np.testing.assert_allclose(sum(effects), I27, atol=1e-13, rtol=0)
    for effect, root in zip(effects, ROOTS, strict=True):
        np.testing.assert_allclose(effect @ effect, effect, atol=1e-13, rtol=0)
        np.testing.assert_allclose(CYCLE @ effect, root * effect, atol=1e-13, rtol=0)
    return effects


def projector(ray):
    return np.outer(ray, ray.conjugate())


def receiver(i, j):
    x, y, third = np.eye(3)[[i, j, 3 - i - j]]
    linear = np.array([(x + y) / np.sqrt(2), (x - y) / np.sqrt(2), third])
    circular = np.array([(x + 1j * y) / np.sqrt(2), (x - 1j * y) / np.sqrt(2), third])
    refs = {
        "axis": projector(x),
        "plus": projector(circular[0]),
        "minus": projector(circular[1]),
        "real": projector(linear[0]),
    }
    return refs, {
        "axis": np.array([x, y, third]),
        "linear": linear,
        "circular": circular,
    }


def fidelity(rng):
    rows = []
    for i, j in PLANES:
        refs, _ = receiver(i, j)
        bank = {}
        for name, stock in refs.items():
            hit = np.trace(stock @ stock).real
            bank[name] = counts(rng, [hit, 1 - hit], REFERENCE_SHOTS).tolist()
            assert bank[name] == [REFERENCE_SHOTS, 0]
        rows.append(bank)
    return rows


def arrivals(gates):
    seen = []
    for branch in gates[:, transport.ARRIVAL]:
        mass = branch.trace().real
        assert mass > 0
        stock = branch.reshape(6, 6, 6, 6).trace(axis1=0, axis2=2)[3:, 3:] / mass
        np.testing.assert_allclose(stock.imag, 0, atol=2e-13, rtol=0)
        seen.append(stock)
    return seen


def bank(rng, gates, work, null, outcomes):
    weight = gates.trace(axis1=2, axis2=3).real
    challenge = np.array([4, 2, 2]) / 9 if null else np.zeros(3)
    admitted = 1 - sum(challenge)
    rows = [challenge]
    for p, detector in zip(weight, outcomes, strict=True):
        success = p[transport.ARRIVAL]
        stays = p.copy()
        stays[transport.ARRIVAL] = 0
        rows.extend((admitted * stays, admitted * success * np.asarray(detector)))
    return counts(rng, work[:, None] * np.concatenate(rows), SINGLE_SHOTS).tolist()


def phase_bank(rng, gates, stocks, work, null, effects, i, j):
    refs, bases = receiver(i, j)
    tomography = {}
    for name, basis in bases.items():
        probs = [np.diag(basis.conjugate() @ stock @ basis.T).real for stock in stocks]
        tomography[name] = bank(rng, gates, work, null, probs)

    cycle = {}
    for name in ("plus", "minus", "real"):
        outcomes = []
        for stock in stocks:
            combined = np.kron(stock, np.kron(refs["axis"], refs[name]))
            weights = np.array([np.trace(effect @ combined).real for effect in effects])
            predicted = np.trace(stock @ refs[name] @ refs["axis"])
            np.testing.assert_allclose(weights @ ROOTS, predicted, atol=2e-13, rtol=0)
            outcomes.append(weights)
        cycle[name] = bank(rng, gates, work, null, outcomes)
    return {"tomography": tomography, "cycle": cycle}


def purity(rng, gates, stocks):
    # Two independently launched copies must both arrive on this same sign.
    data = {}
    for label, branch, stock in zip(
        ("+", "-"), gates[:, transport.ARRIVAL], stocks, strict=True
    ):
        weight = branch.trace().real ** 2
        mean = np.trace(stock @ stock).real
        np.testing.assert_allclose(mean, 1, atol=2e-13, rtol=0)
        data[label] = counts(
            rng,
            [1 - weight, weight * (1 + mean) / 2, weight * (1 - mean) / 2],
            PURITY_SHOTS,
        ).tolist()
    return data


def acquire():
    inputs = json.loads(transport.EXCERPT.read_text())
    effects = circle_effects()
    stations = []
    for station, seed in zip(transport.writer.contacts.LABS, SEEDS, strict=True):
        rng = np.random.default_rng(seed)
        cases = {}
        ready = fidelity(rng)
        for name, (source, blank, edge, _, _, work, null) in transport.cases(
            inputs, station
        ):
            variants = [(name, source)]
            if name.endswith("/pin"):
                mirror = HALF_TURN @ source @ HALF_TURN.T
                np.testing.assert_allclose(
                    np.linalg.eigvalsh(mirror),
                    np.linalg.eigvalsh(source),
                    atol=2e-13,
                    rtol=0,
                )
                np.testing.assert_allclose(
                    mirror.diagonal(), source.diagonal(), atol=2e-13, rtol=0
                )
                variants.append((name.removesuffix("/pin") + "/pin_half_turn", mirror))
            for label, material in variants:
                gates = transport.gateway(material, blank, edge, 0, "retained", null)
                stocks = arrivals(gates)
                panels = [
                    phase_bank(rng, gates, stocks, work, null, effects, i, j)
                    for i, j in PLANES
                ]
                row = {"kind": "writer" if null else "L13", "planes": panels}
                if not null:
                    row["purity"] = purity(rng, gates, stocks)
                cases[label] = row
        stations.append(
            {"label": station, "seed": seed, "fidelity": ready, "cases": cases}
        )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "acquisition_sha256": digest(Path(__file__)),
        "formation_sha256": digest(transport.EXCERPT),
        "transport_code_sha256": digest(Path(transport.__file__)),
        "writer_source_sha256": digest(transport.writer.STOCK),
        "single_shots": SINGLE_SHOTS,
        "purity_shots": PURITY_SHOTS,
        "reference_shots": REFERENCE_SHOTS,
        "planes": PLANES,
        "stations": stations,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.archive is not None:
        archived = json.loads(transport.EXCERPT.read_text())
        if extract(args.archive) != archived:
            raise SystemExit("Original observer byte ranges differ from the accession")
    result = acquire()
    body = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(body, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != body:
        raise SystemExit("Source orientation banks differ from the receipt")
    print("Fixed-reference orientation banks verified")


if __name__ == "__main__":
    main()
