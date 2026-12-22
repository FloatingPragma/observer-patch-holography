"""Compare reversed neighbors on every complete archived two-sweep material word."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_formation import reader, reference
from ...row_04.sphere_coincidence.extract import HERE as SPHERE, MANIFEST, WINDOW
from ..particle_hole.__main__ import branches


ROOT = Path(law.__file__).resolve().parents[3]
EXCERPT = SPHERE / "formation.json.gz"
ATOL = 2e-12


def inventory(data, manifest):
    files = manifest["files"]
    expected = {f"L{level}.{kind}": files[f"L{level}.{kind}"]["sha256"]
                for level in (12, 13) for kind in sphere.FILES}
    if data["source_files"] != expected or data["protocol_sha256"] != files["protocol.json"]["sha256"]:
        raise ValueError("Formation excerpt has a different archive inventory or protocol")
    if set(data["levels"]) != {"12", "13"}:
        raise ValueError("Missing or repeated sphere level")
    for level, region in data["levels"].items():
        words = region["initial_words"]
        if any(type(word) is not int or not 0 <= word < 2**12 for word in words):
            raise ValueError("An initial sector word must encode twelve port bits")
        addresses = sorted(set(range(16)) | {i for i, word in enumerate(words) if word.bit_count() == 1})
        if len(words) != WINDOW or [c["cell"] for c in region["cells"]] != addresses:
            raise ValueError("Incomplete material cohort")
        for cell in region["cells"]:
            raw = cell["cell_bytes_hex"]
            if ({k: len(bytes.fromhex(v)) for k, v in raw.items()} != sphere.FILES
                    or cell["level"] != int(level)
                    or sum(b << p for p, b in enumerate(sphere.first_word(cell))) != words[cell["cell"]]):
                raise ValueError("Cell bytes or initial sector word are inconsistent")


def load():
    wanted = {Path(p).resolve() for p in (EXCERPT, MANIFEST, law.__file__, sphere.__file__,
                                          reader.__file__, reference.__file__)}
    checked = {}
    for source_list in (SPHERE / "SOURCE_FILES.sha256", SPHERE.parent / "retained_parity/SOURCE_FILES.sha256"):
        for line in source_list.read_text(encoding="utf-8").splitlines():
            digest, name = line.split(maxsplit=1)
            path = ROOT / name
            if path in wanted:
                if sha256(path.read_bytes()).hexdigest() != digest:
                    raise ValueError(f"Released source digest differs for {name}")
                checked[name] = digest
    if len(checked) != len(wanted):
        raise ValueError("Missing a source binding for the sphere replay")
    data = json.loads(gzip.decompress(EXCERPT.read_bytes()))
    inventory(data, json.loads(MANIFEST.read_bytes()))
    return data, checked


def compare_bits(observed, probability, seed, address, tags):
    if not np.isfinite(probability) or not 0 <= probability <= 1:
        raise ValueError("Invalid reader probability")
    for bit, tag in zip(observed, tags, strict=True):
        if bit != reference.draw(seed, address, tag, probability):
            raise ValueError(f"Archived polarization read differs for seed {seed}, cell {address}, tag {tag}")


def polarizations(rays):
    probabilities = np.sum(abs(reference.EFFECT @ rays) ** 2, axis=0)
    if not np.all(np.isfinite(probabilities)) or np.any((probabilities < -ATOL) | (probabilities > 1+ATOL)):
        raise ArithmeticError("Invalid formation polarization probability")
    return probabilities.clip(0, 1)


def sweep_cuts(cell):
    """Recompute internal postings and reader bits for the historical enrollment."""
    sectors = sphere.first_word(cell)
    # Columns are initial clear and marked stocks at this port. Keep both
    # possibilities so a physical reversal uses precisely the same posted word.
    initial = np.column_stack((reference.X, reference.Y))
    stocks = np.repeat(initial[None, :, :], len(sectors), axis=0).astype(complex)
    tape = sphere.steps(cell)
    if len(tape) != 84:
        raise ValueError("Two internal sweeps and 24 external offers required")
    internal_reads = sphere.archived_clicks(cell)
    seed, address = reference.BASE + cell["level"], cell["cell"]
    cuts = []
    checked_signs = 0
    for sweep in range(2):
        external = bytes.fromhex(cell["cell_bytes_hex"]["external2" if sweep else "external"])
        for i, (a, b, edge, sign) in enumerate(tape[42*sweep:42*(sweep+1)]):
            if i < 30:
                # The comparison uses separate copies of the pre-turn stocks.
                # In the second sweep the seam indices are visited in reverse.
                left, right = stocks[a, :, sectors[a]], stocks[b, :, sectors[b]]
                minus = (1 - abs(np.vdot(left, right))**2) / 2
                if not np.isfinite(minus) or not -ATOL <= minus <= 0.5:
                    raise ArithmeticError("Invalid internal comparison probability")
                tag = 1 + i if sweep == 0 else 192 + (29 - i)
                expected = -1 if reference.draw(seed, address, tag, max(0., minus)) else 1
                if sign != expected:
                    raise ValueError(f"Archived internal comparison sign differs at cell {address}, tag {tag}")
                checked_signs += 1
            unitary = sum(reference.operators(*edge, int(sign < 0)))
            stocks[a] = unitary @ stocks[a]
            if b < 12:
                stocks[b] = unitary @ stocks[b]
            if i == 29:
                for p, sector in enumerate(sectors):
                    tags = (224+p, 240+p) if sweep else (32+p, 48+p)
                    compare_bits([lab[p] for lab in internal_reads[sweep]],
                                 polarizations(stocks[p])[sector], seed, address, tags)
            if i >= 30:
                slot, visit = divmod(i-30, 4)
                if visit in (0, 3):
                    shift = 4 if visit == 0 else 6
                    first_tag = (304 if sweep else 112) + 4*slot + shift-4
                    bits = [(external[slot] >> (shift+j)) & 1 for j in (0, 1)]
                    compare_bits(bits, polarizations(stocks[a])[sectors[a]], seed, address,
                                 (first_tag, first_tag+1))
        cuts.append(stocks.copy())
    return cuts, checked_signs


def ordered_bank(left, right):
    return np.outer([1-left, left], [1-right, right])


def retained_check(edge):
    # Unlike initial neighbors have orthogonal stocks. Check the actual retained
    # operation before either held sweep, including every committed sector pair.
    inputs = np.column_stack((np.kron(reference.X, reference.Y), np.kron(reference.Y, reference.X)))
    for sign, operators in zip((1, -1), branches(edge), strict=True):
        total = 0.
        for operator in operators:
            out = operator @ inputs
            np.testing.assert_allclose(out[:, 0], sign*out[:, 1], atol=ATOL, rtol=0)
            total += np.vdot(out[:, 0], out[:, 0]).real
        np.testing.assert_allclose(total, .5, atol=ATOL, rtol=0)


def run():
    data, hashes = load()
    for edge in law.LABELLING:
        retained_check(edge)
    cells = []
    totals = Counter()
    checked_signs = 0
    for level, region in data["levels"].items():
        for cell in region["cells"]:
            sectors = sphere.first_word(cell)
            cuts, cell_signs = sweep_cuts(cell)
            checked_signs += cell_signs
            for cut in cuts:
                for port in cut:
                    np.testing.assert_allclose([np.linalg.norm(law.SECTORS[s] @ port[:, s])**2
                                                for s in (0, 1)], 1, atol=ATOL, rtol=0)
            counters = Counter()
            edges = []
            material = [[polarizations(port) for port in cut] for cut in cuts]
            for a, b in law.LABELLING:
                sa, sb = sectors[a], sectors[b]
                counters[f"ordered_{sa}{sb}"] += 1
                distances = []
                original_banks, reversed_banks = [], []
                for observation in material:
                    ab = ordered_bank(observation[a][sa], observation[b][sb])
                    ba = ordered_bank(observation[a][sb], observation[b][sa])
                    distances.append(float(np.abs(ab - ba).sum()/2))
                    original_banks.append(ab.tolist())
                    reversed_banks.append(ba.tolist())
                edges.append({"ports": [a, b], "sectors": [sa, sb],
                              "ordinary_original_polarization_banks": original_banks,
                              "ordinary_reversed_polarization_banks": reversed_banks,
                              "ordinary_polarization_tv_after_each_sweep": distances,
                              "ordinary_ideal_sector_tv": int(sa != sb), "retained_first_tv": 0})
            totals.update(counters)
            cells.append({"level": int(level), "cell": cell["cell"], "marks": sum(sectors),
                          "input_port_sectors": sectors, "edges": edges})
    unlike = [e for c in cells for e in c["edges"] if e["sectors"][0] != e["sectors"][1]]
    n = len(cells)
    return {
        "summary": {
            "cells": n, "internal_bookings": 60*n, "local_gateway_visits": 24*n,
            "checked_original_internal_comparison_signs": checked_signs,
            "checked_original_polarization_bits": (48+24)*n,
            "neighbor_cases": dict(sorted(totals.items())), "unlike_neighbor_cases": len(unlike),
            "ordinary_unlike_ideal_sector_tv": 1, "retained_first_unlike_tv_each_sign": 0,
            "ordinary_unlike_polarization_tv_range_per_sweep": [
                [f(e["ordinary_polarization_tv_after_each_sweep"][s] for e in unlike) for f in (min, max)]
                for s in (0, 1)
            ],
            "mean_polarization_tv_per_known_unlike_edge_by_sweep": [
                sum(e["ordinary_polarization_tv_after_each_sweep"][s] for e in unlike) / len(unlike)
                for s in (0, 1)
            ],
        },
        "release_bindings": hashes, "parent_files_from_manifest": data["source_files"],
        "protocol_sha256": data["protocol_sha256"], "cells": cells,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="show all cells and ordered neighbors")
    args = parser.parse_args()
    result = run()
    print(json.dumps(result if args.full else result["summary"], indent=2, allow_nan=False))
