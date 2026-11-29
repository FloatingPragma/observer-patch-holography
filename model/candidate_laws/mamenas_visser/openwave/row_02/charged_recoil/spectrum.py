"""Independent development acquisition of selected native histories and density correlations."""

import argparse
import gzip
import hashlib
import json
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_04.sphere_coincidence import (
    measure as original,
)
from .__main__ import FORMATION, FOURIER, HERE, R, bank, cycle, orbital_product
from .headline import serial
from .structure_read import report


def left_right(z, ua, ub):
    return np.einsum("ij,kl,jl...->ik...", ua, ub, z, optimize=True)


def sign_words(stocks, orbit, ring, wave):
    state = (wave @ orbit).reshape([6] * 5)
    populations = np.abs(wave) ** 2
    pilots = []
    for j in (0, 1):
        rho = sum(
            populations[k] * np.outer(stocks[(j - k) % 5], stocks[(j - k) % 5].conj())
            for k in R
        )
        positive = (1 + np.trace(rho @ rho).real) / 2
        pilots.append((1 - positive, positive))
    sector = np.indices([6] * 5) >= 3
    views = {0: slice(0, 3), 1: slice(3, 6)}
    out = np.zeros((4, 2, 4, 2, 5))
    for h, sgn in enumerate((1, -1)):
        post = (state + sgn * state.swapaxes(0, 1)) / 2
        branches = {}
        for active in (0, 1):
            ks = law.seam_kraus(tuple(sorted(ring[:2])), math.sqrt(2) if active else 0)
            operators = [k[views[j], views[j]] for j, k in enumerate(ks)]
            for code in (0, 1, 2):
                a, b = divmod(code, 2)
                returned = np.zeros_like(state)
                returned[views[a], views[b]] = left_right(
                    post[views[a], views[b]], operators[a], operators[b]
                )
                for last, sgn2 in enumerate((1, -1)):
                    end = np.abs((returned + sgn2 * returned.swapaxes(1, 2)) / 2) ** 2
                    branches[active, code, last] = [end[mask].sum() for mask in sector]
        for flags in range(4):
            a, b = divmod(flags, 2)
            active = int(h == 1 and (a or b))
            weight = pilots[0][a] * pilots[1][b]
            for code in (0, 1, 2):
                for last in (0, 1):
                    out[flags, h, code, last] = weight * np.array(
                        branches[active, code, last]
                    )
    assert abs(out.sum() - 1) < 1e-11
    return out


def acquire():
    compressed = (original.HERE / "formation.json.gz").read_bytes()
    assert hashlib.sha256(compressed).hexdigest() == FORMATION
    source = json.loads(gzip.decompress(compressed))
    labs = [np.random.default_rng(s) for s in (781087, 781093)]
    fix = np.array([9, 4, 4, 4, 4]) / 25
    power = np.eye(5) * 0.8
    for x in R:
        power[x, (x + 1) % 5] = power[x, (x - 1) % 5] = 0.1
    opening = (FOURIER[:, 0] + FOURIER[:, 1]) / math.sqrt(2)
    positions = np.abs(opening) ** 2
    ages = (0, 1, 2, 4, 8, 16)
    output = {}
    for level, region in source["levels"].items():
        for c in region["cells"]:
            initial = original.clock.rest.sphere.first_word(c)
            if sum(initial) != 1:
                continue
            start = initial.index(1)
            _, ring = cycle(law.LABELLING, start)
            tape = original.clock.rest.sphere.steps(c)
            stocks = []
            for site in ring:
                s = initial[site]
                rot, _ = original.clock.rest.material(tape, site, s, math.sqrt(2))
                v = np.zeros(6, dtype=complex)
                v[3 * s : 3 * s + 3] = rot[:, 0]
                stocks.append(v)
            orbit = np.array(
                [orbital_product(stocks[-i:] + stocks[:-i]) for i in range(5)]
            )
            row = {}
            words = []
            for r in R:
                kicked = opening * np.exp(-2j * np.pi * r * R / 5)
                words.append(fix[r] * sign_words(stocks, orbit, ring, kicked))
            row["words"] = bank(labs, np.r_[0.6, 0.4 * np.array(words).ravel()])
            for t in ages:
                joint = positions[:, None] * np.linalg.matrix_power(power, t)
                probs = fix[:, None, None] * joint[None, :, :]
                row[str(t)] = bank(labs, np.r_[0.6, 0.4 * probs.ravel()])
            inc = np.array([0.1, 0.8, 0.1])
            motion = (
                fix[:, None, None, None]
                * positions[None, :, None, None]
                * inc[None, None, :, None]
                * inc[None, None, None, :]
            )
            row["velocity"] = bank(labs, np.r_[0.6, 0.4 * motion.ravel()])
            output[f"{level}/{c['cell']}/{start}"] = row
    return {
        "seeds": [781087, 781093],
        "starts": 2**21,
        "ages": list(ages),
        "sources": output,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    write = parser.parse_args().write
    data = acquire()
    raw = serial(data)
    original_counts = json.loads(
        gzip.decompress((HERE / "counts.json.gz").read_bytes())
    )
    result = report(data, original_counts)
    if write:
        (HERE / "structure.json.gz").write_bytes(gzip.compress(raw, mtime=0))
        (HERE / "structure_results.json").write_text(
            json.dumps(result, indent=2) + "\n"
        )
    else:
        assert raw == gzip.decompress((HERE / "structure.json.gz").read_bytes())
        assert result == json.loads((HERE / "structure_results.json").read_bytes())
    print(result)


if __name__ == "__main__":
    main()
