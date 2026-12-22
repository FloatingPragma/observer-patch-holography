"""Complete three-booking records on conjugate winding preparations."""

import argparse
import gzip
import hashlib
import json
import math
from functools import cache
from itertools import product
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...observer_metrology.charge.balance import ROTOR, kick_probabilities
from ..__main__ import cell_geometry
from ..separated_caps.__main__ import TAPE, physical_release

HERE = Path(__file__).resolve().parent
SEEDS = (740121, 740127)
SHOTS = 2**20
CONTACTS = ((0, 1), (1, 2), (2, 0))


def reduced(wave, port):
    flat = np.moveaxis(wave, port, 0).reshape(3, -1)
    return flat @ flat.conj().T


def local(wave, op, port):
    return np.moveaxis(np.tensordot(op, wave, axes=(1, port)), 0, port)


@cache
def turns(edge, active, coefficient):
    if coefficient:
        v, dual = law.port_vectors()
        n = v / np.linalg.norm(v, axis=1)[:, None]
        q = coefficient * (n[:, :, None] * n[:, None, :] - np.eye(3) / 3)
        g = law.generators(v, dual, q)
        u = law.seam_unitary(
            law.seam_terms(*(g[i] for i in edge)), math.sqrt(2) * active
        )
    else:
        u = sum(law.seam_kraus(edge, math.sqrt(2) * active))
        np.testing.assert_allclose(u.imag, 0, rtol=0.0, atol=1e-13)
    return u[:3, :3], u[3:, 3:]


def branches(wave, sectors, pair, ports, coefficient):
    a, b = pair
    swapped = wave.swapaxes(a, b)
    self_plus = [
        (1 + np.vdot(reduced(wave, i), reduced(wave, i)).real) / 2 for i in pair
    ]
    for aa, bb, ab in product((0, 1), repeat=3):
        weight = math.prod(
            p if bit else 1 - p for p, bit in zip(self_plus, (aa, bb), strict=True)
        )
        if weight <= 1e-14:
            continue
        sign = 2 * ab - 1
        if sectors[a] == sectors[b]:
            candidates = [(sectors, (wave + sign * swapped) / 2)]
        else:
            moved = list(sectors)
            moved[a], moved[b] = moved[b], moved[a]
            candidates = [(sectors, wave / 2), (tuple(moved), sign * swapped / 2)]
        u = turns((ports[a], ports[b]), aa + bb - 2 * ab > 0, coefficient)
        code = 4 * aa + 2 * bb + ab
        for labels, post in candidates:
            chance = np.vdot(post, post).real
            if chance <= 1e-14:
                continue
            post = local(
                local(post / math.sqrt(chance), u[labels[a]], a), u[labels[b]], b
            )
            yield (code, labels[a], labels[b]), labels, weight * chance, post


def complete(wave, sectors, ports, coefficient, axis):
    spin = 1j * law.hat(axis)
    circular = (spin @ spin + spin) / 2
    linear = np.outer(axis, axis)
    rows = {}

    def visit(psi, bits, index, word, mass):
        if len(word) == 3:
            rho = reduced(psi, 0)
            # A first-triplet comparator is orthogonal to a marked sector-one stock.
            ps = [
                (0.5 + 0.5 * (np.trace(rho @ ref).real if bits[0] == 0 else 0))
                for ref in (linear, circular)
            ]
            # Regional rotor gains were calibrated on a single marked sector: the
            # first region is port 0, its complement contains the other two ports.
            key = "/".join("".join(map(str, triple)) for triple in word)
            rows[key] = [mass, *[mass * v for v in ps], 2 * bits[0], 2 * sum(bits[1:])]
            return
        for triple, labels, weight, post in branches(
            psi, bits, CONTACTS[index], ports, coefficient
        ):
            # Adaptive routing acts on the posted cross sign alone.
            next_index = (index + (1 if triple[0] & 1 else -1)) % 3
            visit(post, labels, next_index, word + [triple], mass * weight)

    visit(wave, sectors, 0, [], 1.0)
    np.testing.assert_allclose(
        sum(row[0] for row in rows.values()), 1.0, rtol=0.0, atol=1e-12
    )
    return rows


def distance(a, b, column):
    diff = 0.0
    zero = [0.0] * 5
    for key in a.keys() | b.keys():
        first, second = a.get(key, zero), b.get(key, zero)
        diff += abs(first[column] - second[column])
        if column:
            diff += abs((first[0] - first[column]) - (second[0] - second[column]))
    return diff / 2


def acquire():
    vertices, faces = cell_geometry()
    bins = np.rint(np.fft.fftfreq(ROTOR) * ROTOR).astype(int)
    for k in (0, 2):
        np.testing.assert_allclose(
            kick_probabilities(0, k), bins == k, rtol=0.0, atol=1e-12
        )
    ports = tuple(map(int, faces[0]))
    parent = json.loads(TAPE.read_bytes())
    winding = json.loads((HERE.parent / "retained_winding/results.json").read_bytes())
    labs, raw = [], {}
    for seed, source, old in zip(SEEDS, parent["labs"], winding["labs"], strict=True):
        rng = np.random.default_rng(seed)
        texture = physical_release(vertices, source["public_tape"][:90], True)
        rays = [np.linalg.eigh(texture[p])[1][:, -1] for p in ports]
        signed_windings = [
            old["readings"][key]["winding"]["integer"]
            for key in ("release", "conjugate")
        ]
        if signed_windings != [1, -1]:
            raise ValueError("source winding")
        stats = {}
        for coefficient, marker in ((0, False), (0, True), (1, False), (-1, False)):
            arms = {}
            original = list(rays)
            if marker:
                original[2] = vertices[ports[2]].astype(complex)
            psi = np.einsum("i,j,k->ijk", *original)
            for label, stock in (("positive", psi), ("conjugate", psi.conj())):
                rows = complete(
                    stock, (0, 0, int(marker)), ports, coefficient, vertices[ports[0]]
                )
                arms[label] = rows
                ordered = sorted(rows)
                # Per trial the observers post the word, the two sector-derived
                # rotor impulses, and the final circular-comparison sign.
                probs = np.array(
                    [[rows[k][2], rows[k][0] - rows[k][2]] for k in ordered]
                )
                probs = np.maximum(probs, 0)
                hist = rng.multinomial(SHOTS, (probs / probs.sum()).ravel()).reshape(
                    -1, 2
                )
                name = f"{seed}/{coefficient}/{int(marker)}/{label}"
                raw[name] = [
                    [k, *np.round(rows[k][:3], 12), *rows[k][3:], *map(int, pair)]
                    for k, pair in zip(ordered, hist, strict=True)
                ]
            a, b = arms.values()
            tv = {
                key: round(distance(a, b, col), 12)
                for col, key in enumerate(("record", "with_linear", "with_circular"))
            }
            impulse = {}
            for word in a.values():
                pair = f"{word[3]},{word[4]}"
                impulse[pair] = impulse.get(pair, 0.0) + word[0]
            stats[f"{coefficient}/{int(marker)}"] = {
                "TV": tv,
                "positive_impulses": {
                    k: round(float(v), 12) for k, v in sorted(impulse.items())
                },
            }
        labs.append(
            {
                "seed": seed,
                "source_tape_seed": source["seed"],
                "winding": signed_windings,
                "results": stats,
            }
        )
    packed = (json.dumps(raw, separators=(",", ":"), allow_nan=False) + "\n").encode()
    description = {
        "construction": "Three adaptive native contacts, complete observer records",
        "letters": "AA/BB/AB bit code and both post-service sector bits per contact",
        "raw_columns": [
            "word",
            "probability",
            "word and linear plus",
            "word and circular plus",
            "regional impulse",
            "complement impulse",
            "circular plus draws",
            "circular minus draws",
        ],
        "shots_per_arm": SHOTS,
        "ports": ports,
        "source_sha256": hashlib.sha256(TAPE.read_bytes()).hexdigest(),
        "raw_uncompressed_sha256": hashlib.sha256(packed).hexdigest(),
        "labs": labs,
    }
    return json.dumps(description, indent=2, allow_nan=False) + "\n", packed


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--write", action="store_true")
    save = args.parse_args().write
    report, packed = acquire()
    out, banks = HERE / "results.json", HERE / "counts.json.gz"
    if save:
        out.write_text(report)
        banks.write_bytes(gzip.compress(packed, mtime=0))
    elif report != out.read_text() or packed != gzip.decompress(banks.read_bytes()):
        raise SystemExit("The charge-history receipt differs.")
    print(
        "Both signed textures, all retained outcomes, impulses and three detector distances reproduced."
    )
