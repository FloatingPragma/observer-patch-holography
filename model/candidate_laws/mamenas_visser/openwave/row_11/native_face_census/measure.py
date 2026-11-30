"""Enumerate all triangle booking orders at all frozen USB singletons."""

import argparse
from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
from itertools import combinations, permutations
import json

import numpy as np

from ...clock_readout import signed_error
from ...row_02.charged_gateway_phase import measure as gateway
from ...row_02.gateway_exit_continuation.measure import full_turn
from ..held_daughter_order import extract as held
from .extract import HERE, KEYS_SHA

SEEDS = (231247, 231259)
SHOTS = 2**27
FAMILY = 2**24
TOL = 3e-12
EDGES = set(gateway.recoil.law.LABELLING)
AXES = np.indices((6, 6, 6))
MASKS = tuple((AXES[j] >= 3) & ((AXES >= 3).sum(axis=0) == 1) for j in range(3))
START = np.r_[np.zeros((3, 3)), np.eye(3)]
ORDER = ((0, 1), (0, 2), (1, 2))
SCHEDULES = tuple(permutations(ORDER))


@cache
def faces(port):
    options = [i for i in range(12) if tuple(sorted((port, i))) in EDGES]
    return tuple((port, a, b) for a, b in combinations(options, 2) if (a, b) in EDGES)


def apply_at(wave, matrix, at):
    return np.moveaxis(np.tensordot(matrix, wave, axes=(1, at)), 0, at)


@cache
def turn_table(ports):
    return {edge: tuple(full_turn(tuple(sorted(ports[j] for j in edge)), sign)
                        for sign in ("+", "-")) for edge in ORDER}


def branches(wave, a, b, turns):
    exchanged = wave.swapaxes(a, b)
    return [apply_at(apply_at((wave + sign*exchanged)/2, turn, a), turn, b)
            for sign, turn in zip((1, -1), turns, strict=True)]


def effect(wave, site):
    projected = wave[MASKS[site]]
    return projected.T @ projected


def catalogue(start, ports):
    turns = turn_table(ports)
    first = {edge: branches(start, *edge, turns[edge]) for edge in ORDER}
    all_effects = []
    for a, b, c in SCHEDULES:
        second = [child for wave in first[a] for child in branches(wave, *b, turns[b])]
        last = [child for wave in second for child in branches(wave, *c, turns[c])]
        all_effects.append([[effect(wave, site) for site in range(3)] for wave in last])
    data = np.asarray(all_effects)
    summed = data.sum(axis=1)
    rays = np.trace(summed, axis1=-2, axis2=-1)/3
    np.testing.assert_allclose(summed, rays[..., None, None]*np.eye(3), atol=TOL, rtol=0)
    np.testing.assert_allclose(summed.sum(axis=1), np.repeat(np.eye(3)[None], len(SCHEDULES), axis=0),
                               atol=TOL, rtol=0)
    return data


def copied_effects(start, ports, schedule):
    turns = turn_table(ports)
    states = [(0, start)]
    for i, edge in enumerate(schedule):
        next_states = []
        for word, wave in states:
            for j, child in enumerate(branches(wave, *edge, turns[edge])):
                if i == len(schedule)-1:
                    next_states.append((2*word+j, child))
                    continue
                for selection in MASKS:
                    projected = child*selection[..., None]
                    if np.any(projected):
                        next_states.append((2*word+j, projected))
        states = next_states
    sums = np.zeros((8, 3, 3, 3))
    for word, wave in states:
        for site in range(3):
            sums[word, site] += effect(wave, site)
    average = np.trace(sums, axis1=-2, axis2=-1)/3
    np.testing.assert_allclose(sums, average[..., None, None]*np.eye(3), atol=TOL, rtol=0)
    return sums


def counts(rng, law):
    weights = np.maximum(law, 0.).ravel()
    np.testing.assert_allclose(weights.sum(), 1., atol=TOL, rtol=0)
    return rng.multinomial(SHOTS, weights/weights.sum()).reshape(law.shape)


def terminal_law(meter, ray):
    return np.einsum("i,hsij,j->hs", ray.conj(), meter, ray).real


def compare(rng, meter, copied, eigenvectors, actual, word, site):
    low, high = eigenvectors[:, 0], eigenvectors[:, 2]
    upper, lower = (high+1j*low)/np.sqrt(2), (high-1j*low)/np.sqrt(2)
    alternatives = {"native_original": (meter, actual), "least": (meter, low), "greatest": (meter, high),
                    "upper": (meter, upper), "lower": (meter, lower),
                    "copied_least": (copied, low), "copied_greatest": (copied, high)}
    laws = {label: terminal_law(observer, ray) for label, (observer, ray) in alternatives.items()}
    np.testing.assert_allclose(laws["upper"], laws["lower"], atol=TOL, rtol=0)
    np.testing.assert_allclose(laws["copied_least"], laws["copied_greatest"], atol=TOL, rtol=0)
    tape = {key: counts(rng, law) for key, law in laws.items()}
    radius = signed_error(SHOTS, FAMILY)/2
    for label, law in laws.items():
        assert np.max(abs(tape[label]/SHOTS-law)) <= radius
    for first, second in (("upper", "lower"), ("copied_least", "copied_greatest")):
        assert np.max(abs(tape[first]-tape[second])/SHOTS) <= 2*radius
    response = (int(tape["greatest"][word, site])-int(tape["least"][word, site]))/SHOTS
    return {key: raw.tolist() for key, raw in tape.items()}, response-2*radius


def inspect(donor, labs):
    sectors = gateway.recoil.sphere.clock.rest.sphere.first_word(donor)
    port = sectors.index(1)
    assert sum(sectors) == 1
    stock = [gateway.material(donor, p, s) for p, s in enumerate(sectors)]
    options = faces(port)
    assert len(options) == 5
    starts = []
    choices = []
    for ports in options:
        clear1, clear2 = [np.r_[stock[i], np.zeros(3)] for i in ports[1:]]
        start = np.einsum("ad,b,c->abcd", START, clear1, clear2)
        starts.append(start)
        choices.append(catalogue(start, ports))
    all_effects = np.asarray(choices)
    eigenvalues = np.linalg.eigvalsh(all_effects)
    widths = eigenvalues[..., -1]-eigenvalues[..., 0]
    moving = widths[..., 1:]
    f, order, word, target = np.unravel_index(np.argmax(moving), moving.shape)
    site = target + 1
    meter = all_effects[f, order]
    eig, vectors = np.linalg.eigh(meter[word, site])
    copied = copied_effects(starts[f], options[f], SCHEDULES[order])
    effective = all_effects[:, :, :, 1:].reshape(-1, 3, 3)
    traceless = effective-np.trace(effective, axis1=-2, axis2=-1)[:, None, None]*np.eye(3)/3
    rank = int(np.linalg.matrix_rank(traceless.reshape(-1, 9), tol=1e-9))
    stations = [compare(rng, meter, copied, vectors, stock[port], word, site) for rng in labs]
    data = {"port": port, "faces": options, "real_traceless_rank": rank,
            "schedule_max_event_spans": np.round(widths.max(axis=(2, 3)), 13).tolist(),
            "selected": [int(f), int(order), int(word), int(site)], "selected_span": float(eig[-1]-eig[0]),
            "observed_lower_99": min(x[1] for x in stations), "counts": [x[0] for x in stations]}
    return data


def run():
    raw = (HERE/"sources.json.gz").read_bytes()
    source = json.loads(gzip.decompress(raw))
    assert source["singleton_keys_sha256"] == KEYS_SHA
    assert source["held_excerpts_sha256"] == sha256((held.HERE/"sources.json.gz").read_bytes()).hexdigest()
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    rows = {}
    for level, windows in source["levels"].items():
        rows[level] = [{"cell": row["cell"], **inspect(row, labs)}
                       for window in windows for row in window["donors"]]
    all_rows = [row for by_level in rows.values() for row in by_level]
    keys = [(level, row["cell"], row["port"]) for level, records in rows.items() for row in records]
    assert sha256(held.encoded(keys)).hexdigest() == KEYS_SHA
    assert len(all_rows)*len(labs)*24*10 < FAMILY
    summary = {level: {"sources": len(records), "schedules": len(records)*30,
                       "rank_histogram": dict(sorted(Counter(r["real_traceless_rank"] for r in records).items())),
                       "resolved_extremal_charge_contrast": sum(r["observed_lower_99"] > 0 for r in records),
                       "max_event_span": max(r["selected_span"] for r in records),
                       "min_event_span": min(r["selected_span"] for r in records),
                       "min_resolved_contrast": min(r["observed_lower_99"] for r in records)}
               for level, records in rows.items()}
    return {"source_sha256": sha256(raw).hexdigest(), "design_sha256": sha256((HERE/"DESIGN.md").read_bytes()).hexdigest(),
            "shots": SHOTS, "seeds": SEEDS, "summary": summary, "levels": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    data = held.encoded(result)
    path = HERE/"records.json.gz"
    if args.write:
        with path.open("xb") as output:
            output.write(gzip.compress(data, compresslevel=6, mtime=0))
    elif gzip.decompress(path.read_bytes()) != data:
        raise SystemExit("Native face census differs")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
