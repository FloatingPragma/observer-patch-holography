"""Check source work, signed exchange and the full four-seat pair history."""

from itertools import product
import json

import numpy as np
from scipy.linalg import expm

from .... import survey
from ....bulk import repeat
from ...fixed_fork import fork
from ..frames import meter
from . import crossing, release

# Source +, charge +, source −, charge −. Compare to the initial occupation.
START = fork.WORDS.index((0, 3))
PAIR = fork.WORDS.index((1, 2))
MODES = {"add": (1, 0), "remove": (0, 1), "pair": (1, 1)}


def exchange(first):
    matrix = np.zeros((6, 6))
    for j, flags in enumerate(fork.FLAGS):
        if flags[first] != flags[first+1]:
            changed = flags.copy()
            changed[first:first+2] = 1-changed[first:first+2]
            matrix[fork.WORDS.index(tuple(np.flatnonzero(changed))), j] = 1
    return matrix


def experiment(pattern, shift, mode, stop):
    terms = crossing.emulator(pattern)
    source = fork.supply.price(fork.partition())[1]
    energy = np.linalg.norm(terms)
    # The paid-site amplitude is E beta u / m times the leading column.
    electric = (energy/source)**2*source*terms[0]/energy
    free = energy-electric
    diagonal = dict(source=[source, 0., -source, 0.],
                    electric=[0., electric, 0., -electric],
                    kinetic=[0., free, 0., -free], offset=[0., shift, 0., shift])
    bills = {k: (fork.FLAGS-fork.FLAGS[START]) @ v for k, v in diagonal.items()}
    active = np.array(MODES[mode])
    coupling = pattern.rate.min()
    probes = np.stack((exchange(0), exchange(2)))
    interaction = coupling*np.einsum("i,ijk->jk", active, probes)
    h = np.diag(sum(bills.values()))+interaction
    wave = expm(-1j*stop*h)[:, START]
    probabilities = abs(wave)**2
    work = {k: row @ probabilities for k, row in bills.items()}
    contrast = np.einsum("i,kij,j->k", wave.conj(), probes, wave).real
    switch = -np.vdot(wave, interaction @ wave).real
    if abs(sum(work.values())-switch) > 1e-12:
        raise ValueError("Unpriced source, field or exchange work")
    return dict(words=probabilities, transfers=probabilities @ fork.FLAGS[:, [1, 2]],
                contrast=contrast, cost=work, switch=switch)


def infer(hits, index, source):
    p = hits[0]/meter.TRIALS
    x = 2*hits[index+1]/meter.TRIALS-1
    if p <= meter.PAD:
        raise ValueError("Unresolved transfer probability")
    ratio = [(x+2*i*meter.PAD)/(p+j*meter.PAD)
             for i, j in product((-1, 1), repeat=2)]
    return np.array([source[0]-release.G*max(ratio), source[1]-release.G*min(ratio)])


def measure(pattern, shifted, prediction, rng):
    shift = 1/fork.UNIT if shifted else 0.
    trials = {}
    for mode in MODES:
        results = {}
        for label, stop in (("stop", 32), ("undo", 64)):
            raw = experiment(pattern, shift, mode, stop)
            index = 1 if mode == "remove" else 0
            transfer = raw["words"][PAIR] if mode == "pair" else raw["transfers"][index]
            rates = np.r_[transfer, (1+raw["contrast"])/2]
            if not np.all((-1e-13 <= rates) & (rates <= 1+1e-13)):
                raise ValueError("Check transfer and sign probabilities")
            hits = rng.binomial(meter.TRIALS, np.clip(rates, 0., 1.))
            measured = hits/meter.TRIALS
            expected = prediction["predicted"][label]
            key = "pair" if mode == "pair" else "probability"
            gap = expected[key+"_error"]-abs(measured[0]-expected[key])
            live = np.array(MODES[mode], dtype=bool)
            signed = 2*measured[1:]-1
            margin = expected["contrast_error"]-abs(signed[live]-expected["contrast"])
            result = dict(**raw, counts=hits, signed=signed, gap=gap, margin=margin)
            if stop == 32 and mode != "pair":
                result["interval"] = infer(hits, index, prediction["source"])
            results[label] = result
        trials[mode] = results
    return trials


def run():
    data = survey.recover()
    prior = release.run()
    out = {}
    for i, home in enumerate(data.homes):
        pattern, _ = repeat.recover(data, i == 0)
        rng = np.random.default_rng([2026120202, home, 35])
        out[home] = {key: measure(pattern, shifted, prior["homes"][home], rng)
                     for key, shifted in (("original", False), ("shift", True))}
    return dict(manifest=prior["manifest"], extract=prior["extract"],
                contacts=prior["contacts"], shots=meter.TRIALS, homes=out)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
