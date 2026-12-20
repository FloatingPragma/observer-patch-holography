"""Effect of retaining the next sign. Compute its probabilities from the eight deliveries."""

from collections import defaultdict
import json
from math import log, sqrt, fsum
import numpy as np
from scipy.linalg import expm

from ..reader import field, ports, STEP
from . import run, read


def probability(info, prefix, d):
    # Obtain the detector question from contact words. Hand signs remain sealed.
    words = d["word"][:4].astype(int)
    fire = ((words // 27 != words // 3 % 3).any(2)) & (words[:, :, 2] // 3 % 3 == 1)
    if not fire[3, 110]:
        return None
    mesh = field.layout(info)
    left, right = mesh.pair.T
    lab = np.take_along_axis(
        d["neighbors"][None, :, :],
        np.argsort(run.earlier.PERM[d["slots"][:4]], axis=2),
        axis=2,
    )
    pairs = np.vstack([prefix["lo"][:2] - prefix["hi"][:2], d["lo"] - d["hi"]])
    lookup = {tuple(row): k for k, row in enumerate(mesh.pair)}
    links = []
    for t in range(4):
        if t == 0:
            u = field.pulses(ports.H[mesh.port], pairs[0] / sqrt(12))
            electric = np.zeros_like(u)
        links.append(u)
        if t == 3:
            break
        _, gradient = field.loops_and_gradient(mesh, u)
        contact = words[t, left, (lab[t, left] == right[:, None]).argmax(1)]
        gain = contact // 3 % 3 - contact // 27
        electric += gain[:, None, None] * field.Y - field.H * gradient
        u = u @ field.drift(electric)

    # Pull a single detector bra back through the recorded sequence.
    h = 110
    bra = field.RESET.conj()
    for t in reversed(range(4)):
        if t < 3 and fire[t, h]:
            break
        k = 2
        while k >= 0:
            v = int(lab[t, h, k])
            a, b, x, y = read.unpack(words[t, h, k])
            e = lookup[min(h, v), max(h, v)]
            if (a + b) % 2 and a != x:
                bra = bra @ (links[t][e] if h > v else links[t][e].conj().T)
                h, v = v, h
                k = int(np.flatnonzero(lab[t, h] == v).item())
            angle = pairs[t, e] / sqrt(12) * (1 if h < v else -1)
            bra = bra @ expm(1j * angle * ports.H[mesh.port[e]])
            k -= 1
        bra = bra @ STEP
    return float(abs(bra @ field.RESET) ** 2)


def entropy(p):
    return -p * log(p) - (1 - p) * log(1 - p) if p is not None else 0.0


def report():
    info, prefix, _ = run.old.prior.read(run.old.KEY)
    cases = []
    groups = defaultdict(list)
    for key, setting, d in read.prior.packets(run.VIEW, run):
        if setting[0] != "mask":
            break
        p = probability(info, prefix, d)
        word = int(d["word"][2, 105, 2])
        read.check(p is None or 0 < p < 1, "missing sign support")
        read.check((p is None) == (d["hand"][3, 110] == 0), "different trigger")
        groups[word].append(p)
        cases.append(dict(mask=int(key), word=word, positive=p))
    read.check(set(groups) == set(read.W), "wrong words")
    H = {}
    joint = 0
    by_word = []
    for w in read.W:
        probs = groups[w]
        outcomes = 1 if probs[0] is None else 2
        read.check(
            all((p is None) == (outcomes == 1) for p in probs), "ambiguous trigger"
        )
        joint += outcomes * len(probs)
        avg = fsum(probs) / len(probs) if outcomes == 2 else None
        H[w] = entropy(avg)
        by_word.append(
            dict(
                word=w,
                completion_count=len(probs),
                outcomes=outcomes,
                probability=avg,
                added_entropy=H[w],
                winner_information=H[w] - fsum(map(entropy, probs)) / len(probs),
            )
        )
    equal = (H[0] + H[40]) / 2
    mixed = sum(H[w] for w in read.W[2:]) / 4
    return dict(
        cases=cases,
        by_word=by_word,
        joint=joint,
        deficit=log(joint) - log(8) - (equal + mixed) / 2,
        derivative=equal - mixed,
        partial_gap=(3 / 8)
        * ((2 / 3) * log((2 / 3) / (4 / 5)) + (1 / 3) * log((1 / 3) / (1 / 5))),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
