"""Retrieve a three-level record from nine independent sharp returns."""

import json
from math import sqrt

import numpy as np

from . import release as r

# The relative signs are calibrated by the eight-home line experiment.
S, PLUS, MINUS = np.eye(3)
X = sqrt(3/7)*PLUS + sqrt(4/7)*MINUS
Y = sqrt(3/7)*PLUS - sqrt(4/7)*MINUS
STEP = np.diag([1, -1j, -1j])
Q = np.array([[1, (i+j)/sqrt(12/7), (i-j)/sqrt(16/7)]
              for i, j in ((r.a.RESIDUES[x], r.a.RESIDUES[y]) for x, y in r.a.LOCATIONS)])/sqrt(56)
PROBES = dict(blank=S, sum=PLUS, difference=MINUS, first=X, split=(X+1j*Y)/sqrt(2),
              pilot=(S+X)/sqrt(2), other=(S+Y)/sqrt(2), reverse=(S-X)/sqrt(2),
              turned=(S-1j*X)/sqrt(2), second_turn=(S-1j*Y)/sqrt(2))


def effects(vectors):
    # Rows are linear functionals on Hermitian records in nine real coordinates.
    v = np.asarray(vectors)
    a, b = np.triu_indices(3, 1)
    z = v[:, a].conj()*v[:, b]
    return np.column_stack((abs(v)**2, 2*z.real, -2*z.imag))


RESPONSE = effects([PROBES[key] for key in r.READERS])


def box(k, n):
    """Simultaneous square-root intervals. Allow numerical rounding in joint rates."""
    count = np.asarray(k)
    total = np.asarray(n)
    if np.any(total <= 0) or np.any(count < 0) or np.any(count > total):
        raise ValueError("Check count and denominator")
    rate = count/total
    radius = np.sqrt(32/total)
    return np.stack((np.maximum(0, np.maximum(0, np.sqrt(rate)-radius)**2-1e-10),
                     rate, np.minimum(1, (np.sqrt(rate)+radius)**2+1e-10)), axis=-1)


def question(shots, name):
    """Estimate the compression to the detected subspace, without renormalizing it."""
    raw = shots["shots"][name]["returns"]
    counts = np.asarray(raw)
    if counts.shape not in ((3, 2), (9, 2)):
        raise ValueError("Expected three support checks or all nine returns")
    # Use the joint hit and forward probability separately to carry rounding
    # at the original probability scale, even for the rare launch settings.
    sent = box(r.N-counts[:, 0], r.N)
    hit = box(counts[:, 1], r.N)
    ready = box([shots["helpers"][k][-1] for k in r.READERS[:len(raw)]], r.N)
    if np.any(sent[:, 0] <= 0) or np.any(ready[:, 0] <= 0):
        raise ValueError("Unresolved sender or receiver")
    return hit/(sent*ready)[:, ::-1]


def prediction(answers, n=0, extra=False):
    """Use only the initial reverse tests. The later terminal positions are held out."""
    if answers.shape != (9, 3):
        raise ValueError("All three populations and six coherence questions are required")
    amplitudes = Q @ np.linalg.matrix_power(STEP, n)
    if extra:
        swap = {3: 6, 6: 3}
        indices = [r.a.LOCATIONS.index((swap.get(i, i), swap.get(j, j)))
                   for i, j in r.a.LOCATIONS]
        amplitudes = ((1-1j)*amplitudes + (1+1j)*amplitudes[indices])/2
    target = effects(amplitudes.conj())
    gain = np.linalg.solve(RESPONSE.T, target.T).T
    # Each row of gain predicts one joint probability from independent returns.
    return (np.maximum(gain, 0) @ answers + np.minimum(gain, 0) @ answers[:, ::-1])


def positions(shots, name):
    answers = np.asarray(shots["shots"][name]["positions"])
    if answers.shape != (57,) or sum(answers) != r.N or np.any(answers < 0):
        raise ValueError("Include every placement and all preparation failures")
    accepted = box(r.N-answers[-1], r.N)
    if accepted[0] <= 0:
        raise ValueError("Unresolved placement probability")
    return box(answers[:-1], r.N)/accepted[::-1]


def variation(a, b):
    """Total variation diagnostic including a simultaneous interval."""
    x = abs(a[:, 1]-b[:, 1])
    radius = (np.max(abs(a-a[:, 1:2]), axis=1) + np.max(abs(b-b[:, 1:2]), axis=1))
    return np.array([np.maximum(0, x-radius).sum(), x.sum(), (x+radius).sum()])/2


def holds(data):
    for start in ("pilot", "other", "reverse", "split"):
        a = question(data, start)
        for tag, n in (("report", 1), ("one", 1), ("late", 1025)):
            key = start+"_"+tag
            yield key, prediction(a, n), positions(data, key)
    initial = question(data, "pilot")
    for n in range(4):
        key = f"pilot_cu_{n}"
        yield key, prediction(initial, n, True), positions(data, key)


def report():
    doc = json.loads(r.OUTPUT.read_bytes())
    data = doc["balanced"]
    for k in ("sharp", "blank", "sum", "difference", "pilot", "other", "reverse", "split"):
        print(k, "support", question(data, k)[:3].sum(axis=0))
    tests = list(holds(data))
    print("Predicted placements", 56*len(tests))
    print("Maximum TV bounds", np.max([variation(a, b) for _, a, b in tests], axis=0))
    print("Largest interval separation", max(np.maximum(a[:, 0]-b[:, 2], b[:, 0]-a[:, 2]).max()
                                             for _, a, b in tests))
    for mode in ("balanced", "detuned"):
        for key in ("pilot", "other", "reverse", "split", "sharp"):
            a, b = [positions(doc[mode], key+"_"+tag) for tag in ("report", "late")]
            print(mode, key, "late vs report", variation(a, b))


if __name__ == "__main__":
    report()
