"""Predict the measured circulation on two clocks from one work purchase pair."""

from gzip import decompress
from hashlib import sha256
from math import gcd
from pathlib import Path
from runpy import run_path

import numpy as np

LAW = Path(__file__).resolve().parents[10]
LOOP = LAW / "openRSI" / "community" / "loop"
R = run_path(str(LOOP / "read.py"))
N = R["N"]


def work(d, r):
    first, second = [t[-1] for t in r["purchases"][:2]]
    q = [b[0] - a[0] for a, b in zip(first[:15], second[:15], strict=True)] + [0] * 5
    assert all(3 * q[i] - sum(q[j] for j in d[i]) == N * (i == 0) for i in range(15))
    assert q[0] == 764297 and gcd(q[0], N) == 1
    return q


def ring(d):
    return [
        [int(j == (i + 1) % 6) - int(j == (i - 1) % 6) for j in row]
        for i, row in enumerate(d[:6])
    ]


def prediction(d, q, start):
    # Remove 0. The remaining ordinary contacts form a tree.
    # Rooted lists are exactly those with no mutually pointing pair.
    phase = [(q[i] - q[row[0]], q[row[2]] - q[i], 0) for i, row in enumerate(d[:15])]
    size = q[0]
    score = ring(d)
    links = [19] * 15
    partial = bytearray([255]) * size
    feed = bytearray(size)

    def visit(i, p, j):
        if i == 15:
            t = p % size
            assert partial[t] == 255
            partial[t] = j + 6
            # Would the last payment from 0 point back to 0?
            for k, worker in enumerate(d[0]):
                while 0 < worker < 15:
                    worker = links[worker]
                if worker:
                    feed[t] |= 1 << k
            return
        for z, v in enumerate(d[i]):
            if 0 < v < i and links[v] == i:
                continue
            links[i] = v
            visit(i + 1, p + phase[i][z], j + (score[i][z] if i < 6 else 0))

    visit(1, 0, 0)
    assert 255 not in partial
    # At each of the three offsets, q[0] whole turns visit every residue.
    u = np.frombuffer(partial, dtype=np.uint8)
    v = np.frombuffer(feed, dtype=np.uint8)
    sq = np.empty(3 * size, dtype=np.uint8)
    mask = np.empty(3 * size, dtype=bool)
    initial = sum(phase[i][start[i]] for i in range(1, 15))
    p = initial - N * np.arange(size, dtype=np.int64)
    for shift in range(3):
        k = (start[0] + shift) % 3
        index = p % size
        sq[shift::3] = (u[index].astype(np.int16) - 6 + score[0][k]) ** 2
        mask[shift::3] = (v[index] & (1 << k)) != 0
        p += q[d[0][(k + 1) % 3]]
    assert mask[0] and mask.sum() == N
    return sq, mask


def compare(d, slots, r, q):
    raw = decompress((LOOP / "reports.gz").read_bytes())
    tapes = []
    pos = 0
    for digest in r["all_tapes"][:15]:
        size = int.from_bytes(raw[pos : pos + 4], "little")
        w = raw[pos + 4 : pos + 4 + size]
        pos += size + 4
        assert sha256(w).hexdigest() == digest
        tapes.append(iter(w))
    assert pos == len(raw)
    last = [(s - 1) % 3 for s in r["first"][:15]]
    score = ring(d)
    j = sum(score[i][last[i]] for i in range(6))
    answers = bytearray()
    arrivals = bytearray()
    for k in range(r["inlet_entrances"]):
        if k == R["SKIP"]:
            sq, mask = prediction(d, q, last)
        u, v = 15, 0
        while v < 15:
            if v == 0 and k >= R["SKIP"]:
                answers.append(j * j)
                arrivals.append(int(u == 15))
            assert next(tapes[v]) == slots[v][u]
            z = next(tapes[v])
            assert z == (last[v] + 1) % 3
            if v < 6:
                j += score[v][z] - score[v][last[v]]
            last[v] = z
            u, v = v, d[v][z]
    assert all(next(w, None) is None for w in tapes)
    R["work"](d, slots, r, last)
    values = np.frombuffer(answers, dtype=np.uint8)
    trigger = np.frombuffer(arrivals, dtype=bool)
    assert np.array_equal(values, np.resize(sq, len(values)))
    assert np.array_equal(trigger, np.resize(mask, len(trigger)))
    gaps = np.diff(np.flatnonzero(trigger)[: N + 1])
    assert np.bincount(gaps).tolist() == [0, 1013277, 380427, 172920]
    print("Interarrival counts", np.bincount(gaps).tolist())
    return values[trigger], values


def dynamics(readings, size):
    # Use the recorded extension beyond one cycle, including all windows
    # that cross its endpoint. Compare a shift by one origin.
    a = readings.astype(np.int64)
    x = a[:size]
    word = readings[:size].tobytes()
    assert (word + word).find(word, 1) == size
    assert len(a) > size + 3 and np.array_equal(a[size:], a[:-size])
    first = int(x.sum())
    products = [int(x @ a[i : i + size]) for i in range(4)]
    assert all(
        int(a[1 : size + 1] @ a[i + 1 : i + 1 + size]) == p
        for i, p in enumerate(products)
    )
    c0, c1, c2, c3 = [size * p - first**2 for p in products]
    y = a[1 : 1 + size]
    forward = int(np.count_nonzero((x == 9) & (y == 4)))
    backward = int(np.count_nonzero((x == 4) & (y == 9)))
    print(size, "Q sum", first, "products", products, "9,4 vs 4,9", forward, backward)
    assert forward != backward
    if size == N:
        assert c0 * c2 < c1**2 and c3 < 0
    else:
        assert c0 * c2 > c1**2 and c1 * c3 < c2**2
    # A single undamped harmonic would have r2 = 2*r1^2 - 1.
    assert c0 * c2 != 2 * c1 * c1 - c0 * c0
    spectrum = np.abs(np.fft.rfft(x)) / size
    peaks = np.argsort(spectrum[1:])[::-1] + 1
    print("Top seven", [(int(j), round(float(spectrum[j]), 8)) for j in peaks[:7]])
    return spectrum, peaks


def main():
    d, slots, r = R["chart"]()
    q = work(d, r)
    inlet, local = compare(d, slots, r, q)
    print("Predictions including initial cut", len(inlet), len(local))
    edges = {abs(q[i] - q[(i + 1) % 6]) for i in range(6)}
    s, p = dynamics(inlet, N)
    t, b = dynamics(local, 3 * q[0])
    assert set(p[:6]) == edges
    assert set(b[:6]) == edges - {abs(q[0] - q[5])} | {q[0] + q[1]}
    assert b[15] == abs(q[0] - q[5]) and b[4] == q[0] + q[1]
    assert s[p[5]] - s[p[6]] > 0.1 and t[b[5]] - t[b[6]] > 0.02
    for j in sorted(edges):
        print(
            j,
            "amplitudes",
            round(float(s[j]), 8),
            round(float(t[j]), 8),
            "second rank",
            int((t > t[j]).sum()),
        )
    assert s[p[0]] > 1 and t[b[0]] > 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
