"""Two pure-colour comparisons on the paper's five-level code. No payment input."""

from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[5]
SCREEN = run_path(str(LAW / "screen.py"))


def bracket(x, y):
    return (x @ y - y @ x) % 11


def minor():
    # Coordinates in a face basis. Reduce 1/sqrt(5) to 3 and i/tan(pi/5)
    # to 2. A nonzero minor here implies complex independence upstairs.
    s, d = 3, 2
    assert (5*s*s - 1) % 11 == (d*d + 1 + 2*s) % 11 == 0
    gram = np.full((3, 3), s, dtype=np.int64)
    np.fill_diagonal(gram, 1)
    p, q, r = (np.diag(e) @ gram for e in np.eye(3, dtype=np.int64))
    a, b = ((d*(v-p) + bracket(p, v)) % 11 for v in (q, r))
    c = bracket(b, a)
    e, f = bracket(a, c), bracket(b, c)
    g = bracket(a, e)
    basis = (a, b, c, e, f, g, bracket(b, e), bracket(a, g))
    mat = np.array(basis).reshape(8, 9)[:, :8].copy()
    det = 1
    for j in range(8):
        i = next(i for i in range(j, 8) if mat[i, j] % 11)
        if i != j:
            mat[[i, j]] = mat[[j, i]]
            det *= -1
        pivot = int(mat[j, j])
        det = det * pivot % 11
        for i in range(j+1, 8):
            factor = int(mat[i, j]) * pow(pivot, -1, 11)
            mat[i] = (mat[i] - factor * mat[j]) % 11
    return det


def compare(x, y):
    np.testing.assert_allclose(x, y, atol=2e-12, rtol=0)


def pulse_table():
    # Rebuild the two inequivalent triples from the contact graph.
    n = SCREEN["_icosahedron_points"]()
    graph = np.zeros((12, 12))
    for a, b, c in SCREEN["FACES"]:
        graph[a, b] = graph[b, c] = graph[c, a] = 1
    values, basis = np.linalg.eigh(graph)
    m = 2*basis[:, np.isclose(values, -np.sqrt(5))]
    compare(np.linalg.norm(m, axis=1), np.ones(12))
    compare(m, -m[::-1])
    compare(n, -n[::-1])
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    colour, weak = [], []
    for p, v in zip(n, m):
        spin = -1j*np.cross(p, np.eye(3)).T
        colour.append((np.eye(3) - np.outer(p, p) + spin)/2)
        weak.append((np.eye(2) + np.einsum("i,ijk->jk", v, pauli))/2)
    colour, weak = np.array(colour), np.array(weak)
    for projectors in (colour, weak):
        compare(projectors @ projectors, projectors)
    weights = 1/12 - m[:, 2]/4
    compare(np.einsum("i,ijk->jk", weights, colour), np.eye(3)/3)
    compare(-np.einsum("i,ijk->jk", weights, weak), np.diag([0, -1]))
    z = np.exp(2j*np.pi/5)
    return n, np.eye(3) + (z-1)*colour, np.eye(2) + (z.conjugate()-1)*weak


def check():
    assert minor() == 3
    n, colour, weak = pulse_table()
    s = 1/np.sqrt(5)
    c, w = colour @ colour[::-1], weak @ weak[::-1]
    compare(w, np.tile(np.exp(-2j*np.pi/5)*np.eye(2), (12, 1, 1)))
    words = []
    for face in SCREEN["FACES"]:
        for p, q in zip(face, face[1:] + face[:1]):
            compare(n[p] @ n[q], s)
            v = c[p] @ c[q].conj().T
            compare(np.linalg.det(v), 1)
            compare(np.trace(v), 1 + 2*s)
            compare(w[p] @ w[q].conj().T, np.eye(2))
            words.append(v)
        p, q, r = face
        left, right = (c[p] @ c[j].conj().T for j in (q, r))
        mean = (4*np.eye(3) - left - left.conj().T - right - right.conj().T)/8
        compare(np.linalg.eigvalsh(mean)[0], (1-s)/(4*(1+s)))
    assert len(words) == 60
    # Compare every matrix unit on the octet and the scalar, independently
    # of the trace argument. The transposes here are ordinary transposes.
    compare(np.mean(words, axis=0), np.eye(3)*(1+2*s)/3)
    for e in np.eye(9).reshape(9, 3, 3):
        trace = np.trace(e)*np.eye(3)/3
        tilt = (e-e.T)/2
        stretch = (e+e.T)/2 - trace
        got = np.mean([v @ e @ v.conj().T for v in words], axis=0)
        compare(got, trace + s*tilt/3 + (3*s+4/5)*stretch/5)
    print("Minor 3 modulo 11. All 20 faces and 60 directed comparisons match.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
