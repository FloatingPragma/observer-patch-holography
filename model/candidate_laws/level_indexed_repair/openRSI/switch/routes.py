"""Two slots, qubit wires. Choi probes, cyclic factors and protected memories."""

from itertools import product
import numpy as np


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=2e-13)


def outer(x, y):
    return np.outer(x, y.conj())


IDENTITY = np.eye(2)
H = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
Z = np.diag([1, -1])
PLUS = H[0]


def opened():
    # Outputs a,b,(t,Q), inputs (label,s),x,y. x and y are the local outputs.
    u = np.zeros((2,) * 8)
    for i, s, x, y in product(range(2), repeat=4):
        a, b, t = (s, x, y) if i == 0 else (y, s, x)
        u[a, b, t, i, i, s, x, y] = 1
    close(u.reshape(16, 16).T @ u.reshape(16, 16), np.eye(16))
    # With control fixed, factor out the terminal control and expose half pairs.
    return u, [
        u[:, :, :, i, i].transpose(3, 0, 4, 1, 5, 2) / np.sqrt(8) for i in range(2)
    ]


def markov(u):
    # Unnormalized Choi. Each marginal is tensored with missing output identities.
    vec = u.reshape(2, 2, 4, 16)
    factors = []
    for i in range(3):
        q = np.moveaxis(vec, i, 0)
        m = np.einsum("aijx,bijy->axby", q, q)
        order = [i] + [j for j in range(3) if j != i] + [3]
        fmt = [order.index(j) for j in range(4)]
        f = np.einsum("axby,ik,jl->aijxbkly", m, np.eye(q.shape[1]), np.eye(q.shape[2]))
        factors.append(f.transpose(fmt + [j + 4 for j in fmt]).reshape(256, 256))
        # Neither laboratory receives its own output, even on off-diagonal inputs.
        if i != 2:
            z = m.reshape(q.shape[0], 4, 2, 2, q.shape[0], 4, 2, 2)
            for j, k in product(range(2), repeat=2):
                cut = np.take(np.take(z, j, axis=6 + i), k, axis=2 + i)
                base = np.take(np.take(z, 0, axis=6 + i), 0, axis=2 + i)
                close(cut, (j == k) * base)
    for i, j in ((0, 1), (1, 2), (0, 2)):
        close(factors[i] @ factors[j], factors[j] @ factors[i])
    close(factors[0] @ factors[1] @ factors[2], outer(vec, vec))


def link(wire, source, alice, bob):
    # Two slot Bell contractions, one source contraction. Retain both memories.
    return np.sqrt(8) * np.einsum("saxbyt,s,pxa,qyb->pqt", wire, source, alice, bob)


def direct(i, source, alice, bob):
    if i == 0:
        return np.einsum("a,pba,qtb->pqt", source, alice, bob)
    return np.einsum("b,qab,pta->pqt", source, bob, alice)


def channel(kraus, i, j):
    return sum(outer(k[:, i], k[:, j]) for k in kraus)


def tomography(kraus):
    # Deliberately use only density inputs.
    def send(v):
        return sum(outer(k @ v, k @ v) for k in kraus)

    a, b = map(send, IDENTITY)
    r = 2 * send(PLUS) - a - b
    t = 2 * send(np.array([1, 1j]) / np.sqrt(2)) - a - b
    c = (r + 1j * t) / 2
    return [[a, c], [c.conj().T, b]]


def record(wires, kraus):
    blocks = tomography(kraus)
    mem = [np.einsum("x,pa->pxa", IDENTITY[1], IDENTITY) for _ in range(2)]
    arms = [link(w, IDENTITY[0], *mem).reshape(4, 2) for w in wires]
    rho = (
        sum(
            np.kron(arms[i] @ arms[j].conj().T, blocks[i][j])
            for i, j in product(range(2), repeat=2)
        )
        / 2
    )
    close(rho[2:4, 4:6], channel(kraus, 0, 1) / 2)
    # Orthogonal outside tag of Alice's bit, then ignore that tag.
    archived = rho.copy()
    archived[:4, 4:] = archived[4:, :4] = 0
    close(archived[2:4, 4:6], 0)
    return 0.5 + np.linalg.svd(rho[2:4, 4:6], compute_uv=False).sum()


def main():
    u, wires = opened()
    markov(u)
    rng = np.random.default_rng(1202)

    def isometry():
        z = rng.normal(size=(6, 2)) + 1j * rng.normal(size=(6, 2))
        return np.linalg.qr(z)[0].reshape(3, 2, 2)

    for _ in range(12):
        a, b = isometry(), isometry()
        target = np.array([1, 1j]) / np.sqrt(2)
        for i, w in enumerate(wires):
            close(link(w, target, a, b), direct(i, target, a, b))
        ks = isometry()
        fitted = tomography(ks)
        for i, j in product(range(2), repeat=2):
            close(fitted[i][j], channel(ks, i, j))
    for i, w in enumerate(wires):
        close(link(w, IDENTITY[0], IDENTITY[None], IDENTITY[None]).ravel(), IDENTITY[0])
        for x, y in product(range(2), repeat=2):
            a, b = [np.einsum("x,pa->pxa", IDENTITY[k], IDENTITY) for k in (x, y)]
            out = link(w, IDENTITY[0], a, b)
            want = np.zeros_like(out)
            want[(0, x, y) if i == 0 else (y, 0, x)] = 1
            close(out, want)
        bad = np.einsum("ij,saxbyj->saxbyi", Z, w)
        close(np.vdot(w, bad), 0)
        close(np.linalg.norm(bad), 1)
    dephase = [np.diag(row) for row in IDENTITY]
    hidden = [k @ H for k in dephase]
    for i in range(2):
        close(channel(hidden, i, i), IDENTITY / 2)
    close(channel(hidden, 0, 1), Z / 2)
    close([record(wires, k) for k in [[IDENTITY], dephase, hidden]], [1, 0.5, 1])
    print("Markov factors and coherent contraction checked. Best 11 events 1, 1/2, 1.")


if __name__ == "__main__":
    main()
