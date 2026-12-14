"""Short single-receiver comparisons on arbitrary junction preparations."""

from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import remote_work as lab

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
SETTINGS = [(5, (1, 4, 0)), (6, (1, 4))]
IDENTITY = np.eye(12)


def vector(a):
    v = np.asarray(a).reshape(-1, 144)
    return np.hstack([v.real, v.imag])


def pull(u, e):
    return u.conj().T @ e @ u


def residual(target, menu, scale):
    """Pair giving identical readings on the menu, separated on the target."""
    a = vector(menu)
    w = vector(target)
    re, im = (w - (w @ np.linalg.pinv(a, rcond=1e-12)) @ a).reshape(2, 12, 12)
    d = re + 1j * im
    d = (d + d.conj().T) / 2
    d *= scale / np.linalg.norm(d, 2)
    return np.stack([(IDENTITY + d) / 12, (IDENTITY - d) / 12])


def read(effects, pair):
    return vector(pair) @ vector(effects).T


class Receiver:
    def __init__(self):
        g, h, lines, _ = lab.source.basis()
        assert g.owners == (917, 919, 925, 950)
        w = np.array(g.words)
        self.mark = {k: np.diag(1.0 * (w[:, 2] == k)) for k in (1, 4, 0)}
        self.b = np.array([np.diag(w[:, 3] == k) for k in (1, 4)])
        t = [expm(-1j * x) for x in h]
        self.u = [IDENTITY]
        for n in range(20):
            self.u.append(t[n % 3] @ self.u[-1])
        self.cost = np.array([pull(self.u[i], x) for i, x in enumerate(h)])
        self.proj = np.array([np.outer(x, x.conj()) for x in lines[0].T])
        self.stat = np.einsum("ik,kab->iab", read(self.proj, self.cost), self.proj)
        self.target = np.array(
            [
                *self.cost,
                self.cost[2] - self.cost[1],
                self.stat.mean(0),
                self.stat[2] - self.stat[0],
                *self.ports(0, 6, 4, 1),
            ]
        )

    def ports(self, i, j, k, sign):
        pulse = IDENTITY + (1j * sign - 1) * self.mark[k]
        return pull(self.u[3 * j + 2] @ pulse @ self.u[3 * i], self.b)

    def design(self, n, labels):
        menu = [IDENTITY]
        for i in range(n):
            for j in range(n - i):
                for k in labels:
                    for sign in (-1, 1):
                        menu.extend(self.ports(i, j, k, sign))
        return np.array(menu)

    def early(self, n, labels):
        """One fewer stop. Include no pulse, even at launch."""
        menu = [IDENTITY, *self.b]
        for i in range(n - 1):
            menu.extend(pull(self.u[3 * i + 2], self.b))
            for j in range(n - 1 - i):
                if len(labels) == 2:
                    for k in labels:
                        for sign in (-1, 1):
                            menu.extend(self.ports(i, j, k, sign))
                else:
                    # All diagonal phases, not only one projector at a time.
                    m = pull(self.u[3 * j + 2], self.b)
                    for k, x in enumerate(labels):
                        for y in labels[:k]:
                            z = pull(self.u[3 * i], self.mark[x] @ m @ self.mark[y])
                            adj = z.conj().transpose(0, 2, 1)
                            menu.extend(z + adj)
                            menu.extend(1j * (z - adj))
        return np.array(menu)

    def challenge(self):
        # Keep every unpulsed joint placement probability through count 17,
        # every sweep population, launch price and first mean.
        menu = [*self.proj, self.cost[0], self.cost.mean(0)]
        for u in self.u[:18]:
            menu.extend(np.einsum("ij,ik->ijk", u.conj(), u))
        return residual(self.target[3], menu, 0.9)


def ints(x):
    return np.rint(x * UNIT).astype(np.int64).tolist()


def run():
    r = Receiver()
    pair = r.challenge()
    versions = []
    for n, labels in SETTINGS:
        menu = r.design(n, labels)
        early = r.early(n, labels)
        alt = residual(r.target[4], early, 0.9)
        versions.append(
            dict(
                counts=3 * n - 1,
                labels=list(labels),
                early_rank=int(np.linalg.matrix_rank(vector(early), tol=1e-10)),
                early_mean_prices=ints(read(r.target[4], alt)[:, 0]),
                receiver=ints(read(menu[1:], pair)),
            )
        )
    return dict(
        unit=UNIT,
        outputs=[
            "A",
            "B",
            "C",
            "C-B",
            "stationary_mean",
            "stationary_C-A",
            "held_colour",
            "held_upper",
        ],
        target=ints(read(r.target, pair)),
        versions=versions,
        absolute_mass=None,
    )


def verify():
    target = json.loads(OUT.read_text())
    actual = run()

    def near(a, b, k):
        x, y = np.array(a.pop(k)), np.array(b.pop(k))
        assert x.shape == y.shape and np.max(abs(x - y)) <= 1

    near(actual, target, "target")
    for a, b in zip(actual["versions"], target["versions"], strict=True):
        near(a, b, "early_mean_prices")
        near(a, b, "receiver")
    assert actual == target


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    if parser.parse_args().write:
        OUT.write_text(json.dumps(run(), indent=2) + "\n")
    verify()
