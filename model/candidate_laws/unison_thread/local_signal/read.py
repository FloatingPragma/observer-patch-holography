"""Predict one undelivered comparison using two local instruments."""

import json
import numpy as np
from scipy.special import erfi, logsumexp
from ...chime import ports
from . import packet
from .settle import rings, ROOT, digest

LAMBDA = (0.05, 0.1, 0.2, 0.4, 0.6, 0.8)


def incoming(labels, words, peer):
    """Only this receiver's three appointments with partners."""
    _, c = packet.contact(labels, words, peer)
    return (c // 9 % 3).astype(int) - 1


def bit(off):
    """Positive when the lower-address home wins."""
    return 2 * (off[..., 0] > off[..., 1]).astype(int) - 1


def means(port, rev, local, target, sign):
    """Condition on B's two contrasts and one prospective remote sign."""
    if (
        target not in (1, 2)
        or sign not in (-1, 1)
        or local.shape != port.shape[:-1] + (2, 2)
    ):
        raise ValueError("unknown query")
    z = (local[..., 0] - local[..., 1]) / np.sqrt(12.0)
    pulse = np.full(port.shape, np.exp(-0.5), complex)
    pulse[..., target] *= 1 + 1j * sign * erfi(1 / np.sqrt(2))
    pulse[..., [0, 4]] = np.exp(1j * z)
    w = (np.where(rev, pulse.conj(), pulse) - 1)[..., None, None]
    group = np.eye(5) + w * ports.P[port] + w.conj() * ports.Q[port]
    product = group[..., 0, :, :]
    for i in range(1, 5):
        product = group[..., i, :, :] @ product
    diag = np.diagonal(product, axis1=-2, axis2=-1)
    a, b = diag[..., :3].sum(-1), diag[..., 3:].sum(-1)
    return np.stack([a.real, a.imag, b.real, b.imag], -1)


def local_score(port, rev, local, reading, target):
    plus, minus = (means(port, rev, local, target, b) for b in (1, -1))
    return np.sum((plus - minus) * (reading - (plus + minus) / 2), -1) / 3


def earned(x, y):
    xy = x * y
    log = np.array([np.log1p(bet * xy).sum() for bet in LAMBDA])
    return dict(
        writes=len(x),
        guesses=int(np.count_nonzero(x)),
        right=int((xy > 0).sum()),
        log_e=float(logsumexp(log) - np.log(len(log))),
    )


def likelihood(scores, y):
    return dict(
        n=int(y.size),
        right=int((scores * y > 0).sum()),
        log_e=float(np.sum(np.log(2.0) - np.logaddexp(0.0, -scores * y))),
    )


def mechanism(homes, orders, words, source, receiver, answers, guess):
    i, a = packet.contact(orders[:, 1], words[:, 1], homes[source])
    j, _ = packet.contact(orders[:, 1], words[:, 1], homes[receiver])
    total = a // 27 + a // 9 % 3
    used = total % 2 == 1
    direct = used & (i + 1 == j)
    np.testing.assert_array_equal(
        guess[direct] + 1, total[direct] // 2 + (answers[direct] > 0)
    )
    return np.column_stack([used, direct])


def report(rows):
    out = dict(
        n=len(rows),
        writes=sum(x[1]["writes"] for x in rows),
        strict=sum(x[1]["strict"] for x in rows),
        zero=sum(x[1]["writes"] == 0 for x in rows),
    )
    for source, receiver, label in [(2, 0, "to_zero"), (0, 2, "from_zero")]:
        trials = []
        for level, _, r in rows:
            homes = rings(level)[0][0]
            x = incoming(r["lab"][:, receiver], r["word"][:, receiver], homes[1])
            edge = 1 if source == 2 else 0
            y = bit(r["offers"][:, edge]) * (1 if homes[1] < homes[source] else -1)
            counts = mechanism(homes, r["lab"], r["word"], source, receiver, y, x)
            trials.append((x, y, np.r_[0, x[:-1]][: len(x)], counts))
        x, y, z, counts = map(np.concatenate, zip(*trials, strict=True))
        out[label] = dict(
            **earned(x, y),
            previous=earned(z, y),
            odd=int(counts[:, 0].sum()),
            consecutive=int(counts[:, 1].sum()),
        )
    for target, label in [(1, "MA"), (2, "AD")]:
        pairs = []
        for level, _, r in rows:
            if not len(r["readings"]):
                continue
            _, _, rev, port = rings(level)
            local = r["first"][0][:, [0, 4]]
            score = local_score(port, rev, local, r["readings"][0], target)
            pairs.append((score, bit(r["first"][0, :, target])))
        scores, y = map(np.stack, zip(*pairs, strict=True))
        out[label] = dict(
            **likelihood(scores, y),
            other=likelihood(scores, np.roll(y, -1, axis=1)),
            home0=likelihood(scores[:, 0], y[:, 0]),
        )
    return out


def read():
    rows = list(packet.load())
    return dict(
        source=digest(ROOT / "manifest.json"),
        all=report(rows),
        **{f"L{level}": report([r for r in rows if r[0] == level]) for level in (1, 2)},
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=1))
