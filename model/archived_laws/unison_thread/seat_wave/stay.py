"""First destinations that still hold the arriving load at their close."""

import json
import sys
from itertools import chain
from pathlib import Path

import numpy as np
from scipy.special import ndtr, roots_legendre
from scipy.integrate import quad_vec

from . import settle as s, launch as l

PACKET = s.HERE / "stay_reports.npz"


def integrate(m, threshold, adaptive=False):
    # Draw the signed closing meter of the receiving edge conditionally.
    # Integrate only its extra 3/4 chance of staying below threshold.
    root = np.sqrt(3)
    end = np.clip((threshold - m) / root, -10, 10)
    a = (np.roll(m, -1, axis=1) - m) / root
    b = (np.roll(m, 1, axis=1) - m) / root

    def density(z):
        return (
            0.5
            * np.exp(-z * z / 2)
            / np.sqrt(2 * np.pi)
            * (1 - 0.5 * ndtr(a - z))
            * (1 - 0.5 * ndtr(b - z))
        )

    def panel(low, high):
        def integrand(u):
            return (high - low) * density(low + (high - low) * u)

        if adaptive:
            return quad_vec(integrand, 0.0, 1.0, epsabs=1e-12, epsrel=1e-12)[0]
        x, w = roots_legendre(96)
        return sum(
            weight * integrand((node + 1) / 2) / 2
            for node, weight in zip(x, w, strict=True)
        )

    p = panel(-10.0, end) + panel(end, 10.0) / 4
    return np.column_stack((p, 1 - p.sum(axis=1)))


def retention(h, lab, rows, peers, y, closing):
    code = l.sphere._codes(h).reshape(len(h["faces"]), -1, 3).astype(int)
    at = np.empty(peers.shape, dtype=int)
    stay = np.full(len(rows), 3, dtype=int)
    for i, (k, a, q) in enumerate(rows):
        used = k + 1
        for j, b in enumerate(peers[i]):
            (slot,) = np.flatnonzero(lab[used, b] == a)
            at[i, j] = slot
            if j != y[i]:
                continue
            receipt = code[b, used, slot]
            if receipt // 27 != 1 or receipt // 3 % 3 != 1 + q:
                raise ValueError("no receipt")
            for w in code[b, used, slot + 1 :]:
                u, v, x, z = (w // d % 3 for d in (27, 9, 3, 1))
                if (u, v) != (1 + q, 1) or sorted([u, v]) != sorted([x, z]):
                    raise ValueError("arrival not isolated")
                if x != u:
                    break
            else:
                stay[i] = j
    if np.any(closing == 0.5) or not np.array_equal(at, 2 * (closing < 0.5)):
        raise ValueError("price or tie")
    return stay, at


def evidence(p, r, y):
    log_ratio = np.log(p / r)
    return l.ratio(log_ratio[np.arange(len(y)), y].sum(), (p * log_ratio).sum())


def conditional(z, held):
    result = dict(count=len(z), retained=int(held.sum()))

    def retention(price):
        return np.where(z < price, 1.0, 0.25)

    p = retention(0.5)

    def test(price):
        r = retention(price)
        if np.any((p == 1) & ~held):
            raise ValueError("retention failure")
        forbidden = int(sum((r == 1) & ~held))
        if forbidden:
            return dict(impossible=forbidden)
        ll = np.log(np.where(held, p, 1 - p) / np.where(held, r, 1 - r))
        return dict(impossible=0, log_ratio=float(ll.sum()))

    result.update(zero=test(0.0), one=test(1.0))
    for name, mask in (("below", z < 0.5), ("above", z > 0.5)):
        result[name] = [int(mask.sum()), int(held[mask].sum())]
    return result


def score(rows, y, stay, closing, at, signed):
    p = integrate(signed[0], 0.5)
    models = dict(
        additive=(signed[1], 0.5), zero=(signed[0], 0.0), one=(signed[0], 1.0)
    )
    compare = {
        name: evidence(p, integrate(*setting), stay) for name, setting in models.items()
    }
    launched = np.flatnonzero(y != 3)
    retained = conditional(closing[launched, y[launched]], stay[launched] != 3)
    brackets = {}
    for name, q in (("double", 1), ("vacancy", -1), ("both", None)):
        keep = rows[:, 2] == q if q else slice(None)
        z, slot = closing[keep], at[keep]
        last, first = z[slot == 2], z[slot == 0]
        brackets[name] = [
            float(last.max()) if last.size else None,
            float(first.min()) if first.size else None,
        ]
    return dict(
        trials=len(rows),
        miss=int(sum(y == 3)),
        expected_held=float(p[:, :3].sum()),
        held=retained,
        price=brackets,
        hidden=compare,
    )


def one(h, t, n):
    head, view = l.window.through(h, t, n)
    fields = l.fields(head, view["lab"], view["lo"][0] - view["hi"][0], False)
    means = np.stack([m for m, _ in fields], axis=1)
    rows = np.array(list(l.releases(head, n)))
    peers, signed = l.choices(head, rows, means)
    _, closing = l.choices(head, rows, t["close"][None, :n])
    y = l.observed(h, t["lab"], rows, peers)
    stay, at = retention(h, t["lab"], rows, peers, y, closing[0])
    return dict(rows=rows, y=y, stay=stay, closing=closing[0], at=at, signed=signed)


def extract(path):
    packets = {}
    history = {}
    for name in ("launch", "larger", "repeat_launch"):
        history.update(json.loads((s.HERE / (name + ".json")).read_bytes()))
    for key, h, t in chain(
        s.verified(s.MOTION, s.LAUNCH, s.launch_pin()),
        s.verified(s.THREE, s.LARGER, s.larger_pin()),
        s.verified(s.HOLD, s.STAY, s.stay_pin()),
    ):
        n = history[key]["labels"]
        data = one(h, t, n)
        for name, value in data.items():
            packets[key + "_" + name] = value
        if key in s.STAY:
            header, _ = l.window.through(h, t, 97)
            packets[key + "_through"] = np.array(json.dumps(header, sort_keys=True))
            packets[key + "_opening"] = t["lo"][0] - t["hi"][0]
            packets[key + "_orders"] = t["lab"][:97]
            packets[key + "_loops"] = t["rate"][:97]
    np.savez_compressed(path, **packets)


def report():
    with np.load(PACKET, allow_pickle=False) as data:
        return {
            key: score(
                **{
                    name: data[key + "_" + name]
                    for name in ("rows", "y", "stay", "closing", "at", "signed")
                }
            )
            for key in [*s.LAUNCH, *s.LARGER, *s.STAY]
        }


if __name__ == "__main__":
    if len(sys.argv) > 1:
        extract(Path(sys.argv[1]))
    else:
        print(json.dumps(report(), indent=2, allow_nan=False))
