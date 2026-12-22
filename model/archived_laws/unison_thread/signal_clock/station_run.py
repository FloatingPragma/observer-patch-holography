"""Condition initial loads and pair directions, then settle both legal executions."""

from contextlib import contextmanager
from functools import lru_cache
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from ..local_signal import feedback
from . import pulse_rate, rate
from .run import HERE, s

VIEW = HERE / "station_view"
ROUTES = {1033: (1026, 1038, 1033), 1038: (1035, 1033, 1038), 1215: (1206, 1212, 1215)}
BOOK = {
    str(1753001 + i): (1753001 + i, rate.B[i // 2 % 2], 2 * (i % 2) - 1)
    for i in range(32)
}


def pin():
    return dict(
        plan=s.digest(HERE / "STATION_PLAN.md"),
        alternative=s.digest(HERE / "retime.json"),
        collider=s.run.booking.KERNEL,
        kernel=s.run.KERNEL_HASH,
        numpy=np.__version__,
    )


@lru_cache(None)
def chart():
    info, data = rate.link.packet.load()
    _, layout = pulse_rate.addresses(info, data)
    lookup = np.full((1280, 1280), -1, dtype=int)
    a, b = layout.pair.T
    lookup[a, b] = lookup[b, a] = np.arange(len(a))
    return layout, lookup


def prepare(seed, h, q):
    return prepare_at(seed, [(h, q, 162)])


@contextmanager
def prepare_at(seed, settings, quiet=False):
    finish = max(t for _, _, t in settings)
    mesh, lookup = chart()
    low = mesh.pair[:, 0]
    slots = {
        u: np.flatnonzero((mesh.pair == u).any(axis=1))
        for h, _, _ in settings
        for u in ROUTES[h]
    }
    used = []

    class Instrument(np.random.Generator):
        count = 0
        loaded = False

        def integers(self, *args, **kwargs):
            a = super().integers(*args, **kwargs)
            if self.loaded or args != (7,) or kwargs != {"size": 1280}:
                raise ValueError("unexpected draw")
            self.loaded = True
            a.fill(1)
            for h, q, _ in settings:
                reserve = ROUTES[h][0]
                a[h], a[reserve] = (6, 0) if q > 0 else (0, 6)
            return a

        def normal(self, *, size):
            z = super().normal(size=size)
            if size != (2, len(low)):
                return z
            self.count += 1

            def keep(u, sign, exclude=None):
                ids = slots[u]
                if exclude is not None:
                    ids = ids[ids != lookup[u, exclude]]
                wanted = np.where(low[ids] == u, sign, -sign) > 0
                turn = ids[(z[0, ids] > z[1, ids]) != wanted]
                z[:, turn] = z[::-1, turn].copy()

            for h, q, send in settings:
                reserve, middle, _ = ROUTES[h]
                if quiet:
                    from ..source_release.run import truncate

                    i = slots[h]
                    avg = z[:, i].mean(axis=0)
                    a = truncate(
                        (z[0, i] - z[1, i]) / np.sqrt(2), -1e-7, 1e-7
                    ) / np.sqrt(2)
                    z[0, i], z[1, i] = avg + a, avg - a
                if self.count <= send + 1:
                    keep(h, q)
                    if self.count < send:
                        keep(reserve, -q)
                    elif self.count == send:
                        keep(reserve, -q, middle)
                        keep(middle, -q, h)
                    else:
                        keep(middle, -q, h)
            if self.count > finish + 1:
                raise ValueError("missed release")
            return z

    def start(key):
        if used or key != seed:
            raise ValueError("opening")
        s.shuttle.np = np
        used.append(Instrument(np.random.default_rng(seed).bit_generator))
        return used[0]

    with patch.object(
        s.shuttle, "np", SimpleNamespace(random=SimpleNamespace(default_rng=start))
    ):
        yield
    if (
        len(used) != 1
        or not used[0].loaded
        or used[0].count not in (finish, finish + 1)
    ):
        raise ValueError("wrong length")


def window(sample, h, seals):
    info, tape, sign, stamp = s.law.deliver(*sample, h)
    if stamp["receiver"] != h or stamp["active_sha256"] != seals[0]["active_sha256"]:
        raise ValueError("probe delivery")
    n = info["passes"]
    sites = np.array(ROUTES[h])
    lab = tape["lab"][:, sites]
    code = (
        rate.link.packet.order.sphere._codes(info)
        .reshape(1280, n, 3)
        .transpose(1, 0, 2)
    )
    u = np.arange(n)[:, None, None]
    hit = tape["lab"][u, lab] == sites[None, :, None, None]
    if not np.all(hit.sum(-1) == 1):
        raise ValueError("unmatched contact")
    back = code[u, lab, hit.argmax(-1)]
    ids = chart()[1][sites[None, :, None], lab]
    if ids.min() < 0 or np.count_nonzero(sign[:, h]) != 1:
        raise ValueError("probe read")
    return stamp, dict(
        lab=lab,
        word=code[:, sites],
        other=back,
        lo=tape["lo"][u, ids],
        hi=tape["hi"][u, ids],
        sign=sign[:, sites],
    )


def one(job):
    kernel, root, key, setting = job
    seed, h, q = setting
    with prepare(*setting):
        sample = s.law.settle(3, seed, kernel)
    with prepare(*setting):
        s.check_replay(sample, s.law.simulate(3, seed, late=True))
    seals = s.run.check_copies(*sample)
    stamp, data = window(sample, h, seals)
    n = sample[0]["passes"]
    file = root / (key + ".npz")
    np.savez_compressed(file, **data)
    print(key, n, flush=True)
    return key, dict(
        setting=setting,
        writes=n,
        strict=sample[0]["strict_repairs"],
        seals=[*seals, stamp],
        full=feedback.full_digest(sample),
        file=s.digest(file),
    )


if __name__ == "__main__":
    s.repeat.generate(Path(sys.argv[1]), Path(sys.argv[2]), BOOK, pin(), task=one)
