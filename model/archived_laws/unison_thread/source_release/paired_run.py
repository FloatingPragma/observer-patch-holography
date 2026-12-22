"""Same L1 source up to close 2. Then read the held hand or release the probe."""

from contextlib import contextmanager
import json
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from . import run as r
from .clock import run as control

VIEW = r.HERE / "paired_view"
PLAN = "PAIRED_PLAN.md"
START = 1741001
BOOK = {}
for i in range(384):
    q = r.SIGNS[(i // 6) % 2]
    for source in r.LEVELS:
        for bits in [None, *range(8)] if i < 12 else [None]:
            BOOK[f"{len(BOOK):04}"] = (START + i, q, source, i % 6, bits)


def pin():
    return dict(**r.pin(), stationary=control.PLAN, design=r.s.digest(r.HERE / PLAN))


@contextmanager
def prepare(setting):
    seed, q, source, perm, bits = setting
    _, mesh, edge, ids, orientation = r.chart()
    remote = np.flatnonzero((mesh.pair == 13).any(1))
    sense = np.where(mesh.pair[remote, 0] == 13, -q, q)
    to15 = edge[13, 15]
    keep15 = edge[14, 15]

    class Probe(np.random.Generator):
        turn = 0
        stage = 0

        def integers(self, *args, **kwargs):
            draw = super().integers(*args, **kwargs)
            if self.stage or args != (7,) or kwargs != {"size": 80}:
                raise ValueError("unexpected load draw")
            self.stage = 1
            a = np.ones(80, int)
            a[[0, 4, 12, 13]] += [-source, source, q, -q]
            return np.array([0, 1, 6], dtype=draw.dtype)[a]

        def permutation(self, n):
            if self.stage != 1 or n != 80:
                raise ValueError("ballot")
            self.stage = 2
            return np.argsort(
                np.lexsort((super().permutation(n), np.isin(np.arange(n), [0, 4])))
            )

        def normal(self, *, size):
            z = super().normal(size=size)
            if size == (2, 120):
                self.turn += 1
                if self.turn > 3:
                    return z

                def order(idx, low):
                    flip = idx[(z[0, idx] > z[1, idx]) != low]
                    z[:, flip] = z[::-1, flip].copy()

                avg = z.mean(0)
                angle = (z[0] - z[1]) / np.sqrt(2)
                if self.turn == 1:
                    angle = r.truncate(angle, -1.0e-6, 1.0e-6)
                    z = np.array([avg + angle / np.sqrt(2), avg - angle / np.sqrt(2)])
                    order(ids, q * orientation > 0)
                else:
                    center = np.pi / (4 if self.turn == 2 else 2)
                    mag = r.truncate(angle[ids], center - 0.01, center + 0.01)
                    polarity = q * orientation
                    if self.turn == 3 and bits is not None:
                        polarity = 2 * ((bits >> np.arange(3)) % 2) - 1
                    z[0, ids] = avg[ids] + polarity * mag / np.sqrt(2)
                    z[1, ids] = avg[ids] - polarity * mag / np.sqrt(2)
                go = (remote == to15) & (self.turn == 3 and bits is None)
                order(remote, (sense > 0) ^ go)
                if self.turn == 3:
                    order(np.array([keep15]), q > 0)
            elif size == 120 and self.turn == 2:
                centers = r.PANEL["fine"] * np.arange(-1, 2)
                angles = r.truncate(
                    z[ids],
                    (centers - 0.002) / np.sqrt(3),
                    (centers + 0.002) / np.sqrt(3),
                )
                z[ids] = orientation * angles[list(r.PERMS[perm])]
                lead = np.where(remote == to15, 3.0, -1.0)
                z[remote] = sense * r.truncate(
                    z[remote], (lead - 0.01) / np.sqrt(3), (lead + 0.01) / np.sqrt(3)
                )
            elif size not in (120, (42, 4)):
                raise ValueError("unknown instrument")
            return z

    used = []

    def opening(key):
        if used or key != seed:
            raise ValueError("stream")
        r.shuttle.np = np
        used.append(Probe(np.random.default_rng(seed).bit_generator))
        return used[0]

    with patch.object(
        r.shuttle, "np", SimpleNamespace(random=SimpleNamespace(default_rng=opening))
    ):
        yield
    if len(used) != 1 or used[0].turn < 3 or used[0].stage != 2:
        raise ValueError("failed preparation")


def one(job):
    kernel, root, key, setting = job
    with prepare(setting):
        sample = r.s.law.settle(1, setting[0], kernel)
    with prepare(setting):
        r.s.check_replay(sample, r.s.law.simulate(1, setting[0], late=True))
    (head, tape, sign), seals = control.deliveries(sample)
    n = head["passes"]
    path = root / (key + ".npz")
    np.savez_compressed(
        path,
        initial=np.array(head["initial_loads"], "u1"),
        ballot=np.array(head["ballots"], "u1"),
        word=r.s.reader.sphere._codes(head).reshape(80, n, 3).transpose(1, 0, 2)[:3],
        hand=sign[:3],
        lab=tape["lab"][:3].astype("u1"),
        lo=tape["lo"][:3],
        hi=tape["hi"][:3],
        rate=tape["rate"][:2],
        close=tape["close"][:2],
    )
    if int(key) % 100 == 0:
        print(key, setting, n, flush=True)
    return key, dict(
        writes=n,
        strict=head["strict_repairs"],
        setting=setting,
        seals=seals,
        full=r.feedback.full_digest(sample),
        file=r.s.digest(path),
    )


def pack(root, view=VIEW):
    view.mkdir(exist_ok=False)
    meta = json.loads((root / "manifest.json").read_bytes())
    arrays = {}
    for key in BOOK:
        file = root / (key + ".npz")
        if r.s.digest(file) != meta["cases"][key]["file"]:
            raise ValueError("window")
        with np.load(file) as z:
            for name, value in z.items():
                arrays.setdefault(name, []).append(value)
    path = view / "records.npz"
    np.savez_compressed(path, **{name: np.stack(v) for name, v in arrays.items()})
    meta["records"] = r.s.digest(path)
    (view / "manifest.json").write_text(json.dumps(meta, indent=1) + "\n")


if __name__ == "__main__":
    repo, root, *out = map(Path, sys.argv[1:])
    if len(out) > 1:
        raise SystemExit("expected COLLIDER RUNS [VIEW]")
    r.s.repeat.generate(repo, root, BOOK, pin(), task=one)
    pack(root, *out)
