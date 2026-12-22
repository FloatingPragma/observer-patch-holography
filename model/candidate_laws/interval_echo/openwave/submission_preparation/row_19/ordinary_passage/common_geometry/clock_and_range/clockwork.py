"""Read both quadratures of a supported ordinary clock beside a native stored write."""

import argparse
import numpy as np
from scipy.linalg import expm

from ..acquire import ordinary, publications, store_or_check
from .measure import HERE, N, clocks, counts
from .motion import MASKS

TICKS = tuple(j / 32 for j in range(65))


def native(k, q):
    law = ordinary.law
    a, b = law.local_term_parts()
    step = expm(-1j * (a + k * b) / 32)
    # The write and the evacuated reference arm carry the same actual head.
    heads = [0]
    for word in ((2, 0), (0, 2)):
        heads.extend(
            int(i // 9)
            for i in np.flatnonzero(abs(law.echo()[:, law.SRC.index(word)]) > 1e-9)
        )
    assert len(set(heads)) == 5
    ref = np.eye(99)[:, [9 * i + law.SRC.index((0, 0)) for i in heads]]
    src = np.eye(99)[:, [9 * i + law.SRC.index((q, 0)) for i in heads]]
    table = []
    for _ in TICKS:
        v = ref[law.SRC.index((0, 0)) :: 9]
        w = src[law.SRC.index((q, 0)) :: 9]
        g = np.sum(v.conj() * w, axis=0)
        live = (np.sum(abs(w) ** 2, axis=0) + np.sum(abs(v) ** 2, axis=0)) / 2
        row = []
        for sel in ([0], [1, 2, 3, 4]):
            accepted = float(np.mean(live[sel]))
            z = np.mean(g[sel])
            row.append(
                [
                    [(accepted + s) / 2, (accepted - s) / 2, 1 - accepted]
                    for s in (z.real, -z.imag)
                ]
            )
        table.append(np.maximum(row, 0))
        ref, src = step @ ref, step @ src
    return np.array(table)


def run():
    rng = np.random.default_rng(19293911)
    pulse, _ = ordinary.transport.source.native_apparatus()
    data = dict(starts=N, times=list(TICKS), clock=clocks(TICKS, rng), readers={})
    for k in (8, 7):
        for q in (1, 2):
            table = native(k, q)
            curves = {}
            for arm in ("blank", "write", "sparse", "dense"):
                frames = []
                for i in range(len(TICKS)):
                    quad = []
                    for axis in (0, 1):
                        raw = np.zeros((2, 3), dtype=np.int64)
                        if arm in ("blank", "write"):
                            raw[0] = counts(rng, N, table[i, int(arm == "write"), axis])
                        else:
                            pubs = publications(rng, pulse, arm, N)
                            for n, (left, right) in zip(
                                np.sum(pubs, axis=0), MASKS, strict=True
                            ):
                                raw[right] += counts(rng, n, table[i, left, axis])
                        assert raw.sum() == N
                        quad.append(raw.tolist())
                    frames.append(quad)
                curves[arm] = frames
            data["readers"][f"{k}_{q}"] = curves
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    arg = p.parse_args()
    store_or_check(HERE / "clocks.json", run(), arg.write)
    print(
        "Verified both supported phase clocks, two independently tagged publications and every time or refusal."
    )
