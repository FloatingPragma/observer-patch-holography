"""A one-sweep test of paid exchange and reduced entropy on the six holders."""

import json
from pathlib import Path

import numpy as np

from ..rest_reference import field_blind as guide


def preparations():
    d = np.array([[0, 1, -1 - 2j], [1, 0, 0], [-1 + 2j, 0, 0]])
    v = np.eye(6)[:, :3]
    return dict(
        local=v @ d @ v.T,
        reflected=(v + v[::-1]) @ d @ (v + v[::-1]).T,
        separate=v @ d @ v.T + v[::-1] @ d @ v[::-1].T,
    )


def read():
    _, sector, ix, _, _, _, _ = guide.setup()
    src = json.loads(Path(guide.__file__).with_suffix(".json").read_bytes())
    results = []
    for name, d in preparations().items():
        for sign in [-1, 1]:
            rho = (np.eye(6) + 1) / 12 + sign * d / 72
            w, v = np.linalg.eigh(rho)
            assert min(w) > 0
            starts = np.empty_like(v)
            starts[ix] = v
            for step in range(3):
                rays = np.column_stack([sector.evolve(step, z) for z in starts.T])[ix]
                loc = abs(rays) ** 2 @ w
                odd = (abs(np.diff(rays, axis=0)) ** 2 / 2) @ w
                left = rays[:3]
                # Two independently drawn copies of the three-holder register.
                pair = left.conj().T @ left
                purity = (1 - loc[:3].sum()) ** 2 + w @ (abs(pair) ** 2) @ w
                results.append(
                    dict(
                        trial=name,
                        sign=sign,
                        count=step,
                        presence=np.rint(1e10 * loc).astype(int).tolist(),
                        adjacent=np.rint(1e10 * odd).astype(int).tolist(),
                        copy_odd=round(float((1 - purity) / 2) * 1e10),
                    )
                )
    return dict(
        source={
            k: src[k]
            for k in (
                "release",
                "level",
                "seed",
                "manifest_sha256",
                "archive_sha256",
                "path",
                "layers",
            )
        },
        denominator=10**10,
        trials=results,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
