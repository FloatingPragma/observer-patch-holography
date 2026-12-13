"""Single-trial charge discrimination on every fixed subset of the signed ten."""

import numpy as np

from ..row_13 import steady_floor as f

s = f.s


def panel(x, q, subset):
    # Each electric layout retains the unresolved five colour alternatives.
    a = x.reshape(-1, 5, 4)
    effects = a.conj().transpose(0, 2, 1) @ a
    singular = np.linalg.svd(a, compute_uv=False)[:, -1]
    totals = np.arange(-6, 7)
    peak = 0
    overlap = np.zeros(len(subset))
    flat = effects.reshape(-1, 16)
    for j in totals:
        m = ((subset == j) @ flat).reshape(-1, 4, 4)
        rates = np.linalg.eigvalsh(m)
        peak = max(peak, rates[:, -1].max())
        overlap += rates[:, 0]

    def extrema(k):
        z = np.linalg.eigvalsh(((q == k).T @ flat).reshape(-1, 4, 4))
        return [z[:, 0].min(), z[:, -1].max()]

    ref = np.trace(effects, axis1=1, axis2=2).real / 4
    centred = (effects - ref[:, None, None] * np.eye(4)).reshape(-1, 16)
    norm = np.linalg.norm(centred / np.sqrt(ref[:, None]), ord=2)
    return dict(
        min_amplitude=singular.min(),
        common=np.sum(singular**2),
        max_subset=peak,
        common_subset=overlap.min(),
        upper=extrema(0),
        lower=extrema(-3),
        colour=extrema(1),
        signal_norm=norm,
    )


def read(mounted=False):
    w = f.s.p.e.m.sector(10)[0][0]
    q = np.asarray(s.p.e.m.Q)[w]
    masks = (np.arange(1, 512)[:, None] >> np.arange(10)) % 2
    subset = masks @ q.T
    rows = []
    for x in f.four():
        row = panel(x, q, subset)
        rows.append(
            {
                k: np.rint(np.asarray(v) * s.UNIT).astype(int).tolist()
                for k, v in row.items()
            }
        )
    return dict(**s.wiring(mounted), unit=s.UNIT, stops=rows)


verify = s.replay("stops")


if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
