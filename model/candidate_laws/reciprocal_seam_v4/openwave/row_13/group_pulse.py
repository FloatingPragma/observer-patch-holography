"""Phase response of the three ordered groups with no first tag recorded."""

from hashlib import sha256
from pathlib import Path

import numpy as np

from . import recorded_groups as r
from .spare_rank import rates

s = r.s


def bank(g, tags, a, v, off):
    # The 13 components here sum in amplitude. Only their measured control
    # keeps a record. Add the part with U or L at the last holder.
    w = g.data[0]
    weak = np.repeat(w[:, 9] != 1, 5)
    x = np.column_stack([r.first(v, tags, a), v * weak[:, None]])
    for k in range(4):
        x = g.layer(s.LAYERS[(off + k) % 4]) @ x
    out = np.einsum("i,jkirc->jkrc", a, x.reshape(-1, 5, 14, 4)[tags])
    # Indices: final tag, unresolved layout, component, initial column.
    parts = out[:, :, :13]
    base = parts.sum(2)
    left = out[:, :, 13]
    success = parts[:, :, :6]
    charges = success + parts[:, :, 6:12]

    def matched(y):
        return np.stack([y[j, :, j] for j in range(6)])

    keep = matched(success)

    def local(z):
        return r.gram(base + (z - 1) * left)

    def hit(z):
        y = base[:, :, None, :] + (z - 1) * charges
        same = r.gram(matched(y))
        return same / 6, (r.gram(y) - same) / 6

    rows = {}
    for z, key in [(1j, "plus"), (-1j, "minus")]:
        rows[key] = dict(
            zip(
                ("local", "same", "other"), map(rates, (local(z), *hit(z))), strict=True
            )
        )
    local_blank = r.gram(left) + r.gram(base - left)
    # For a full first record all 13 contributions add separately,
    # over the six randomly chosen target settings.
    tag_blank = r.gram(parts) / 6
    return dict(
        **rows,
        weak_mark=rates(local_blank),
        full_mark=rates(tag_blank),
        no_pulse=rates(r.gram(base) / 6),
        flip=rates(r.gram(base - 2 * keep) / 6),
        repeat=rates(r.gram(keep) / 6),
    )


def read(mounted=False):
    g = s.Guide()
    tags, a = r.apparatus(g)
    panels = [bank(g, tags, a, v, j) for j, v in enumerate(r.f.four())]
    return dict(
        **s.wiring(mounted),
        unit=s.UNIT,
        record_sha256=sha256(
            Path(r.__file__).with_suffix(".json").read_bytes()
        ).hexdigest(),
        offsets=panels,
    )


verify = s.replay("offsets")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
