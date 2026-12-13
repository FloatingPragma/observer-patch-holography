"""Independent, unreduced regional readings with no outer parity selection."""

import numpy as np

from ...dynamics import RATE
from ..contact_price import release
from ..free_records.box import cli
from ..tie_code.study import source
from .motion import ARMS


def read(mounted=False):
    chart, _ = source(mounted)
    holders, _, layers = release.paths(mounted)
    w, st, codes, f, t, _ = release.setup()
    v = t[:3].T * [-1, 1, -1]
    q = np.column_stack((f[:, 2], np.diff(f[:, [2, 5, 8]], axis=1))) / 3
    records = []
    for count, layer in enumerate([[], *layers[:2]]):
        if layer:
            v = v * np.exp(-1j * (f**2).sum(axis=1) / 108)[:, None]
            for k in layer:
                a, b, s = release.block(k, RATE, w, st, codes, f)
                v = a * v + (b * v)[s]
        # No partner exchange has reached the compensator on this apparatus.
        assert np.count_nonzero(v[w[:, -1] != 4]) == 0
        values = {label: abs(v @ x) ** 2 @ q for label, x in ARMS.items()}
        left, right = values["left"], values["right"]
        values["equal_end_mixture"] = (left + right) / 2
        values["three_route_mixture"] = (left + right + values["middle"]) / 3
        values["copied_left"] = (abs(v[:, 1:]) ** 2).mean(axis=1) @ q
        # For a classical left fraction z, interpolate right + z*(left-right).
        limits = [-right[i] / (left[i] - right[i]) for i in (0, 2)]
        assert 0 < limits[0] < 0.5 < limits[1] < 1 and min(left[1], right[1]) > 0
        records.append(
            dict(
                count=count,
                charges={k: a.tolist() for k, a in values.items()},
                left_fraction_open_interval=list(map(float, limits)),
            )
        )
    return dict(
        manifest_sha256=chart["manifest_sha256"], holders=holders, readings=records
    )


if __name__ == "__main__":
    cli(read, __file__)
