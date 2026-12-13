"""Cover every raw complete sweep with the same fixed narrow detector."""

from math import sqrt
from mpmath import iv

from ...research.free_records.box import cli
from ..local_energy.binding import apparatus
from . import speed, trio


def read(mounted=False):
    chart = apparatus(mounted)
    taper, modes = trio.prepare()
    bounds = speed.project(taper, modes, window=True)
    targets = {}
    table = []
    for m, b in enumerate(bounds):
        offset = 2 * round(m / sqrt(10))
        if offset not in targets:
            targets[offset] = speed.translated(chart["priority"], taper, modes, offset)[
                2
            ]
        close = targets[offset]
        # Allow 1e-6 absolute error in each computed template probability.
        p = 1 - (iv.sqrt(1 - iv.mpf(close) + iv.mpf("0.000001")) + b) ** 2
        floor = int(float(p.a) * 10**6) - 1
        assert p > iv.mpf(floor) / 10**6
        table.append(
            dict(
                count=m * len(chart["layers"]),
                shift=offset,
                template_close=close,
                distance_bound=b,
                lower_ppm=floor,
            )
        )
    return dict(
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        source_sha256=trio.read()["source_sha256"],
        worst=min(table, key=lambda row: row["lower_ppm"]),
        stops=table,
    )


if __name__ == "__main__":
    cli(read, __file__)
