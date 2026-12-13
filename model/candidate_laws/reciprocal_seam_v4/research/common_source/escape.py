"""An occupancy bound independent of the colours and the three source amplitudes."""

from .motion import route
from .price import pulse
from ..free_records.box import cli
from ..tie_code.study import source


def paths(layers, start):
    # Enumerate all occupancy branches of the disjoint matchings.
    # Keep both amplitudes. Do not actually copy the intermediate occupations.
    rows = [(set(range(start, start + 10)), ())]
    for n, layer in enumerate(layers, 1):
        for k in layer:
            old = rows
            rows = []
            for s, moves in old:
                rows.append((s, moves))
                if (k in s) != (k + 1 in s):
                    rows.append((s ^ {k, k + 1}, moves + ((n, k),)))
    return rows


def read(mounted=False):
    chart, _ = source(mounted)
    geometry = route(12, mounted)
    layers = geometry["layers"][:2]
    seen = set()
    outcomes = []
    for j in range(3):
        rows = paths(layers, j)
        for s, moves in rows:
            holes = tuple(sorted(set(range(12)) - s))
            assert holes not in seen
            seen.add(holes)
            assert (max(s) - min(s) > 9) == bool(moves)
            assert not moves or moves[0] == ((2, 9), (1, 0), (2, 1))[j]
            outcomes.append(
                dict(start=j, vacancies=list(holes), transfers=[list(a) for a in moves])
            )
        assert sum(not moves for _, moves in rows) == 1
    # Every first outgoing exchange starts at zero field on the exterior cut.
    rates = [pulse(0, label, 0)[0] for label in range(1, 6)]
    for label, rate in enumerate(rates, 1):
        assert abs(pulse(label, 0, 0)[0] - rate) < 1e-14
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        **geometry,
        outcomes=outcomes,
        transfer=rates,
        max_compact=1 - min(rates),
    )


if __name__ == "__main__":
    cli(read, __file__)
