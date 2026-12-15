"""One private signed field pulse, read together by H and I without a mirror."""

import json
from math import erf, erfc, sqrt
from pathlib import Path
from fractions import Fraction as Q

from . import fork_light as f

OUT = Path(__file__).with_suffix(".json")
H, I_HOME = 1549354375, 1549354418
MOUTHS = ((H, 8), (H, 2), (I_HOME, 8))


def readout(read):
    _, area, lap, _ = f.chart(read)
    # The first two faces are closed locally. U is their distinct neighbour at H.
    face, hexagon = (f.cells(read, (f.G, p)) for p in (3, 1))

    def aperture(a, p):
        b, active = read(a)[p]
        assert active and read(b)[f.OTHER[p]] == (a, True)

        def label(dart):
            return 0 if dart in face else 1 if dart in hexagon else 2

        i, j = label((a, p)), label((b, f.OTHER[p]))
        return [int(k == i) - int(k == j) for k in range(3)]

    ports = [aperture(a, p) for a, p in MOUTHS]
    assert f.TURN[2] == 8 and all(read(H)[p][1] for p in (0, 2, 8))
    assert ports == [[0, -1, 1], [1, 0, -1], [-1, 1, 0]]
    assert aperture(f.G, 3) == [1, -1, 0]
    assert aperture(f.P, 0) == [
        0,
        -1,
        1,
    ]  # A different third face, also not initially read.
    assert all(f.G not in (a, read(a)[p][0]) for a, p in MOUTHS)
    # P's third face Y must differ from U at H.
    y = f.cells(read, (f.P, 0))
    assert (H, 8) not in y and (read(H)[2][0], f.OTHER[2]) not in y

    def gains(src):
        # Neither launch changes U. Use F and hexagon columns only at step one.
        return [
            sum(Q(x * z, 3 * n) for x, z, n in zip(r[:2], src, area[:2], strict=True))
            for r in ports
        ]

    first = gains([1, -1])
    rival = gains([0, -1])
    h = first[0]
    inverse = first[1] / h
    # I's second tap from H's two pilot readings, with the local incidences.
    pred = -2 * h * (1 + inverse) + h**3 * (
        lap[0][0] * inverse**2 - 2 * lap[0][1] * inverse + lap[1][1]
    )
    assert f.taps(area, lap, (1, -1, 0, 0), (-1, 1, 0, 0)) == (first[2], pred)
    return dict(
        emitter=f.G,
        monitors=[dict(home=a, port=p, neighbour=read(a)[p][0]) for a, p in MOUTHS],
        signed_apertures_F_center_U=ports,
        first=first,
        inferred_F=1 / inverse,
        predicted_I_first=-sum(first[:2]),
        predicted_I_second=pred,
        predicted_I_ratio=pred / first[2],
        alternative_P_first=rival,
        through_bridge_first=gains([0, 0]),
    )


def report():
    archive = json.loads(f.OUT.read_text())
    assert archive["manifest_sha256"] == f.MANIFEST
    shots = 12
    return dict(
        scope="Registered field follow-up, supplied kicks and clock alignment",
        manifest_sha256=f.MANIFEST,
        run=archive["run"],
        seed=archive["seed"],
        **readout(f.cached(archive["ports"])),
        conditional_gaussian=dict(
            launches=shots,
            minimum_pulse_per_sigma_max=13,
            margin_sigmas=4,
            two_reader_word_error_bound=shots * erfc(4 / sqrt(2)),
            blind_guess_success=2.0 ** (-shots),
            independent_same_code_pass_bound=erf(1 / 8) ** shots,
        ),
        measured_noise=None,
        physical_light_velocity=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), default=str, indent=2, allow_nan=False))
