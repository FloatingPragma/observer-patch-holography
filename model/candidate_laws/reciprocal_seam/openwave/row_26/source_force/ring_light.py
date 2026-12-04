"""Optical marks between the material ring and its adjacent source-facing hexagon."""

from itertools import product

import numpy as np

from ..instrumented_survey import autonomous, two_clocks
from ..rim_capacity.acquire import mounted_rows, enrolled_graph, require
from ...row_29.finite_pulse import edge, sides


def read(archive, ring, current_law):
    trial, _ = two_clocks.acquire_source(archive)
    wing = trial["faces"][1]
    ring = list(ring)
    # In the face orientation the shared edge has opposite signs.
    shared = set(sides(wing)) & {(b, a) for a, b in sides(ring)}
    if not shared:
        ring.reverse()
    require(
        len(set(sides(wing)) & {(b, a) for a, b in sides(ring)}) == 1,
        "Unmatched physical rims",
    )
    installs = [
        (1597173345, 1597170322, edge(1597173345, 1597173347)),
        (1597173359, 1597173356, edge(1597173359, 1597173357)),
    ]
    faces = [ring, wing]
    edges = sorted(
        set(trial["edges"])
        | {edge(a, b) for a, b in sides(ring)}
        | {edge(a, b) for a, b, _ in installs}
    )
    samples = []
    for radius in (3000, 7904):
        run = archive / f"level202-r{radius}" / "material"
        row = mounted_rows(archive, radius)
        peers = enrolled_graph(row)
        for f in faces:
            for a, b in sides(f):
                require(
                    b in peers(a).values() and a in peers(b).values(),
                    "Unenrolled optical face",
                )
            turns = [
                (row(b)[0].index(c) - row(b)[0].index(a)) % 3
                for a, b, c in zip(f, f[1:] + f[:1], f[2:] + f[:2], strict=True)
            ]
            require(
                len(set(turns)) == 1 and turns[0] != 0,
                "Circuit is not an oriented physical face",
            )
        for (a, b, tap), f in zip(installs, faces, strict=True):
            require(
                a in f and b not in f and b in peers(a).values() and a in tap,
                "Missing optical installation",
            )
        keys = np.memmap(run / "keys.u64", dtype="<u8", mode="r")
        flux = np.memmap(
            run / "electric.i8", dtype="i1", mode="r", shape=(len(keys), 8)
        )

        def signed(a, b):
            i = int(np.searchsorted(keys, a))
            require(keys[i] == a and b in peers(a).values(), "Missing field owner")
            return int(flux[i, row(a)[0].index(b)])

        data = [signed(a, b) for a, b in edges]
        require(
            all(
                v != -128 and v == -signed(b, a)
                for v, (a, b) in zip(data, edges, strict=True)
            ),
            "Unequal reciprocal taps",
        )
        samples.append(data)
    require(samples[0] == samples[1], "Nested field samples differ")
    config = trial | dict(
        faces=faces, edges=edges, installations=installs, archived_field=samples[0]
    )
    flights, digest, loops = two_clocks.signal(config)
    require(
        all(all(v % 3 == 0 for v in key) for key in current_law),
        "Off-grid facing current",
    )
    cases = [tuple(v // 3 for v in key) for key in sorted(current_law)]
    modes = []
    for emitter, sign, trigger in product((0, 1), (1, -1), (3, 4)):
        outcomes = [
            autonomous.read(config, case, emitter, sign, trigger) for case in cases
        ]
        require(
            all(row == outcomes[0] for row in outcomes),
            "Optical timing changed with the source branch",
        )
        modes.append(
            dict(
                sender=installs[emitter][0],
                receiver=installs[1 - emitter][0],
                eigenvalue=5 if sign == 1 else 7,
                trigger=trigger,
                **outcomes[0],
            )
        )
    return dict(
        faces=faces,
        stations=[v[0] for v in installs],
        source_current_branches=cases,
        trials=len(modes) * len(cases),
        modes=modes,
        native=flights,
        protected_launch_checks=loops,
        native_raw_trace_sha256=digest,
        reciprocal_frequency_ratio="1",
    )
