"""A local three-channel bearing and a single-clock round trip on the Level 3 chart."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from ..joint_field import sphere_input

OUT = Path(__file__).with_suffix(".json")
PORTS = (126, 127, 128)
RELAY = 40
WEIGHTS = (F(1), F(1, 2), F(0))
SENDS = {"single": (0, 1, 0), "cancel": (0, 1, -2)}


def impulse(chart, w, drive, relay=RELAY):
    """p response at the reflector. By reciprocity the reverse impulse has the same taps."""
    field = {}
    for a, i in zip(drive, PORTS, strict=True):
        for k, sign in chart.curl[i].items():
            field[k] = field.get(k, 0) + a * sign
    flux = {}
    taps = []
    for _ in range(3):
        for i, sides in enumerate(chart.curl):
            correction = sum(
                sign * field[k] * (w if k == 123 else 1)
                for k, sign in sides.items()
                if k in field
            )
            if correction:
                flux[i] = flux.get(i, 0) - correction * F(1, 3)
        taps.append(flux.get(relay, F(0)))
        for i, p in flux.items():
            for k, sign in chart.curl[i].items():
                field[k] = field.get(k, 0) + p * sign / (3 * chart.areas[i])
    return taps


def read():
    chart, link, _, source = sphere_input.build(False)
    assert link == (84, 87) and 123 in chart.curl[RELAY]
    seams = [i for i, ends in enumerate(chart.seams) if 346 in ends]
    axes = [[chart.curl[i].get(k, 0) for i in PORTS] for k in seams]
    assert len(seams) == 3 and all(sum(x) == 0 for x in axes)
    assert all(chart.areas[i] == 1 for i in PORTS)
    calibration = {}
    for i in (39, 41):
        assert any(84 in chart.seams[k] for k in chart.curl[i])
        row = [impulse(chart, 1, [int(j == pos) for j in PORTS], i)[0] for pos in PORTS]
        calibration[str(i)] = [str(x * row[1]) for x in row]
    notes = {}
    for w in WEIGHTS:
        g = [impulse(chart, w, [int(i == j) for i in PORTS]) for j in PORTS]
        assert all(x[0] == 0 for x in g)
        assert [27 * x[1] for x in g] == [0, 1 + w, w]
        feedback = -sum(
            sign**2 * (w if k == 123 else 1) for k, sign in chart.curl[RELAY].items()
        ) / F(3)
        settings = {}
        for name, drive in SENDS.items():
            _, a, b = impulse(chart, w, drive)
            # The relay itself first hears its own reply after one count.
            four = [a * v for _, v, _ in g]
            five = [(b + feedback * a) * v + a * u for _, v, u in g]
            settings[name] = [[str(x) for x in row] for row in (four, five)]
        notes[str(w)] = dict(
            self_return=str(feedback),
            legs=[[str(x) for x in row] for row in g],
            echo=settings,
        )
    paired = Path(__file__).parents[1] / "row_26/flux_pair.json"
    raw = paired.read_bytes()
    assert json.loads(raw)["manifest_sha256"] == source["manifest_sha256"]
    return dict(
        source=source,
        flux_pair_sha256=sha256(raw).hexdigest(),
        faces=PORTS,
        local_seams=[chart.seams[i] for i in seams],
        incidence=axes,
        two_count_calibration=calibration,
        sends=SENDS,
        echo_counts=[4, 5],
        by_weight=notes,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
