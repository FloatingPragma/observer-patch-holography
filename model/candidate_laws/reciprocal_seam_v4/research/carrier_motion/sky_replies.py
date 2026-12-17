"""Compare a first active colour reply and an independently gated current.

No light or common clock assumption enters the colour experiment. Only the
specific identification of its first return with a light echo is tested.
"""

import json
from itertools import permutations
from math import acosh, sqrt

from ..observer_clock import echo
from . import inside_sky, meetings, one_colour
from .registration import digest


def run():
    archive, rec = meetings.read()
    fork = rec["fork"]
    edges = [tuple(e) for e in fork["edges"]]
    layers = [[edges[k] for k in row] for row in fork["layers"]]
    raw = inside_sky.read()
    frame, _ = one_colour.geometry(archive)
    ruler = frame * one_colour.SCALE / 2
    ranges = []
    for group in raw["receivers"]:
        q, _, d = inside_sky.tables(raw, group["tapes"][-1]["trace"])
        ranges.append(2 * q[:, None] * d)
    names = "ABCDEFG"
    rows = {}
    for sender, target in permutations(range(7), 2):
        first = echo.echo(layers, sender, target)
        assert first == echo.predict(edges, layers, sender, target)
        arrival, reply, power = first
        delay = echo.echo(layers, sender, target, delay=1)
        assert delay == [arrival, reply + len(layers), power]
        assert echo.echo(layers, sender, target, silent=True) is None
        # One common sender and two alternative targets use identical
        # release, local clock, equal-charge reference and receiver rule.
        x, y = ruler[[sender, target]]
        p, r = (sqrt(1 - z @ z) for z in (x, y))
        expected = 2 * p * acosh((1 - x @ y) / (p * r))
        predicted = [float(a[sender, target]) for a in ranges]
        assert max(abs(t - expected) for t in predicted) < 1e-8
        rows[names[sender] + names[target]] = {
            "arrival": arrival,
            "first_reply": reply,
            "probability_denominator": 2**power,
            "held_one_period": delay[1],
            "surface_round_trips": predicted,
        }
    return {
        "manifest_sha256": archive["manifest_sha256"],
        "sightings_sha256": digest(meetings.RECEIPT),
        "pulse_sha256": inside_sky.PIN,
        "sweep": len(layers),
        "trials": rows,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
