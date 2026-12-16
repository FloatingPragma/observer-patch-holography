"""Return pulses from the four branch parents. Compare each receiver to itself."""

from fractions import Fraction
import json
from math import sqrt
from pathlib import Path

HERE = Path(__file__).parent
OUT = HERE / "rail_order.json"
# Settled A,J,D,L charges in thirds, in the order of each outward link.
PREPARATIONS = {"AJ": (0, 1), "DL": (-3, 1)}


def response():
    survey = json.loads((HERE / "eleven_faces.json").read_text())
    guide = json.loads((HERE / "rail_match.json").read_text())
    assert survey["rail_sha256"] == guide["rail_sha256"]
    rows = {i: row[:3] for i, *row in guide["local_rows"]}
    areas = survey["areas"]

    def dart(a, b):
        i, j = survey["homes"][a], survey["homes"][b]
        return survey["faces"][a][rows[i].index(j)]

    def link(ab):
        a, b = ab
        plus, minus = dart(a, b), dart(b, a)
        assert plus != minus
        return {plus: 1, minus: -1}

    # Both sides of each of the four contacts are in the measured block.
    scores = {}
    for sender, (q0, q1) in PREPARATIONS.items():
        for receiver in ("EF", "BK"):
            scores[sender, receiver] = [
                -(q1 - q0)
                * sum(
                    x * y * u[i][j] / sqrt(areas[i] * areas[j])
                    for i, x in link(receiver).items()
                    for j, y in link(sender).items()
                )
                / 9
                for u in survey["first_four"][:3]
            ]
    return survey, scores


def report():
    survey, scores = response()

    def rational(value):
        v = Fraction(value).limit_denominator(1458)
        assert abs(v - value) < 1e-12
        return str(v)

    return dict(
        release=survey["release"],
        manifest=survey["runs"]["level202-r3000"],
        rail=survey["rail_sha256"],
        contacts={s: survey["homes"][s] for s in "AJDLEFBK"},
        launch=PREPARATIONS,
        post_booking={
            f"{a}-{b}": [rational(v) for v in pair] for (a, b), pair in scores.items()
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
