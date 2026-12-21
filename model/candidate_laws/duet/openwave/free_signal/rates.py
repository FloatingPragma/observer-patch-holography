"""First funded probe approval before any ordinary reserve transfer."""

from math import exp, prod

import numpy as np

from model.candidate_laws.duet import candidate as law

from . import start


def chances():
    # Ready/wait probabilities before contact are diagonal. Fix just the
    # sector for these probabilities and sum over all replies to the marker.
    # Never use this mixture to compute the final interference.
    sim = start.calibrated(1, 1)
    pairs = sim.mesh.pair.tolist()
    stop = [(i, j) for i, j in pairs if {6, 15}.intersection((i, j))]
    assert len(stop) == 5 and (6, 15) in stop
    assert np.all(sim.reserve2[[6, 15]] == 7)

    def visit(sector, h, level, probability):
        p = [
            exp(-law.BETA * (3 + n / 2 - (law.GAMMA if i != 15 or sector else 0)))
            for i, n in enumerate(h)
        ]
        face = sim.face_homes[start.FACES[level]] if level < 2 else []
        release = 25 * prod(p[i] for i in face) if len(face) else 0
        stop_rate = 26 * sum(p[i] * p[j] for i, j in stop)
        pay = 2 * sum(p[i] * p[j] for i, j in pairs for a in (i, j) if h[a] > 0)
        scale = probability / (release + stop_rate + pay)
        result[level] += scale * 26 * p[6] * p[15]
        for i in face:
            changed = h.copy()
            changed[i] += 2
            visit(sector, changed, level + 1, scale * release / 5)

    result = np.zeros(3)
    for sector in (0, 1):
        visit(sector, sim.reserve2 - 6, 0, 0.5)
    return result.tolist()


def compare(lottery):
    n = lottery["shots"]
    result = []
    for level, probability in enumerate(chances()):
        measured = lottery["comparisons"][f"clean_{level}"]["count"]
        sd = (n * probability * (1 - probability)) ** 0.5
        z = (measured - n * probability) / sd
        assert abs(z) < 5
        result.append(
            dict(
                level=level,
                probability=probability,
                expected=n * probability,
                observed=measured,
                z=z,
            )
        )
    return result


if __name__ == "__main__":
    from . import lottery

    print(compare(lottery.verify()))
