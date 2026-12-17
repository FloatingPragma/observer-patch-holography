"""Generate simulated observer records. The inverse never sees the answers or the seeds."""

import json

import numpy as np

from . import charge as c
from . import ordinary as a
from . import replay
from . import spectrum as s

EXTRA = 2**25
TRIALS = 2**52
SIGNAL_UNIT = 10**7


def totals(rng, means):
    """One yes count per quadrature. Rounding is on the signed signal before dividing by 55."""
    both = np.stack((means.real, means.imag), axis=-1)
    prob = .5 + np.rint(both*SIGNAL_UNIT)/(55*SIGNAL_UNIT)
    return rng.binomial(TRIALS, prob).tolist()


def experiment():
    rng = np.random.default_rng(9071401)
    recordings = []
    for offset, unknown in enumerate(a.draws()):
        means = s.response(offset, *s.simulator(offset), [0, EXTRA, *unknown])
        # Randomize the reference delay independently of the physical stop.
        # All eight ideal quadratures vanish to much better than the rounding unit.
        assert max(abs(s.window(np.array(s.REFERENCES[offset])))) < 1e-50
        first = a.questions(offset, a.WATCH, a.fresh)[unknown]
        last = a.questions(offset, a.HELD, a.fresh)[unknown]
        recordings.append(dict(offset=offset,
                               reference=totals(rng, means[:2]),
                               tagged=totals(rng, means[2:]),
                               scrambled=totals(rng, np.zeros(4, complex)),
                               ordinary=a.simulate(rng, a.WATCH_N, first),
                               later=a.simulate(rng, a.HELD_N, last),
                               answers=unknown))
    return dict(**c.registration(), version=replay.VERSION, spectral_n=TRIALS,
                watch_n=a.WATCH_N, held_n=a.HELD_N, runs=recordings)


def save(name, value):
    (replay.HERE / name).write_text(json.dumps(value, separators=(",", ":"))+"\n",
                                    encoding="utf-8", newline="\n")


if __name__ == "__main__":
    save("counts.json", experiment())
