"""Read the original (g,e,f) apparatus at the output of the actual flight guide."""
import math
from pathlib import Path

import numpy as np

from ....clock_readout import run_cli
from ....row_02.acquisition import histogram
from ....row_30.native_record.routing import evolve, route
from ..__main__ import flight_coin
from ..source import source_and_split


SHOTS = 2**24
OUTCOMES = ("moving g", "moving e", "moving f", "parked", "divider refusal",
            "wire timeout", "gather refusal", "no emission")


def plate(guide, setting, preparation, stop):
    emission, split, _ = source_and_split(preparation)
    moving, parked = np.diag(split).real
    coin, _, _ = flight_coin(setting)
    field = np.zeros((len(guide["cells"]), 2), complex)
    field[0] = 1 / math.sqrt(2)
    wire = math.exp(guide["primitives"] * math.log1p(-2**-20)) if stop else 1.
    if stop:
        field = evolve(field, coin, guide)
    pe = np.sum(abs(field[:, 0] + field[:, 1])**2) / 2
    pf = np.sum(abs(field[:, 0] - field[:, 1])**2) / 2
    result = [0., wire*moving*pe, wire*moving*pf, wire*parked,
              .75*moving*stop, (1-wire)*(parked + .25*moving),
              wire*.25*.75*moving*stop, 1-emission]
    if abs(sum(result) - 1) > 1e-12:
        raise ValueError("Incomplete original-start energy outcomes")
    return result


def run():
    labs = []
    for seed in (923517, 923529):
        rng = np.random.default_rng(seed)
        settings = [(i, s, "hot") for i in range(3) for s in (0., math.sqrt(2))]
        settings += [(0, math.sqrt(2), p) for p in ("cold", "separate_delivery")]
        banks = []
        for level, setting, preparation in settings:
            guide = route(level)
            for stop in (0, 1):
                probs = plate(guide, setting, preparation, stop)
                counts = histogram(rng, probs, SHOTS)["draws"]
                arrivals = sum(counts[:3])
                mean = (counts[1] + 2*counts[2])/arrivals if arrivals else None
                # Conditional on arrivals the e/f sample is binomial. The two labs have 32 plates together.
                error = math.sqrt(math.log(2*32/.01)/(2*arrivals)) if arrivals else None
                exact = (probs[1] + 2*probs[2])/sum(probs[:3]) if sum(probs[:3]) > 1e-14 else None
                if mean is not None and abs(mean - exact) > error:
                    raise ArithmeticError("Terminal energy counters exceed their simultaneous bound")
                banks.append({"cells":guide["board"].cells, "setting":setting, "source":preparation,
                              "stop":stop, "probabilities":probs, "counts":counts,
                              "arrived":arrivals, "mean_rungs":mean, "exact_mean_rungs":exact,
                              "radius_99_rungs":error})
        labs.append({"seed":seed, "banks":banks})
    return {"schema":"oph.mv.emission_terminal_energy.v1", "outcomes":OUTCOMES,
            "shots_per_bank":SHOTS, "labs":labs}


if __name__ == "__main__":
    run_cli(Path(__file__), run)

