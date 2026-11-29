"""Two incoming material-referenced trains, live radar, and own-record reunions in two labs."""

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser.__main__ import overlap_records
from ...clock_readout import angle_read, run_cli
from ...row_02.acquisition import histogram
from ..radar_frames import clocks, rail
from . import custody, radar, trains


def emitters(path, s, rng):
    result = []
    for port in (path[0], path[-1]):
        label = port % 12
        edge = next(e if e[0] == label else e[::-1] for e in law.LABELLING if label in e)
        distributions = clocks.meter(edge, s, True)
        raw = {name: histogram(rng, p, custody.SHOTS) for name, p in distributions.items()}
        cadence = []
        for _ in range(trains.FIRST, trains.LAST + 1):
            at = {name: histogram(rng, p, custody.SHOTS) for name, p in distributions.items()}
            band = angle_read(at, custody.MEANS)
            cadence.append(
                {"XY": [at[k]["draws"] for k in ("X", "Y")], "positive_completed_turn": band[0] > 0}
            )
        result.append(
            {
                "absolute_port": port,
                "internal_seam": edge,
                "ramsey": raw,
                "cadence": cadence,
                "radians_per_emitted_serial_99": angle_read(raw, custody.MEANS),
            }
        )
    if not clocks.intersects(*(r["radians_per_emitted_serial_99"] for r in result)):
        raise ArithmeticError("source repetition standards disagree")
    return result


def run():
    """Generate the two material-referenced wave trains and compare real local clock readings and tags."""
    path = rail.geodesic()
    labs = []
    summary = []
    for seed in trains.SEEDS:
        rng = np.random.default_rng(seed)
        booking = overlap_records(law.SECTORS[0] / 3, law.SECTORS[1] / 3, rng, 2**22)
        contrast = np.sqrt(booking["phi_estimate"])
        clocks = emitters(path, contrast, rng)
        taps, log = trains.receive(
            radar.stops(), rng, [[x["positive_completed_turn"] for x in row["cadence"]] for row in clocks]
        )
        raw, analyses = radar.acquire(taps, rng)
        journey = custody.acquire(taps, contrast, analyses["geometric"]["home_optical_velocity"], rng)
        _, ok, _ = trains.transmitted(np.arange(trains.N), np.ones(trains.N, bool), rng, cut=True)
        if ok.any():
            raise ArithmeticError("blocked train returned an ordinal")
        seen = [v["all_requested_charts"] for v in raw["held"]]
        labs.append(
            {
                "seed": seed,
                "contrast_booking": booking,
                "emitter_readings": clocks,
                "train_records": log,
                "blocked_train_accepted": int(ok.sum()),
                "raw_radar": raw,
                **journey,
            }
        )
        summary.append(
            {
                "seed": seed,
                "radar": analyses,
                "minimum_shared_event_returns": min(seen),
                "unconditional_starts_per_event": trains.N,
                "reunions": {k: v["local_latch"] for k, v in journey["reunions"].items()},
                "ramsey_difference": {k: v["mismatch_99"] for k, v in journey["phase_response"].items()},
            }
        )
    return {
        "schema": "mv.openwave.21.pulse_clock.v1",
        "native_route": path,
        "word_bits": trains.WIDTH,
        "attempts_per_rail_per_bit": trains.BANK,
        "labs": labs,
        "summary": summary,
    }


if __name__ == "__main__":
    run_cli(__file__, run)
