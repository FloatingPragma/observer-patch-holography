"""Binary exchange hands on the sending and returning events of each mark."""

import numpy as np

from ..charged_wave_ranging import clock_reader as hands
from .routes import HANDS, require

MAX_BANKS = 16384
SEED = 8461713


class Clocks:
    def __init__(self):
        self.rng = np.random.default_rng(SEED)
        self.banks = 0

    def read(self, start, end, rate=1.0):
        counts = hands.hand_counts(
            start, end, rate, self.rng.uniform(-3, 3), hands.CHECKPOINTS, self.rng
        )
        self.banks += 2 * hands.CHECKPOINTS
        require(self.banks <= MAX_BANKS, "Clock coverage exhausted")
        bounds = hands.elapsed(counts, MAX_BANKS)
        require(
            bounds[0] <= rate * (end - start) <= bounds[1],
            "Hand did not cover its exposure",
        )
        return counts | dict(radians=hands.outward(bounds))

    def echo(self, a, b, events, home=1.0, away=1.0):
        return dict(
            station=HANDS[a],
            other=HANDS[b],
            round_trip=self.read(0, events["home_checked"], home),
            turn=self.read(events["call_checked"], events["sent"], away),
        )


def two_waits(cases, rate):
    inference = hands.compare(cases, MAX_BANKS)
    lo, hi = inference["A_phase_per_B_phase"]
    require(lo <= 1 / rate <= hi, "Missed reciprocal exposure")
    a, b = inference["forecast_forward_A_phase"]
    c, d = inference["held_forward_A_phase"]
    require(a <= d and c <= b, "Wrong held wait")
    for trial in inference["reverse_trials"].values():
        a, b = trial["held_minus_forecast_B_phase"]
        require(a <= 0 <= b, "Wrong reverse echo")
    return inference
