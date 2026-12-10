"""Audit the Collider trace at finite precision using only the public tap readings."""
from fractions import Fraction as Q
import json
from pathlib import Path

# The one-update cosine and its multiple angles, in increasing stride.
markers = [Q(1), Q(2, 3)]
for _ in range(2, 9):
    markers.append(2 * markers[1] * markers[-1] - markers[-2])

trials = json.loads(Path(__file__).with_name("readings.json").read_text())["trials"]
for trial in trials:
    for tap in trial["retained_readings_thirds"]:
        y = [Q(round(1000 * Q(value)), 1000) for value in tap]
        # A common true recurrence at stride m must satisfy both error bounds
        # when every signed sample was rounded to the nearest 0.001.
        possible = []
        for m, cosine in enumerate(markers[1:], start=1):
            bound = (2 + 2 * abs(cosine)) / 2000
            if all(abs(a + c - 2 * cosine * b) <= bound for a, b, c in zip(y, y[1:], y[2:])):
                possible.append(m)
        if trial["label"] in ("constant", "zero second sample"):
            assert possible == [trial["acquisition_control"]["intervals"][0]]
        elif trial["label"] == "blank":
            assert possible == list(range(1, 9))
        else:
            assert not possible
print("16 held local traces resolve the hidden cadence at 0.001 third-charge spacing. Blank and jitter controls pass.")
