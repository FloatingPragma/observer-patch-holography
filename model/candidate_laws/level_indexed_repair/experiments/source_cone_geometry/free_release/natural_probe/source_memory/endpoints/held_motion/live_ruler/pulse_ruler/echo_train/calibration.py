"""Calibrate two receipt clocks from acknowledged exchanges in a common preparation."""

from dataclasses import dataclass
from fractions import Fraction


@dataclass(frozen=True)
class RadarCalibration:
    mirror_ticks_per_caller_tick: Fraction
    mirror_origin: Fraction
    prompt_round_trip: Fraction

    def caller_date(self, mirror_date):
        return (mirror_date - self.mirror_origin) / self.mirror_ticks_per_caller_tick

    def radar_distance(self, speed_per_caller_tick=1):
        return speed_per_caller_tick * self.prompt_round_trip / 2


def calibrate(ack, heard, hold):
    """The first two command/ack intervals train the map; the rest must transfer.

    ack and heard date the same chain of replies and mirror detections on
    the caller's and mirror's local clocks. The previous acknowledgement
    commands the next query. hold is the extra measured mirror delay, in
    complete local pilot periods, beyond its ordinary prompt turn.
    """
    if len(ack) != len(heard) or len(ack) != len(hold) or len(ack) < 3:
        raise ValueError(
            "Need at least three matched acknowledgements and mirror readings"
        )
    if any(h < 0 for h in hold):
        raise ValueError("A held wait must be nonnegative")
    spans = [y - x for x, y in zip(ack, ack[1:])]
    if any(d <= 0 for d in spans) or any(y <= x for x, y in zip(heard, heard[1:])):
        raise ValueError("Clock readings must increase strictly")
    mid = [Fraction(x + y, 2) for x, y in zip(ack, ack[1:])]
    corrected = [b + Fraction(w, 2) for b, w in zip(heard[1:], hold[1:])]
    gain = (corrected[1] - corrected[0]) / (mid[1] - mid[0])
    if gain <= 0:
        raise ValueError("The two training exchanges give a nonpositive clock rate")
    offset = corrected[0] - gain * mid[0]
    prompt = spans[0] - hold[1] / gain
    if prompt <= 0 or any(y != gain * x + offset for x, y in zip(mid, corrected)):
        raise ValueError("A stationary clock transfer does not fit these readings")
    if any(d - w / gain != prompt for d, w in zip(spans, hold[1:])):
        raise ValueError("A stationary prompt range does not fit these readings")
    return RadarCalibration(gain, offset, prompt)
