"""Make the common-rate prediction before opening the changed field window."""

from dataclasses import asdict

from ...timing.reader import overlap, ratio
from ..settling.phase import SHORT_RADIUS, counts
from .apparatus import checked, envelopes, prepare, rates
from .law import MATCHED, ORIGINAL, SQUARE, faces
from .motion import (
    appointment, compare, forecast, observed, possible_reports, retime, trial_count,
)
from .reader import ONE, POWER, change, compare_fields, matrix


def gap(a, b):
    return max(0., a.low-b.high, b.low-a.high)


def predict(face, early_hands, later_hands, early_field, ticks, n):
    rates_read = change(face, early_hands, later_hands)
    main = rates_read["by_slot"][6]
    factor = main["mean"]
    # No source touches home 0 or a neighbour. Its hand gives the change
    # of the reference tick length alone, even for the adjacent intervention.
    host = main["local"][0]
    for j in (0, 8):
        other = rates_read["by_slot"][j]
        for a, b in zip(main["local"], other["local"], strict=True):
            overlap(a, b)
    base = matrix(early_field)
    joint = forecast(base.scaled(factor), ticks, n)
    stationary = forecast(base.scaled(host), ticks, n)
    return {"factor": factor, "host": host, "relative": ratio(factor, host),
            "instruments": rates_read, "prediction": joint, "control": stationary,
            "separation": compare(joint, stationary)}


def verify(face, old, new, ticks, n, convert):
    before = convert(old.field)
    prediction = predict(face, convert(old.matter), convert(new.matter), before, ticks, n)
    # A second reader just retimes two old detector scores. It never uses
    # the loop matrix, either site's gear, or any of the later scores.
    repeat = {}
    for key in ("factor", "host"):
        rate = prediction[key]
        at = appointment(rate, ticks)
        readings = possible_reports(old.block, at, n)
        repeat[key] = {"earlier_ticks": at, "earlier_scores": readings,
                       "forecast": retime(readings, rate, ticks, n)}
    # Only now open the later 13-dimensional field block.
    after = convert(new.field)
    result = compare_fields(prediction["factor"], before, after)
    result["dispersion"] = gap(ratio(after[0, 1], before[0, 1]), result["electric_ratio"])
    late = observed(new.block, ticks, n)
    repeat["later"] = possible_reports(new.block, ticks, n)
    for key in ("factor", "host"):
        row = repeat[key]
        row["missed_by"] = compare(row["forecast"], repeat["later"])
    result["retimed"] = repeat
    result.update(scores=late, missed_by=compare(prediction["prediction"], late),
                  control_missed_by=compare(prediction["control"], late))
    return dict(prediction, withheld=result)


def comparison(net, final, repair, kernel, *, length=5, winding=5,
               remote=False, drift=True, settled=False, verbose=False):
    face, near, far = faces(net, length)
    source = far if remote else near
    old = prepare(net, final, repair, kernel, face, source, 0, rates(length), settled=settled)
    new = prepare(net, final, repair, kernel, face, source, winding, rates(length, drift),
                  settled=settled)
    n = len(final)
    ticks = 4096 if abs(final[0].counter) == 3 else 32768
    records = sum(map(len, (old.matter, old.field, new.matter, new.field)))
    pulses = 2*(POWER+1)*records
    release = 10*records
    subdivisions = 3000*n
    locked = verify(face, old, new, ticks, n, envelopes)
    direct = verify(face, old, new, ticks, n,
                    lambda p: envelopes(p, subdivisions=subdivisions))
    ideal = verify(face, old, new, ticks, n, checked)
    if kernel == MATCHED:
        for report in (locked, direct, ideal):
            held = report["withheld"]
            if (held["largest_excess"] > 0 or held["missed_by"] > 0
                    or held["retimed"]["factor"]["missed_by"] > 0):
                raise ArithmeticError("The calibrated matter forecast missed a field reading")
            overlap(report["factor"], held["linear_ratio"])
            if remote:
                overlap(report["relative"], ONE)
    result = {"face": face, "source": source, "winding": winding, "kernel": asdict(kernel),
              "settled": settled, "ticks": ticks, "phase_means": pulses,
              "phase_shots": counts(pulses, risk=.005),
              "short_means": release, "subdivisions": subdivisions,
              "short_shots": counts(release, error=SHORT_RADIUS, risk=.005),
              "late_shots_per_axis": trial_count(), "locked": locked, "unfiltered": direct}
    if verbose:
        def table(trial):
            return {"hands": list(trial.matter.items()), "loop": list(trial.field.items()),
                    "tick": trial.tick}
        result.update(early=table(old), late=table(new), ideal=ideal)
    return result


def survey(net, final, repair, *, verbose=False):
    if not repair.coupling:
        return {"resolved": False, "reason": "No reciprocal clock response"}
    return {name: comparison(net, final, repair, k, length=size, remote=far,
                             settled=settled, verbose=verbose)
            for name, k, size, far, settled in (("original", ORIGINAL, 5, False, True),
                                                ("square", SQUARE, 5, False, True),
                                                ("matched", MATCHED, 5, False, True),
                                                ("remote", MATCHED, 5, True, True),
                                                ("hexagon", MATCHED, 6, False, True),
                                                ("balanced", MATCHED, 5, False, False))}
