"""Source energy comparisons from reciprocal local ratios, in units of one flux step."""

from dataclasses import dataclass

from ....conversion import reciprocal, times
from ....reader import Band
from ..timing.reader import overlap, ratio


ONE = Band(1., 1.)
# Independently reverse all signs for each of these four settings.
SIGNS = ((1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1))


@dataclass(frozen=True)
class Relative:
    middle: Band
    far: Band


def ratios(row):
    """Only ratios are passed to the source reader. No transport unit."""
    return Relative(row["middle_over_zero"], row["far_over_zero"])


def split_source(rates):
    """Infer coupling times energy at 0 and A. No source at the far end."""
    zero = ONE-reciprocal(rates.far)
    middle = (ONE-ratio(rates.middle, rates.far)-zero.scale(1/3)).scale(1.5)
    denominator = reciprocal(ONE+middle.scale(1/3))
    return tuple(Band(min(v), max(v)) for v in (
        [x*d for x in u for d in denominator] for u in (zero, middle)))


def flux_step(positive, negative):
    """Each end has half the step, which survives reversal of all four parities."""
    left, right = split_source(positive), split_source(negative)
    return overlap(left[0]+right[0], left[1]+right[1])


def weigh(pairs, step):
    """Matched signs at 0 give the four independent contributions by orthogonality."""
    if len(pairs) != len(SIGNS):
        raise ValueError("Incomplete source comparisons")
    changes = []
    for yes, no in pairs:
        for report in (yes, no):
            # A is one contact from the preparation. C has no contact to 0.
            overlap(report.middle, report.far.scale(2/3)+ONE.scale(1/3))
        changes.append((reciprocal(no.far)-reciprocal(yes.far)).scale(.5))
    values = []
    for signs in zip(*SIGNS, strict=True):
        terms = (a.scale(s/4) for a, s in zip(changes, signs, strict=True))
        values.append(sum(terms, Band(0., 0.)))
    relative = None
    if all(b.low > 0 for b in values):
        relative = tuple(ratio(values[3], b) for b in values[:3])
    return {"coupling_times_exchange": values, "charged_weak_over_colours": relative,
            "in_flux_steps": None if step.low <= 0 or relative is None else
            [ratio(b, step) for b in values]}
