"""Group delay of the mean marked pulse relative to direct propagation on the same source."""

import sympy as sp

from ..tagged_clock_survey.material_scattering import experiment as scatter
from .transfer import Z


def reference_delays(a, k, frequencies):
    rows = []
    for point in frequencies:
        b = k.subs(Z, point)
        deriv = (Z * sp.diff(k, Z)).subs(Z, point)

        def real(value):
            return scatter.interval(sp.re(sp.expand_complex(value)))

        denominator = 1 + 2 * a * real(b) + a * a * real(b * sp.conjugate(b))
        assert denominator.a > 0
        rows.append(
            (a * real(deriv) + a * a * real(deriv * sp.conjugate(b))) / denominator
        )
    return rows


def compare(arms, probabilities, matrix):
    frequencies = [-sp.I, (3 - 4 * sp.I) / 5]
    # Divide by the marked -3(1-z) direct pulse. A charged exchange adds 4 at the third appointment.
    k = sp.factor(-4 * Z**3 * matrix[0, 1] / (3 * (1 - Z) * matrix[0, 0]))
    for point in frequencies:
        assert all(
            sp.simplify(matrix[0, j].subs(Z, point)).is_finite
            and sp.simplify(matrix[0, j].subs(Z, point)) != 0
            for j in (0, 1)
        )
    tag = []
    contrasts = []
    for arm in arms:
        assert sum(arm) == 1
        tag.append(
            sum(
                scatter.interval(w) * on
                for w, (on, off) in zip(arm, probabilities, strict=True)
            )
        )
        contrasts.append(
            sum(
                scatter.interval(w) * (on - off)
                for w, (on, off) in zip(arm, probabilities, strict=True)
            )
        )
    high, low = (reference_delays(a, k, frequencies) for a in contrasts)
    return dict(
        source_probability_contrast_tag_on=scatter.enclosure(tag[0] - tag[1]),
        native_marked_contact_amplitudes=[scatter.enclosure(a) for a in contrasts],
        marked_probability_contrast=scatter.enclosure(contrasts[0] - contrasts[1]),
        source_difference_group_delay_samples={
            str(point): scatter.enclosure(higher - lower)
            for point, higher, lower in zip(frequencies, high, low, strict=True)
        },
    )
