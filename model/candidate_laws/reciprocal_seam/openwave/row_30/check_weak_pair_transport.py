"""Independent rational Born reduction of the two emitted words in each panel."""

from collections import defaultdict
from fractions import Fraction as F
import json
from pathlib import Path


def coordinates(record):
    return tuple(F(v) for v in (*record["electric"], record["magnetic"]))


def reduced_density(paths, norm):
    """Paths are retained label, discarded label, real amplitude on this panel."""
    result = defaultdict(F)
    for keep, discard, amplitude in paths:
        for other_keep, other_discard, other_amplitude in paths:
            if discard == other_discard:
                result[keep, other_keep] += amplitude * other_amplitude / norm
    return {k: v for k, v in result.items() if v}


def check(report):
    for panel in report["panels"]:
        d = coordinates(panel["beforeSwap"])
        residual = coordinates(panel["afterSwap"])
        zero = tuple(F(0) for _ in d)
        shift = tuple(x - y for x, y in zip(d, residual, strict=True))
        edge = (
            report["compared_edges"].index(panel["source"])
            if panel["source"] in report["compared_edges"]
            else report["compared_edges"].index(panel["source"][::-1])
        )
        assert abs(shift[edge]) == 3 and sum(bool(x) for x in shift) == 1
        native_control = []
        for sign, claimed in zip((-1, 1), panel["cases"], strict=True):
            native_control.append(
                reduced_density([(d, 0, F(1)), (zero, 1, F(sign))], F(2))
            )
            # For input (A + sign B)/√2, the expectation of G requires
            # exact equality of the entire charge-shifted output word.
            expect_G = F(sign) if d == shift else F(0)
            assert (1 - expect_G) / 2 == F(
                claimed["X_opposite_with_original_source_link"]
            )
            amps = defaultdict(F)
            amps[d] += F(1, 2)
            amps[shift] += F(sign, 2)
            herald = sum((v * v for v in amps.values()), F()) / 2
            assert herald == F(claimed["eraser_herald_probability"])
            if d != shift:
                # Whole-face X exchanges the two retained field words.
                bright = (amps[d] + amps[shift]) ** 2 / (4 * herald)
                assert bright == F(claimed["conditional_whole_face_X_plus"])
        assert native_control[0] == native_control[1]
        assert F(panel["no_eraser_contrast_for_any_field_only_read"]) == 0
        lags = panel["lags"]
        if not lags:
            continue
        magnetic = [F(row["faceMagneticDifference"]) for row in lags]
        electric = [F(row["remoteElectricDifferenceThirds"]) for row in lags]
        for record in (magnetic, electric):
            assert all(
                record[i + 1] + record[i - 1] == F(4, 3) * record[i]
                for i in range(1, len(record) - 1)
            )
        for row, e, b in zip(lags, electric, magnetic, strict=True):
            # The other five rim links and the magnetic read are traced out.
            # This is the complete one-seam density operator, including
            # off-diagonal terms if the unobserved words ever coincide.
            records = []
            for sign in (-1, 1):
                records.append(
                    reduced_density(
                        [(e, (e,) * 5 + (b,), F(1)), (F(0), (F(0),) * 6, F(sign))], F(2)
                    )
                )
            assert records[0] == records[1]
            assert F(row["one_remote_seam_phase_contrast"]) == 0
            bright = [F(case["conditional_whole_face_X_plus"]) for case in panel["cases"]]
            assert F(row["transported_whole_face_phase_contrast"]) == bright[1] - bright[0]


if __name__ == "__main__":
    check(json.loads(Path(__file__).with_name("weak-pair-transport.json").read_text()))
    print(
        "Verified source X, erasure yields, coherent face reader, reduced field states and field-only recurrence."
    )
