"""Exact readout for two locations with a reversible programme handoff."""

import json

import sympy as sp

from model.experiments.joined_seam.program_turn import SIZE, oriented_bank_rank
from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA
from model.experiments.joined_seam.running_clock import material_rate


RAILS = (0, 1)
PROGRAMME_SEAMS = ((0, 5), (1, 8))
HALF = sp.Rational(1, 2)
PLUS_PHASE = (1 + sp.I) / sp.sqrt(2)
HELD_CODE = (sp.eye(SIZE)[:, 0] + sp.eye(SIZE)[:, 3]) / sp.sqrt(2)
SWAPPED_CODE = (sp.eye(SIZE)[:, 0] - sp.eye(SIZE)[:, 3]) / sp.sqrt(2)


def booked_word(armed):
    """List the anchor and exposure in units of pi for each contact."""
    reverse = 3 * HALF
    first = [HALF] * SIZE
    second = [reverse] * SIZE
    if armed:
        first[3], second[0] = reverse, HALF
    return list(enumerate(first)) + list(enumerate(second))


def step(code, vacancy_amplitude, anchor, duration, occupied):
    phase = PLUS_PHASE if duration == HALF else sp.conjugate(PLUS_PHASE)
    stay = sp.simplify(1 / (sp.sqrt(2) * phase))
    assert (KAPPA * duration) % 2 == 0
    if occupied:
        # The native swap gives a refused programme ray only when the
        # original carried code has the corresponding other component.
        refusals = {
            str(ray): HALF * sp.Abs(code[ray])**2
            for ray in range(SIZE) if ray != anchor and code[ray] != 0
        }
        returned = (stay * code).applyfunc(sp.expand_complex)
        returned[anchor] = code[anchor]
        return returned, vacancy_amplitude, refusals
    return code, sp.expand_complex(stay * vacancy_amplitude), {
        "vacant": HALF * sp.Abs(vacancy_amplitude)**2,
    }


def readout(launch, armed_slot):
    """Retain every first refusal and both terminal read outcomes."""
    location = launch
    code = HELD_CODE
    vacancy_amplitude = sp.S.One
    tape = []
    elapsed = sp.S.Zero
    for slot in ("direct", "swapped"):
        for index, rail in enumerate(RAILS):
            word = booked_word(index == 0 and armed_slot == slot)
            assert sum(duration for _, duration in word) == 10
            for anchor, duration in word:
                code, vacancy_amplitude, refused = step(
                    code, vacancy_amplitude, anchor, duration, location == rail,
                )
                # Weights in step() omit only the other rail's return factor.
                other_return = (sp.Abs(vacancy_amplitude)**2 if location == rail
                                else (code.H * code)[0])
                elapsed += duration
                tape.append({
                    "seam": list(PROGRAMME_SEAMS[index]),
                    "anchor": anchor,
                    "elapsed_in_pi_units": str(elapsed),
                    "refused_programme_reads": {
                        name: sp.simplify(weight * other_return)
                        for name, weight in refused.items()
                    },
                })
        # At pi both blank stocks swap with their synchronized hands.
        location = RAILS[1 - RAILS.index(location)]
        elapsed += 1
    assert elapsed == 42 and location == launch
    reads = {
        name: sp.simplify(sp.Abs(vacancy_amplitude * (probe.H * code)[0])**2)
        for name, probe in (("match", HELD_CODE), ("opposite", SWAPPED_CODE))
    }
    refused_total = sum(weight for entry in tape for weight in entry["refused_programme_reads"].values())
    assert sum(reads.values()) == HALF**36
    assert refused_total + sum(reads.values()) == 1
    expected_shift = armed_slot == ("direct" if launch == RAILS[0] else "swapped")
    assert reads["opposite"] == (HALF**36 if expected_shift else 0)
    return {"launch_and_successful_return": location, "elapsed_in_pi_units": str(elapsed),
            "raw_reference_reads": reads, "first_refusals": tape}


def run():
    assert RAILS in CELL_SEAMS and all(seam in CELL_SEAMS for seam in PROGRAMME_SEAMS)
    single_rank = oriented_bank_rank()["booked_programme_rank"]
    plus, minus = sp.diag(1, 0), sp.diag(0, 1)
    location_gram = sp.Matrix([[sp.trace(a * b) for b in (plus, minus)] for a in (plus, minus)])
    assert single_rank == 12 and location_gram == sp.eye(2)
    return {
        "conditioned_lie_rank_with_both_programme_slots": location_gram.rank() * single_rank,
        "terminal_exposure_on_all_branches_in_pi_units": 42,
        "hand_phase_in_every_arm": sp.simplify(84 * sp.pi * material_rate()),
        "comparisons": {
            f"launch_{launch}": {slot: readout(launch, slot) for slot in ("idle", "direct", "swapped")}
            for launch in RAILS
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), default=str, indent=2))
