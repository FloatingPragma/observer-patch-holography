"""Compare chronological string-read outcomes for distinct stocks on native prism contacts."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np


def projector(bank, sign):
    return (np.eye(len(bank)) + sign * bank) / 2


def audit(source):
    sys.path.insert(0, str(source))
    from model.candidate_laws.interval_echo.openwave.row_20_electric.guard_echo import (
        recurrence as rec,
        verify,
    )
    from model.candidate_laws.interval_echo.openwave.row_30_native_wall.clocked_guard import (
        acquire,
        refinement,
    )

    examples, audited = {}, 0
    worst = worst_joint = worst_leak = 0.0
    _, _, degrees = refinement.prism(8)
    for n in (2, 3, 4):
        rail = degrees[: 2 * n]
        guard, _ = verify.inventory(rail)
        strings = [
            rec.register_operator(n, i, basis)
            for i in range(n)
            for basis in (rec.Z, rec.Y)
        ]
        dim = 2**n
        zero, last = np.eye(dim)[:, [0, -1]].T
        cat = (zero + 1j * last) / np.sqrt(2)
        # Tracing out the two orthogonal spectator records of (|0,0>+|last,1>)/sqrt(2).
        stocks = {
            "sharp": np.outer(zero, zero),
            "tracial": np.eye(dim) / dim,
            "coherent": np.outer(cat, cat.conj()),
            "spectator_correlated": (np.outer(zero, zero) + np.outer(last, last)) / 2,
        }
        for arm, unlike in [
            ("native", verify.UNLIKE_COST),
            ("changed_contact", 0.75 * verify.UNLIKE_COST),
        ]:
            panel = acquire.Panel(
                n, arm, 0.75, unlike, ()
            )  # Exposed L=2 schedule, applied only to these local words.
            a, b = acquire.exact_angles(panel)
            op = acquire.echoed_layer(rail, panel.duty, unlike) @ acquire.native_layer(
                rail, 0, a, unlike
            )
            worst_leak = max(
                worst_leak, float(np.linalg.norm(op[np.ix_(~guard, guard)], ord=2))
            )
            for ticks in (1, 3, 7):
                u = np.linalg.matrix_power(op[np.ix_(guard, guard)], ticks)
                action = np.linalg.matrix_power(rec.heisenberg(n, a, b), ticks)
                for i, first in enumerate(strings):
                    # Simultaneous fine read of X on the prefix and Z/Y on this site.
                    local = [rec.X] * int(i // 2) + [rec.Z if i % 2 == 0 else rec.Y]
                    fine = [(1, np.ones((1, 1)))]
                    for axis in local:
                        fine = [
                            (s * t, np.kron(p, projector(axis, t)))
                            for s, p in fine
                            for t in (1, -1)
                        ]
                    fine = [
                        (s, np.kron(p, np.eye(2 ** (n - len(local))))) for s, p in fine
                    ]
                    coarse = [(s, projector(first, s)) for s in (1, -1)]
                    for j, final in enumerate(strings):
                        back = u.conj().T @ final @ u
                        coefficient = float(action[j, i])
                        for projections in (coarse, fine):
                            for s, p in projections:
                                error = np.linalg.norm(
                                    p @ back @ p - s * coefficient * p, ord=2
                                )
                                worst = max(worst, float(error))
                                audited += 1
                        if (n, ticks, i, j) != (3, 7, 0, 1):
                            continue
                        examples[arm] = {
                            "recurrence_coefficient": coefficient,
                            "signed_pairs_in_order": ["++", "+-", "-+", "--"],
                            "stock_laws": {},
                        }
                        for name, rho in stocks.items():
                            pairs = []
                            for s, p in coarse:
                                first_rate = float(np.trace(p @ rho).real)
                                for t in (1, -1):
                                    event = projector(final, t) @ u @ p
                                    value = float(
                                        np.trace(event @ rho @ event.conj().T).real
                                    )
                                    ideal = first_rate * (1 + s * t * coefficient) / 2
                                    worst_joint = max(worst_joint, abs(value - ideal))
                                    pairs.append(round(value, 12))
                            examples[arm]["stock_laws"][name] = pairs
    if worst > 1e-11 or worst_joint > 1e-11 or worst_leak > 1e-11:
        raise ValueError("The source-independent conditional sign law failed")
    if (
        abs(
            examples["native"]["recurrence_coefficient"]
            - examples["changed_contact"]["recurrence_coefficient"]
        )
        < 1e-2
    ):
        raise ValueError("The two live contact laws were not distinguished")
    return {
        "scope": "2, 3 and 4 dimer native words of the electrical prism; 1, 3 and 7 periods",
        "operator_comparisons": audited,
        "max_compression_residual": worst,
        "max_stock_event_error": worst_joint,
        "max_guard_leakage_amplitude": worst_leak,
        "displayed_panel": "3 dimers, 7 periods, first Z0 then Y0",
        "observations": examples,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    print(
        json.dumps(
            audit(parser.parse_args().source.resolve()), indent=2, allow_nan=False
        )
    )
