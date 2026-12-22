"""Which pair-work assignments can the separated clocks and cold transfers distinguish?"""

import argparse
import json
import math
from hashlib import sha256
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.instrument import (
    MESH,
    loaded_source,
    mass,
    rest,
    source,
)


HERE = Path(__file__).resolve().parent


def pair_shift(total):
    return total * (total - 1) / 2


def same_sector(raw, axes, word):
    populations = abs(axes.conj().T @ raw) ** 2
    warm = np.array([1, 1, 0])
    princip = -MESH * np.angle(axes[:, 1].conj() @ word @ axes[:, 1])
    rung = np.array([princip, 2 * princip, 0.0])
    # Include two independent sources and an initially cold store. Sharp
    # comparisons can transfer the whole qutrit into the store in either order.
    labels = np.indices((3, 3, 3)).reshape(3, -1)
    principal = sum(rung[j] for j in labels)
    total_warm = sum(warm[j] for j in labels)
    alternative = principal + math.tau * MESH * pair_shift(total_warm)
    probabilities = np.kron(np.kron(populations, populations), [0, 0, 1])
    errors = []
    for a, b in ((0, 2), (1, 2), (0, 1)):
        permute = np.arange(27).reshape(3, 3, 3).swapaxes(a, b).ravel()
        for h in (principal, alternative):
            errors.append(np.max(abs(h - h[permute])))
    phase_error = np.max(
        abs(np.exp(-1j * principal / MESH) - np.exp(-1j * alternative / MESH))
    )
    return {
        "one_source_principal_and_lifted": float(rung @ populations),
        "single_warm_probability": float(warm @ populations),
        "cold_pair_energy_both": 0.0,
        "two_source_principal": float(principal @ probabilities),
        "two_source_lifted": float(alternative @ probabilities),
        "analytic_pair_difference": float(math.tau * MESH * (warm @ populations) ** 2),
        "max_phase_change_per_completed_word": float(phase_error),
        "max_energy_change_under_exchange_of_any_source_or_store": float(max(errors)),
    }


def sector_work():
    # N counts all material, including receiving stores. The number-projector
    # identity is checked on the entire 36D seam, with arbitrary spectators.
    eye6 = np.eye(6)
    n = np.kron(law.SECTORS[1], eye6) + np.kron(eye6, law.SECTORS[1])
    swap = np.eye(36).reshape(6, 6, 36).transpose(1, 0, 2).reshape(36, 36)
    eye = np.eye(36)
    residual = 0.0
    for e in law.LABELLING:
        for sign in (-1, 1):
            s = 0.0 if sign == 1 else math.sqrt(2)
            project = (eye + sign * swap) / 2
            for pair in law.pair_kraus(law.seam_kraus(e, s)):
                for k in (pair, pair @ project):
                    residual = max(residual, np.max(abs(n @ k - k @ n)))
    return {
        "max_commutator_with_total_material": float(residual),
        "reference_keV_if_pair_is_additive": [0, 511, 1022],
        "reference_plus_pair_quarter_anchor_keV": [
            511 * j + 127.75 * pair_shift(j) for j in range(3)
        ],
    }


def run():
    excerpt, optical, *_ = loaded_source()
    original = HERE.parent / "results.json"
    pair_receipt = json.loads(original.read_bytes())
    recordings = []
    for lab in pair_receipt["labs"]:
        # Keep the numeric record's own descriptor; the old energy unit is a
        # 511-keV calibration of the single-transition frequency.
        converted = lab["comparisons"]
        recordings.append({k: converted[k] for k in ("separated", "one_stock_detuned")})
    stocks = {}
    for p in mass.PORTS:
        u, raw, axes, *_ = source(excerpt, p, optical["contrast"])
        stocks[int(p)] = same_sector(raw, axes, u)
    checks = [
        original,
        rest.sphere.EXCERPT,
        rest.HERE / "results.json",
        HERE.parents[1] / "row_03/weighed_return/passive_reference/time-balance.json",
        Path(law.__file__),
        Path(__file__),
    ]
    return {
        "schema": "mv.ow02.pair_work_ambiguity.v1",
        "source_hashes": {
            str(v.relative_to(HERE.parents[5])): sha256(v.read_bytes()).hexdigest()
            for v in checks
        },
        "archived_antipodal_counts_on_phase_scale": recordings,
        "sector_defect": sector_work(),
        "same_sector_cold_comparison": stocks,
        "same_sector_units": "hbar per radar round trip; one archived weak word is 1/64 round trip",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    output = HERE / "pair-work.json"
    data = json.loads(json.dumps(run()))
    if args.check:
        if json.loads(output.read_text()) != data:
            raise SystemExit("The pair-work checks differ")
        print(
            "Reproduced the actual antipodal phase readings and both energy counterexamples."
        )
    else:
        output.write_text(json.dumps(data, indent=1) + "\n")
