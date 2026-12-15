"""Observer information on one isolated strict pair using deposited v4 records."""

import argparse
from hashlib import sha256
import json
from math import log2
from pathlib import Path

from ..rest_reference import formation_cost as source

OUT = Path(__file__).with_suffix(".json")
INFORMATION = "598fb0bbad3be41ee1ae1facff2b87babd3e952cc1a70a8b2a04e51755505adc"


def entropy(counts):
    n = sum(counts)
    return sum((v / n) * log2(n / v) for v in counts if v)


def binary(p):
    return entropy([p, 1 - p])


def divergence(p):
    """Relative to an explicitly chosen odd frequency of one third."""
    return p * log2(3 * p) + (1 - p) * log2(1.5 * (1 - p))


def records(catalogue=None):
    paths = [
        source.HERE / p
        for p in ("contact_coverage.json", "energy_index.json", "formation_cost.json")
    ]
    paths.append(source.HERE.parent / "slice202/receipts/reports/census.json")
    contacts, energy, terminals, census = [json.loads(p.read_bytes()) for p in paths]
    assert all(
        r["manifest_sha256"] == source.PIN
        for r in (contacts, energy, terminals, census)
    )
    assert contacts["directory_sha256"] == energy["directory_sha256"]
    strict = [contacts["groups"][f"strict/{i}"]["count"] for i in (-3, 0, 3)]
    pooled = [strict[1], strict[0] + strict[2]]
    assert sum(pooled) == census["counts"]["strict"]
    assert pooled[1] == census["counts"]["nonzero_strict"]
    if catalogue is not None:
        raw = Path(catalogue).read_bytes()
        if sha256(raw).hexdigest() != INFORMATION:
            raise ValueError("Unexpected catalogue information digest")
        data = json.loads(raw)
        assert data["manifest_sha256"] == source.PIN
        t = next(t for t in data["comparisons"] if t["id"] == "guard_primary")
        assert t["y_labels"] == ["-3", "0", "3"]
        assert t["counts"][t["x_labels"].index("strict")] == strict
        assert (
            abs(
                entropy([sum(col) for col in zip(*t["counts"], strict=True)])
                - t["y_bits"]
            )
            < 1e-12
        )

    def bits(counts):
        return {"counts": counts, "bits": round(entropy(counts), 12)}

    arms = []
    for row in terminals["isolated"]:
        freq = row["terminal"]
        arms.append(
            dict(
                field=row["f"],
                launch=row["launch"],
                probabilities=freq,
                entropy_bits={k: round(binary(p), 12) for k, p in freq.items()},
                odd_kl_bits=round(divergence(freq["odd"]), 12),
                excess_interval=row["inferred"]["excess"],
            )
        )
    return dict(
        release=census["release"],
        run=census["run"],
        manifest_sha256=source.PIN,
        information_sha256=INFORMATION,
        sources={p.name: sha256(p.read_bytes()).hexdigest() for p in paths},
        shot_zero=dict(
            strict_minus3_zero_plus3=bits(strict),
            strict_LU_UL=bits(pooled),
            single_seam_LU_UL=bits(energy["groups"]["shape/1"]["by_moved"]),
            examples={k: census["examples"][k] for k in ("zero", "transfer")},
        ),
        isolated=arms,
        scope="Fresh copies, separate terminal tests. Excess in radians per continuing visit.",
        absolute_rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--catalogue", type=Path, help="Also check the pinned Collider information.json"
    )
    OUT.write_text(json.dumps(records(parser.parse_args().catalogue), indent=2) + "\n")
