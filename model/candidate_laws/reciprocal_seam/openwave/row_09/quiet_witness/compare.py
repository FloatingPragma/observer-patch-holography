"""Match the binary, bounded and linear inversions by the unordered enrolled contact."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
REAL = HERE.parents[1] / "row_01/quiet_currents/record.json"


def compare():
    binary = json.loads((HERE / "decisions.json").read_bytes())
    second = json.loads((HERE / "later.json").read_bytes())
    added = json.loads((HERE / "complement.json").read_bytes())
    assert (
        sha256(REAL.read_bytes()).hexdigest()
        == "2a24384d390fdeaa0d2adf3ddbbd173494d8aac92a3488d6d230866f905fe112"
    )
    real = json.loads(REAL.read_bytes())
    assert all(binary[k] == real[k] for k in ("release", "run", "manifest_sha256"))
    predicted = {}
    for pair, i, a, b, endpoint, *_ in binary["extended"]["rows"]:
        if endpoint is not None:
            assert predicted.setdefault((a, b), endpoint) == endpoint
    for x in second:
        if len(x["later"]) == 1:
            a, _, _, b, *_ = x["target"]
            predicted[tuple(sorted((a, b)))] = b if x["later"][0] else a
    independent = set(predicted)
    for case in added:
        for address, charge in zip(
            case["addresses"], [case["added"], case["predicted"]], strict=True
        ):
            a, _, _, b, *_ = address
            predicted[tuple(sorted((a, b)))] = b if charge else a
    # The half-charge cycles omit the separate continuous endpoint control.
    uncertain = {
        tuple(term[:2])
        for row in real["cycles"]
        if row["joint_halves"]
        for term in row["directions"]
    }
    x = tuple(real["interval_queries"][0])
    assert x == (1458034274, 1458034369)
    assert set(predicted) - independent == uncertain and len(uncertain) == 18
    assert real["interval_identified"] == len(independent) - 1
    assert len(predicted) == len(real["recipes"]) == 481
    counts = Counter()
    extra = []
    missing = set(predicted)
    for a, b, sign, change, stage, remote, local in real["recipes"]:
        missing.remove((a, b))
        # Replay every linear formula before opening the reference value.
        reconstructed = sum(F(r[-1]) * F(r[-2]) for r in remote + local)
        assert reconstructed == change and sign * change in (-3, 0)
        vacancy, double = (a, b) if sign == 1 else (b, a)
        assert predicted[a, b] == (double if reconstructed else vacancy)
        if stage <= 2:
            assert (a, b) in independent and (a, b) != x and not local
            counts["any_real"] += 1
        elif (a, b) in independent:
            condition = "binary" if (a, b) == x else "bounded"
            extra.append(
                dict(
                    contact=[a, b],
                    sufficient=condition,
                    neutral=predicted[a, b],
                    real_recovery_stage=stage,
                )
            )
            counts[condition] += 1
        else:
            counts["extra_local"] += 1
    assert not missing
    assert counts == dict(any_real=448, bounded=14, binary=1, extra_local=18)
    return dict(
        release=real["release"],
        run=real["run"],
        manifest_sha256=real["manifest_sha256"],
        basis="Least restrictive of the three tested transfer assumptions sufficient on the two quiet waits. Counts are disjoint.",
        counts=dict(counts),
        additional_locations=extra,
    )


if __name__ == "__main__":
    raw = json.dumps(compare(), indent=2) + "\n"
    out = HERE / "comparison.json"
    if "--write" in sys.argv:
        out.write_text(raw)
    assert out.read_text() == raw
    print(json.loads(raw)["counts"])
