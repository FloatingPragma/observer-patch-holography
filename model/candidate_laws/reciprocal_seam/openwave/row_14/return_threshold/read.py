"""Reconstruct thresholds and compare terminal phase banks on the enrolled aperture."""

# ruff: noqa: E402
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path

for name in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
):
    os.environ[name] = "1"

from ..neutral_singlet_profile.measure import rings
from .meter import all_contacts, compare
from .pulses import calibration, compare_pulse

HERE = Path(__file__).resolve().parent
OUT = HERE / "readings.json"


def enroll(archive):
    raw = (rings.HERE / "closed-enrollment.json").read_bytes()
    evidence = json.loads(raw)
    if archive:
        assert rings.enroll(archive) == evidence
    manifest = HERE.parents[2] / "runs/level202-r7904/manifest.json"
    assert (
        sha256(manifest.read_bytes()).hexdigest()
        == rings.MANIFEST
        == evidence["manifest_sha256"]
    )
    edges = evidence["oriented_gates_owner_peer_slots_rank_receipts_flux"]
    assert [x[:2] for x in edges] == [list(e) for e in rings.enrolled_edges()]
    assert min(x[4] for x in edges) > 0
    rim = rings.TARGET[1:] + rings.TARGET[:1]
    leg, hand = rings.REFERENCE[0], rings.REFERENCE[1:3]
    assert {(rim[9], leg), tuple(hand), *rings.loop(rim)} <= {
        tuple(e[:2]) for e in edges
    }
    return dict(
        release="20261203-electric-seams-v1",
        manifest_sha256=rings.MANIFEST,
        enrollment_sha256=sha256(raw).hexdigest(),
        design_sha256=[
            sha256((HERE / name).read_bytes()).hexdigest()
            for name in ["DESIGN.md", "EXTRA.md", "CHECKS.md"]
        ],
        rim=rim,
        leg=leg,
        hand=hand,
    )


def run(archive=None):
    data = enroll(archive)
    data["eight"], _, _ = compare(8)
    data["nine"], n, p = compare(9)
    data["ten_contacts"], _, _ = compare(9, True)
    data["uniform"] = all_contacts(data["nine"], data["ten_contacts"])
    data["calibration"] = calibration()
    data["pointer"] = compare_pulse(
        n,
        p,
        *(
            data["nine"][k][0]["charge"]["joint"]["rate"]
            for k in ("neutral", "positive")
        ),
    )
    return rounded(data)


def rounded(x):
    if isinstance(x, dict):
        return {k: rounded(v) for k, v in x.items()}
    if isinstance(x, list):
        return [rounded(v) for v in x]
    return round(float(x), 12) if isinstance(x, float) else x


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("--archive", type=Path)
    args.add_argument("--write", action="store_true")
    opt = args.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    facts = run(opt.archive)
    if opt.write:
        with OUT.open("x") as f:
            f.write(json.dumps(facts, indent=2) + "\n")
    else:
        assert facts == json.loads(OUT.read_bytes())
    print("Closed releases in 1e-8 of the exchange unit")
    for k in ("eight", "nine", "ten_contacts"):
        print(k, facts[k]["whole_release"])
    print("Internal lower bound", facts["uniform"]["minimum_target_difference"])
