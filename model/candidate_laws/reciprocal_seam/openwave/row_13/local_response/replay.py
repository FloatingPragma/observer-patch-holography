"""Directly read the signed late-choice traces with the Collider."""

import argparse
import json
import subprocess
from fractions import Fraction as F
from hashlib import sha256

from .study import HERE, RAW, require

RESULT = HERE / "traces.json"
ENGINE = HERE.parents[6] / "large-defect-collider/docs/LSS/sphere-field.js"
EXPECTED = "f03c0a550c047cdd0fa3a1f424bd6e8b16a0f52a26886147bb3692eb9a023f6e"
GRID = 10**12


def replay():
    digest = sha256(ENGINE.read_bytes()).hexdigest()
    require(digest == EXPECTED, "changed field step")
    receipt = json.loads(RAW.read_bytes())
    width, times = receipt["window"]
    jobs = [
        dict(case=key, **v)
        for key, rows in receipt["local_readings"].items()
        for v in rows
    ]
    # Matched alternatives with the same final weak location give no impulse.
    jobs.append(dict(case="null", send=[7], listen=[11, 8], signed="0"))
    jobs.append(
        dict(
            case="reverse",
            send=[20, 6, 7],
            listen=[11, 8],
            signed=str(-F(receipt["local_readings"]["positive"][0]["signed"])),
        )
    )
    jobs.append(
        dict(
            case="other_end", send=[7, 6, 20], listen=[8, 11], signed=jobs[-1]["signed"]
        )
    )
    jobs.append(dict(case="bridge_send", send=[0, 16, 12], listen=[6, 7], signed="0"))
    packet = dict(jobs=jobs, width=width, times=times)
    readings = json.loads(
        subprocess.check_output(
            ["node", HERE / "listen.mjs", ENGINE], input=json.dumps(packet).encode()
        )
    )
    basis = json.loads(
        (HERE.parent / "unconditional_breakup/receipt.json").read_bytes()
    )
    require(sorted(readings["edges"]) == basis["edges"], "Collider enrolment")
    rows = []
    for job, result in zip(jobs, readings["reads"], strict=True):
        require(result["opening"][0] == 0, "direct wire to a receiver")
        if job["signed"] == "0":
            require(result["opening"] == [0] * 4 and not result["weighted"], "control")
        score = F(result["weighted"], GRID)
        require(
            abs(F(job["signed"]) - score) < F(receipt["leak"]) + F(2, GRID),
            "late response",
        )
        rows.append(dict(**job, **result))
    return dict(engine=digest, grid=GRID, window=receipt["window"], readings=rows)


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--create", action="store_true")
    report = replay()
    packed = json.dumps(report, indent=1) + "\n"
    if arg.parse_args().create:
        with RESULT.open("x") as f:
            f.write(packed)
    else:
        require(RESULT.read_text() == packed, "record mismatch")
    for x in report["readings"]:
        print(x["case"], x["send"], x["listen"], x["weighted"] / GRID)
