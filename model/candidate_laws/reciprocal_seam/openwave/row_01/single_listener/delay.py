"""A local order comparison on matched copies at zero, one and two updates."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
import subprocess
from .replay import BASE, HERE, check

SOURCE = HERE.parents[1] / "row_02/catalogue_balance/supplier.json"


def ratio(observed, parent):
    check(parent != 0, "blind reference")
    return observed / parent


def check_record(result, supplier):
    ref = result["parent"]
    p = [F(a["difference"]) for a in ref]
    check(p == [0, -2, -F(40, 9)], "calibration")
    S = ref[0]["earlyWrites"][0]
    moment = (2 * p[1] - p[2]) / S
    check(moment == F(4, 27), "no interior signal")
    checks = {(row["atH"], row["wait"]): row for row in supplier["cases"]}
    seen = set()
    for group in [dict(readings=ref)] + result["orders"]:
        x = None
        prior = F(0)
        for n, r in enumerate(group["readings"]):
            check(n == r["wait"], "wait")
            ah, ab = (F(i) - F(j) for i, j in zip(r["early"], r["late"], strict=True))
            d = ah - ab
            s = prior + d
            check(
                d == F(r["difference"]) and s == F(r["consecutive"]), "local contrast"
            )
            prior = d
            if n == 0:
                check(r["early"] == r["late"], "unmatched zero wait")
            else:
                measured = ratio(s, F(ref[n]["consecutive"]))
                if x is not None:
                    check(x == measured, "changed reading")
                x = measured
        for r in group["readings"]:
            # Only after decoding, open the transfers and check the supplier study.
            check(
                list(map(F, r["earlyWrites"])) == [S * x, S * (1 - x), S * (x - 1), 0],
                "early",
            )
            check(list(map(F, r["lateWrites"])) == [0, S, -S, S * x], "late")
            if "coin" in group:
                h = r["final"][1]
                check(r["weight"] == 0.25, "term")
                seen.add((h, group["coin"], r["wait"]))
                if r["wait"] <= 1:
                    record = checks[h, r["wait"]]
                    for side in ("early", "late"):
                        check(r[side] == record[side]["residual"], "source mismatch")
        if "coin" in group:
            group["inferred"] = str(x)
    check(
        len(result["orders"]) == 4
        and seen == {(h, c, n) for h in (4, 5) for c in (0, 1) for n in range(3)},
        "coverage",
    )
    check(
        sorted(r["inferred"] for r in result["orders"]) == ["0", "0", "1", "1"],
        "non-endpoint",
    )
    for c in result["controls"]:
        check(c["local"][0] == "0", "control opening")
        for n in (1, 2):
            check(
                ratio(F(c["local"][n]), F(ref[n]["consecutive"])) == F(c["toH"]) / S,
                "control",
            )
    return str(moment)


def run():
    supplier = json.loads(SOURCE.read_bytes())
    inputs = (HERE / "record.json").read_bytes()
    timed = json.loads(inputs)
    check(
        supplier["manifest_sha256"] == timed["manifest"]
        and supplier["sites"][:3] == timed["sites"]
        and supplier["engine"] == timed["engine"]
        and supplier["lead"] == timed["lead"],
        "source identity",
    )
    trial = subprocess.run(
        ["node", HERE / "delay.mjs", BASE],
        input=inputs,
        check=True,
        stdout=subprocess.PIPE,
    )
    data = json.loads(trial.stdout)
    moment = check_record(data, supplier)
    return dict(
        release=timed["release"],
        manifest=timed["manifest"],
        run=timed["run"],
        lead=timed["lead"],
        sites=timed["sites"],
        units=timed["units"],
        engine=timed["engine"],
        timed_sha256=sha256(inputs).hexdigest(),
        supplier_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        interior_moment=moment,
        **data,
    )


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--write", action="store_true")
    args = arg.parse_args()
    file = HERE / "delay.json"
    result = run()
    text = json.dumps(result, indent=2) + "\n"
    if args.write:
        file.write_text(text)
    check(text == file.read_text(), "delay evidence differs")
    print(
        "Interior moment",
        result["interior_moment"],
        "shares",
        [x["inferred"] for x in result["orders"]],
    )
