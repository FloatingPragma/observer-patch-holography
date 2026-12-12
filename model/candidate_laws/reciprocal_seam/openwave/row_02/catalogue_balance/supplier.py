"""Change the timing of one repair and measure the matched electric controls."""
import argparse
import json
from pathlib import Path
from struct import unpack_from
import subprocess

from . import listeners as l


def meter_controls(collider):
    """Sensitivity check on the separate 3,000-cut commissioned weight."""
    records = []
    for donor, bank in [(2, 1), (3, 2), (3, 1)]:
        r = json.loads(subprocess.check_output(
            ["node", "tools/work-meter.mjs", "--donor-excess", str(donor),
             "--bank-excess", str(bank)], cwd=collider))
        src = r["source"]
        l.require(src["release"] == l.RELEASE and src["run"] == "level202-r3000"
                  and src["manifestSha256"] == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
                  "Different work camera")
        l.require(r["nativeDonorRemovalEnergy"] is None, "Reassess new supplier evidence")
        series = r["readings"]
        l.require(series[1]["stage"] == "Forward transfer", "Different appointment")
        records.append(dict(supplied=[donor, bank],
                            rungs=[s["weightRung"] for s in series],
                            currents=[s["currentThirds"] for s in series],
                            field=[s["fieldEnergy"] for s in series]))
    return dict(run=src["run"], manifest_sha256=src["manifestSha256"],
                nativeDonorRemovalEnergy=None, controls=records)


def run(collider, archive=l.ARCHIVE):
    base = collider.resolve() / "docs/LSS"
    get = l.native(archive, base)
    _, data = l.geometry(get)
    clocks = []
    for i in [l.A, l.H, l.B]:
        offset, _, _, _, row, _ = get(i)
        clocks.append(dict(offset=offset, acquired=row[22] == 1, hand=row[33],
                           exposure=list(unpack_from("<2H", bytes(row), 40))))
    result = json.loads(subprocess.check_output(
        ["node", l.HERE/"listeners.mjs", base, "--supplier"],
        input=json.dumps(data).encode()))
    cases = []
    for wait in (0, 1):
        for at_h in (4, 5):
            both = [x for x in result["orders"] if x["wait"] == wait and x["atH"] == at_h]
            l.require(sorted(x["coin"] for x in both) == [0, 1], "Missing collar outcome")
            p, q = [{k: v for k, v in x.items() if k != "coin"} for x in both]
            l.require(p == q and p.pop("weight") == 0.25, "Collar dependence")
            cases.append(dict(**p, probability=0.5))
    return dict(lead=79044661257994, run=l.RUN, release=l.RELEASE,
                manifest_sha256=l.MANIFEST, index_sha256=l.INDEX, block=l.BLOCK,
                engine=result["engine"], clocks=clocks, sites=data["sites"][:4],
                scope="Matched replicas. Wait counts field steps. No calibrated work or dwell phase.",
                cases=cases, separateWorkBench=meter_controls(collider.resolve()))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    text = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        l.require(text == (l.HERE/"supplier.json").read_text(), "Order comparison changed")
        print("Verified both orders, both collars, both weak returns and two wait settings.")
    else:
        print(text, end="")
