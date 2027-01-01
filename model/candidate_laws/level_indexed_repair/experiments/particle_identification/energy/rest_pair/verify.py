"""Cold checks of work, clocks and reset. Optional native replay from scratch."""

import argparse
import json
from pathlib import Path
from runpy import run_path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def controls():
    test = run_path(str(HERE / "reset.py"))
    for change in ("missing", "extra", "door"):
        data = test["load"](HERE / "reset.json.gz")
        pair = data[0]["tests"]["flight"]["AB"]
        if change == "missing":
            del pair["tests"][0][1]["32674305"]
        if change == "extra":
            pair["tests"][0][2][""]["32674317"] += "04"
        if change == "door":
            pair["first"]["32676894"][1] = 0
        try:
            test["verify"](data)
        except AssertionError:
            continue
        raise AssertionError(f"Reader accepted {change} corruption")
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "rest-pair" and deck["rows"] == ["OW-02"]
    assert [[x["value"] for x in f["values"]] for f in deck["frames"]] == [
        ["1", "2", "6 contacts"],
        ["2", "1", "511 keV"],
        ["1", "0", "1,022 keV"],
        ["7", "6", "5"],
    ]
    print(
        "Rejected missing witness, extra transfer and changed door. Replay values checked."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--native", action="store_true", help="repeat all native acquisitions too"
    )
    group.add_argument(
        "--native-only",
        action="store_true",
        help="repeat acquisitions after the cold suite",
    )
    options = parser.parse_args()
    if not options.native_only:
        for script in (
            "read.py",
            "partition/read.py",
            "endpoint.py",
            "reset.py",
            "standard.py",
            "spectrum.py",
            "optical_x/read.py",
            "optical_x/phase.py",
            "optical_x/secondary/read.py",
            "optical_x/coast/read.py",
            "optical_x/impulse/read.py",
        ):
            run_path(str(HERE / script), run_name="__main__")
        subprocess.run([sys.executable, "-IBS", str(HERE / "history.py")], check=True)
        controls()
    if options.native_only or options.native:
        subprocess.run([sys.executable, "-IB", str(HERE / "history.py"), "--native"], check=True)
        subprocess.run([sys.executable, "-IB", str(HERE / "partition/acquire.py")], check=True)
        for setting in (
            "",
            "--paid",
            "--balance",
            "--shared",
            "--reset",
            "--standard",
            "--follow",
        ):
            subprocess.run(
                [sys.executable, "-IB", str(HERE / "acquire.py"), *setting.split()],
                check=True,
            )
        subprocess.run([sys.executable, "-IB", str(HERE / "optical_x/capture.py")], check=True)
        subprocess.run(
            [sys.executable, "-IB", str(HERE / "optical_x/phase.py"), "--native"],
            check=True,
        )
        subprocess.run(
            [sys.executable, "-IB", str(HERE / "optical_x/secondary/acquire.py")],
            check=True,
        )
        subprocess.run(
            [sys.executable, "-IB", str(HERE / "optical_x/coast/acquire.py")],
            check=True,
        )
        subprocess.run(
            [sys.executable, "-IB", str(HERE / "optical_x/impulse/acquire.py")],
            check=True,
        )
