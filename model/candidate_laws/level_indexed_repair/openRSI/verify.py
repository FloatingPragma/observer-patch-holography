"""Recheck the OpenRSI results and related OpenWave measurements."""

import argparse
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def run(script, *args):
    print("Checking", script, flush=True)
    subprocess.run([sys.executable, "-B", str(HERE / script), *args], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="use archived payments")
    parser.add_argument("--prior", type=Path, help="public comparison inputs.csv")
    parser.add_argument("--export", type=Path, help="save expanded facets in a new folder")
    args = parser.parse_args()
    opts = ["--offline"] if args.offline else []
    if args.prior:
        opts.extend(["--prior", args.prior])
    with TemporaryDirectory() as tmp:
        out = args.export or Path(tmp) / "examples"
        run("cuts/verify.py", *opts, "--export", out)
        run("cuts/audit.py", out)
    run("rays/check.py")
    run("rays/panel.py")
    run("community/split.py")
    run("community/receiver.py")
    run("community/exterior.py")
    run("community/identify.py")
    run("community/path/check.py")
    if not args.offline:
        run("community/path/acquire.py")
    run("community/equatorial/geo.py")
    run("community/planes_chords.py")
    run("community/planes_pair.py")
    run("community/planes.py")
    run("community/bilocal.py")
    run("community/triples.py")
    run("community/order.py")
    run("measurement/check.py")
    run("measurement/clock/prepare.py")
    run("measurement/clock/effects.py")
    run("measurement/clock/public.py")
    run("clock/nested.py")
    run("clock/visibility.py")
    run("switch/field.py")
    run("switch/turn.py")
    run("clock/glue.py")
    run("switch/order.py")
    run("switch/routes.py")
    run("switch/threshold.py")
    run("measurement/clock/robustness.py")
    run("measurement/clock/five_visibility.py")
    run("measurement/clock/parity.py")
    run("modular_band/check.py")
    run("measurement/clock/disclosure.py")
    run("measurement/clock/refit.py")
    run("switch/oblique.py")
    run("switch/shape.py")
    run("switch/waits.py")
    run("measurement/clock/separate.py")
    run("measurement/clock/six.py")
    run("switch/beats.py")
    run("switch/recoil.py")
    run("switch/collision.py")
    run("measurement/clock/prefix.py")
    run("switch/centred.py")
    run("measurement/clock/mark/check.py")
    run("measurement/clock/mark/access.py")
    run("measurement/clock/compression.py")
    run("switch/branch.py")
    run("switch/volume.py")
    run("switch/loops.py")
    run("switch/gaps.py")
    run("switch/paths.py")
    run("switch/forecast.py")
    run("switch/returns.py")
    run("switch/ticks.py")
    if not args.offline:
        run("measurement/clock/mark/acquire.py")
        run("measurement/clock/mark/opening.py")
        run("measurement/clock/mark/other.py")
    run("measurement/clock/agreement.py")
    run("measurement/clock/choice.py")
    run("switch/ring.py")
    run("switch/grant.py")
    run("measurement/clock/exposure.py")
    run("measurement/clock/diagonal.py")
    run("../openwave/clock_response/paired/counter.py")
    run("../openwave/clock_response/paired/dimension.py")
    run("measurement/clock/joint.py")
    run("measurement/clock/reciprocity.py")
    run("relay/check.py")
    run("switch/race.py")
    run("switch/records.py")
    run("switch/contact.py", *([] if args.offline else ["--native"]))
    if not args.offline:
        run("switch/active.py")
    run("switch/graphs.py")
    run("switch/tidal.py")
    run("persistent/check.py")
    run("switch/selection.py")
    run("switch/drift.py")
    run("switch/common.py")
    run("switch/echo.py")
    run("../openwave/clock_response/paired/test_interval.py")
    run("../openwave/clock_response/paired/earlier.py")
    run("switch/gowdy.py")
    run("switch/relative.py", *([] if args.offline else ["--orders"]))
    run("switch/four.py")
    run("clock/shells.py")
    run("../openwave/clock_response/paired/replay.py")
    run("two_dates/bound.py")
    run("two_dates/records.py")
    run("memory/check.py")
    run("clock/test_clock.py")
    run("../openwave/clock_response/check.py")
    run("../openwave/clock_response/pause/read.py")
    run("../openwave/clock_response/pause/repeat/check.py")


if __name__ == "__main__":
    main()
