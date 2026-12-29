"""Generate a short work-to-lines replay from the measured operator bounds."""

from math import ceil, floor
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent


def value(label, reading):
    return {"label": label, "value": str(reading)}


def interval(bounds):
    a, b = bounds
    return f"{floor(10000 * a) / 10000:.4f}–{ceil(10000 * b) / 10000:.4f}"


def build():
    result = run_path(str(HERE / "read.py"))["audit"]()
    a, b = result["A/202"], result["B/202"]
    return dict(
        id="local-work-optical-lines",
        title="Can local work predict the next two optical lines?",
        rows=["OW-31"],
        preparation="Survey every radial bin and adjacent pair in two finite chambers. Ada and Bea receive the work readings separately from the optical scans.",
        scope="The reader infers every local potential and bond from work. The radial architecture, dipole and frequency standard are mounted instruments. Binding by ordinary repair remains open.",
        frames=[
            dict(
                label="Measure every local term",
                substrate="On each of 4,095 bins in the s and p sectors, prepare a local packet. On each neighbouring pair, prepare packets with equal and opposite relative signs.",
                observer="Ada reads the site energies and takes half the difference of the two pair energies to measure each bond. Bea repeats the reconstruction.",
                clock="The signed work meter uses two commissioned dwells. Each observer receives its own dated report.",
                reading="Finite matrix bounds now enclose the allowed levels without an optical fit or a radial force formula.",
                values=[
                    value("Independent site energies", 8190),
                    value("Independent bonds", 8188),
                ],
            ),
            dict(
                label="Open the first spectrum",
                substrate="Relax one localized s input. Pass its normalized dipole output through the same absorber at 615 frequencies.",
                observer="Using only earlier work readings, Ada brackets the two lowest transitions. She then opens the spectrum and reads its first two peaks.",
                clock="The optical frequencies use the chamber dwell standard. The reports arrive on local receipt clocks.",
                reading="Both held peaks fall in their predicted intervals. The work reader uses neither peak to set its scale.",
                values=[
                    value(
                        "Predicted first / second",
                        f"{interval(a['gaps'][0])} / {interval(a['gaps'][1])}",
                    ),
                    value(
                        "Observed peaks",
                        f"{float(a['peaks'][0][0]):.5f} / {float(a['peaks'][1][0]):.5f}",
                    ),
                ],
            ),
            dict(
                label="Change the radial source",
                substrate="Raise the outer radial energy and repeat the local survey. The reader receives no description of the change.",
                observer="The new survey predicts two different gaps. The measured optical power requires a positive weight on each identified level.",
                clock="The same dwell and spatial instruments are used on the two preparations.",
                reading="The second chamber agrees with its own forecast. Swapping the two spectra fails both ordered-line comparisons.",
                values=[
                    value(
                        "New first / second forecast",
                        f"{interval(b['gaps'][0])} / {interval(b['gaps'][1])}",
                    ),
                    value(
                        "Observed peaks",
                        f"{float(b['peaks'][0][0]):.5f} / {float(b['peaks'][1][0]):.5f}",
                    ),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Use assertions; --write refreshes the replay.")
    raw = json.dumps(build(), ensure_ascii=False, indent=2) + "\n"
    dest = HERE / "replay.json"
    if sys.argv[1:]:
        dest.write_text(raw)
    assert dest.read_text() == raw
