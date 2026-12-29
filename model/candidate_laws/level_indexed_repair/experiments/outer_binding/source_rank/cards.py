"""Generate the source-rank replay from the measured work enclosures."""

import json
from math import floor
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def build():
    a = run_path(str(HERE / "read.py"))["audit"]()

    def value(label, v):
        return {"label": label, "value": str(v)}

    return dict(
        id="binding-source-rank",
        rows=["OW-31"],
        title="How many preparations does one binding source change?",
        preparation="Switch the chamber binding on and off. Compare seven single-bin preparations and four relative phases for every pair on two independently received books.",
        scope="The measured work tests a shared Hermitian response on these mounted apertures. Relating it to the effective interaction produced by a native repair source remains open.",
        frames=[
            dict(
                label="A single source mode imitates seven prices",
                substrate="Compare the radial binding with a nonlocal rank-one source tuned to the same seven single-bin work readings.",
                observer="Ada and Bea compare each bin with the same unbound reference. Their local work differences cannot distinguish the two sources at this precision.",
                clock="The sensor uses two calibrated chamber dwells. Each observer separately dates the reports on its paid receipt clock.",
                reading="An apparent work change at every site can still be the response of only one mode.",
                values=[
                    value("Single-bin comparisons", 7),
                    value("Largest difference", "<0.000326"),
                ],
            ),
            dict(
                label="Interfere each pair of bins",
                substrate="Apply opposite signs and opposite quarter turns to each of 21 equally weighted pairs.",
                observer="The work differences give real and imaginary cross terms. The nonlocal source has a large cross response where the original source has none resolved.",
                clock="All preparations use the same two work dwells and the original phase orientation.",
                reading="An explicit rank-one operator fits all 91 contrasts on its control mounting. The original binding has seven separated work eigenvalues in the observed subspace.",
                values=[
                    value(
                        "Largest resolved cross contrast", f"{float(a['contrast']):.4f}"
                    ),
                    value("Separated eigenvalue intervals", len(a["bands"])),
                ],
            ),
            dict(
                label="Allow any common energy zero",
                substrate="Apply one arbitrary scalar shift to the entire measured source difference.",
                observer="The seven intervals enclose distinct values. At most one can be removed by a change of the common reference.",
                clock="This comparison uses only the work contrasts already read by both observers.",
                reading="Any compatible source operator changes at least six independent directions beyond a common energy shift. A single localized source could produce such an extended effective interaction.",
                values=[
                    value("Minimum shifted rank", 6),
                    value(
                        "Smallest certified separation",
                        f"> {floor(a['min_gap'] * 100000) / 100000:.5f}",
                    ),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Enable assertions. --write generates the replay.")
    data = build()
    dest = HERE / "replay.json"
    if sys.argv[1:]:
        dest.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n")
    assert json.loads(dest.read_text()) == data
