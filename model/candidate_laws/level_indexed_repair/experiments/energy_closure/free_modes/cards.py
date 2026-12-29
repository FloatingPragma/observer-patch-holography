"""Build the dispersion comparison from decoded observer intervals."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def build():
    result = run_path(str(HERE / "read.py"))["audit"]()

    def interval(arm, field):
        lo, hi = result[arm][field]
        # Round outwards at three decimals as on the evidence page.
        return (
            f"{(lo * 1000).__floor__() / 1000:.3f}–{(hi * 1000).__ceil__() / 1000:.3f}"
        )

    return {
        "id": "free-mode-dispersion",
        "rows": ["OW-30", "OW-31"],
        "title": "Does a fourth free chamber wave keep the same mass?",
        "preparation": "Remove central binding in the radial chamber, drive one spatial bin, then turn off the pump. Read the wavelength and temporal frequency of the same packet.",
        "scope": "The mounted kinetic operator and the phase and length standards are supplied. The shortest held wavelength spans 4.57 bins. Ordinary free repair still needs its own matter phase.",
        "frames": [
            {
                "label": "Find a wavelength",
                "substrate": "Admit localized pulses in eight narrow bands, then test a mixed preparation.",
                "observer": "Read the strongest sine grating and the share of the field it caught. Time the same field with two signed phase measurements after drive removal.",
                "clock": "Ada and Bea read the meter words on their own paid receipts. Frequency units come from the commissioned dwells.",
                "reading": "Eight narrow packets fill one spatial grating within the meter resolution. Mixing two modes saturates neither grating.",
                "values": [
                    {"label": "Accepted single-band trials", "value": "8 / 8"},
                    {"label": "Mixed-field peak share", "value": "½"},
                ],
            },
            {
                "label": "Withhold the fourth frequency",
                "substrate": "Use mode numbers 256, 768 and 1280 to calibrate a massive dispersion. Withhold mode 1792.",
                "observer": "Fit a common frequency offset and slope from the first three, then read the fourth frequency.",
                "clock": "The same phase and spatial rulers apply throughout.",
                "reading": "All compatible offsets and speeds predict a higher value than the fourth packet produces.",
                "values": [
                    {"label": "Predicted", "value": interval("free", "predicted")},
                    {"label": "Observed", "value": interval("free", "observed")},
                ],
            },
            {
                "label": "Try a known massive reference",
                "substrate": "Keep the packets, rulers and reader. Change the evolution to a specified massive reference for this control.",
                "observer": "Apply exactly the same held test without telling the reader the mass or clock offset.",
                "clock": "Use the same two signed dwells.",
                "reading": "The control passes. The four longest waves of the original chamber also agree with a massive approximation within resolution.",
                "values": [
                    {
                        "label": "Reference prediction",
                        "value": interval("standard", "predicted"),
                    },
                    {
                        "label": "Reference reading",
                        "value": interval("standard", "observed"),
                    },
                ],
            },
        ],
    }


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--write"])
    dest = HERE / "replay.json"
    deck = build()
    if sys.argv[1:]:
        dest.write_text(json.dumps(deck, indent=2, ensure_ascii=False) + "\n")
    assert json.loads(dest.read_text()) == deck
