"""Rebuild the frequency-selected spatial-energy replay from both observers' books."""

import argparse
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def value(label, number):
    return {"label": label, "value": str(number)}


def build():
    gaps, net, weighted, power, contrast, _, altered = runpy.run_path(
        str(HERE / "read.py")
    )["audit"]()
    return {
        "id": "frequency-selected-orbitals",
        "title": "Does changing one drive prepare a different orbital?",
        "rows": ["OW-31"],
        "preparation": "Start the mounted chamber with a local p input at radial bin 32. Relax it, apply the same dipole drive at a red-calibrated frequency, then read its radial phases and spatial energy.",
        "scope": "The radial interaction, coherent pump and sensors are mounted. A freely bound pair and the work delivered by a single absorbed quantum still need independent measurements on ordinary repair.",
        "frames": [
            {
                "label": "Tune the drive",
                "substrate": "Change only the pump frequency. An unselected radial packet enters the same s and d channels. Phase comparisons use taps at bins 8, 56, 160 and 320.",
                "observer": "Ada and Bea decode positive, negative, positive, positive on red and positive, negative, positive, negative on the next band.",
                "clock": "Both observers read signed converter words on their own payment clocks.",
                "reading": "The same prepared source gives two different spatial patterns without specifying either output eigenmode.",
                "values": [
                    value(
                        "Red transmitted norm squared", f"{float(power['red'][0]):.5f}"
                    ),
                    value(
                        "Higher transmitted norm squared",
                        f"{float(power['higher'][0]):.5f}",
                    ),
                ],
            },
            {
                "label": "Compare four with five",
                "substrate": "Use spatial gradients and radial populations with the earlier impulse calibration to infer each excitation energy. Read the incoming normalization separately.",
                "observer": "Four normalized higher-band outputs carry more excitation energy than five red. Red transmits more per applied drive.",
                "clock": "Each lab dates completion of the spatial and transmission readings on its own book.",
                "reading": "For four higher-frequency drives versus five red drives, weighting by transmitted norm reverses the ordering.",
                "values": [
                    value(
                        "4 higher minus 5 red, normalized",
                        f"{float(net[0]):+.5f} to {float(net[1]):+.5f}",
                    ),
                    value(
                        "With incident normalization",
                        f"{float(weighted[0]):+.5f} to {float(weighted[1]):+.5f}",
                    ),
                ],
            },
            {
                "label": "Exchange two apertures",
                "substrate": "Reverse only the input phase of d at the higher frequency. Then repeat the original frequencies on a chamber with its outer potential raised.",
                "observer": "The complementary apertures exchange readings at all four radii. The altered chamber yields much less at the original pump settings.",
                "clock": "The separately funded exposures use the same commissioning and local sampling orders.",
                "reading": "An incoherent s/d mixture would preserve both aperture readings. The coherent mounted response predicts their exchange.",
                "values": [
                    value(
                        "Bin 320 aperture difference before / after",
                        f"{contrast[-1]:+,} / {-contrast[-1]:+,}",
                    ),
                    value(
                        "Altered tail, red / higher codes",
                        f"{altered['red']} / {altered['higher']}",
                    ),
                ],
            },
        ],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    deck = build()
    path = HERE / "replay.json"
    if args.check:
        assert deck == json.loads(path.read_bytes())
    else:
        path.write_text(json.dumps(deck, ensure_ascii=False, indent=2) + "\n")
