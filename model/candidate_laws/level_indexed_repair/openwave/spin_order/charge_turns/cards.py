"""Build the charge-return comparison from its two verified observer archives."""
import argparse
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def build():
    reader = run_path(str(HERE / "check.py"))
    measurements = reader["local_work"]()
    reader["weak_doublet"]()
    error, other = reader["fifth_turn"]()
    destinations, lengths, witnesses = zip(*measurements)
    values = lambda sequence: ", ".join(map(str, sequence))
    return {
        "id": "charge-turns",
        "title": "What survives a half-turn?",
        "rows": ["OW-05", "OW-06", "OW-07"],
        "preparation": "On a complete Level 3 sphere, 129 pays 0. Four mounted guides end at the identity image of 0 or at its image under one of three spatial half-turns.",
        "scope": "The native observations test paid work and guide-dependent arrivals. The prediction for electric charge requires a charge assay and a calibrated turn on the same target.",
        "frames": [
            {
                "label": "Spend one task after each turn",
                "substrate": "Repeat each guide with the launch released, held, or replaced by one deposit at its destination.",
                "observer": "Each witness receives the destination’s payment and then a closing mark. Holding the launch leaves only the mark.",
                "clock": "The witness counts its first and second receipts. The destination can check whether it received anything before paying.",
                "reading": "All four launches buy one task. Directly funding the destination copies the witness’s whole record in every setting.",
                "values": [{"label": "Destinations", "value": values(destinations)},
                           {"label": "Guide transfers from 0", "value": values(lengths)},
                           {"label": "Witness stations", "value": values(witnesses)}],
            },
            {
                "label": "Ask what a charge meter would read",
                "substrate": "Conditional test: prepare a sharp negative charge and independently identify the three perpendicular half-turns.",
                "observer": "Bea would assay the charge after each turn and retain every outcome. The four work witnesses performed no electric assay.",
                "clock": "One readout after each operation on a fresh copy of the same preparation.",
                "reading": "For a spatial turn preserving charge, all three charged-return probabilities are one. On the installed weak doublet they are the three squared components of one unit vector.",
                "values": [{"label": "Sum for charge-preserving turns", "value": "3"},
                           {"label": "Sum for the weak doublet", "value": "1"}],
            },
            {
                "label": "Check five guide settings at one aperture",
                "substrate": "In the separate aperture archive, enroll the six offered paths at each power of a fivefold turn.",
                "observer": "2181 counts arrivals at its selected aperture under all five settings.",
                "clock": "Compare the five completed arrival windows on the receiver’s own records.",
                "reading": "The five fractions exclude one two-level response with the same physical rotation angle across this menu. A second angle assignment remains compatible.",
                "values": [{"label": "Hit fractions in turn order", "value": "1, 2/3, 1/3, 1/3, 2/3"},
                           {"label": "Minimum worst error in a fitted probability", "value": f"{error:.5f}"},
                           {"label": "Minimum other response in a mixture", "value": f"{100*other:.3f}%"}],
            },
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the source records.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate the archived viewer data.")
    body = json.dumps(build(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if parser.parse_args().write:
        path.write_text(body)
    elif path.read_text() != body:
        raise SystemExit(f"{path.name} differs from the verified evidence.")
