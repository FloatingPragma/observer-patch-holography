"""Count independent electric-parity calibrations needed on the Level 0 donor roster."""

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DONORS = (
    HERE.parents[1]
    / "local_service/screening/neutral_field/probe/fixed_sites/blind_meter/donors"
)


def bit(mask, signature):
    return (mask & signature).bit_count() % 2


def main():
    data = json.loads((DONORS / "readings.json").read_bytes())
    words = {r["donor"]: r["word"] for r in data["sources"]}
    assert len(words) == 39 and words.pop(None) == 0
    reference = (22, 28, 26, 30)
    candidates = [
        mask for mask in range(1 << 10) if all(bit(mask, words[s]) for s in reference)
    ]
    assert len(candidates) == 64
    probes = (0, 1, 2, 3, 4, 5)

    def code(mask):
        return tuple(bit(mask, words[s]) for s in probes)

    assert len({code(mask) for mask in candidates}) == 64
    selected = (1 << 2) | (1 << 4)
    assert selected in candidates and code(selected) == (0, 0, 1, 1, 1, 1)
    # Check the held donor signatures for every surviving calibration.
    for mask in candidates:
        assert not any(bit(mask, words[s]) for s in (33, 35, 37))
    print(
        "The four odd standards leave 64 calibrations. Donors 0–5 distinguish all 64."
    )
    print("Parity selected in the original assay predicts 0,0,1,1,1,1 on those donors.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
