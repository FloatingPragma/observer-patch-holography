"""Check one flat rest chart against the selected cuts and other earlier receipts."""

import gzip
import json
from pathlib import Path


def cone_mask(chart, station, credit):
    when = station["offset"] + credit
    mask = 0
    for i, (emit, *source) in enumerate(chart["sources"]):
        squared_distance = sum((p - q) ** 2 for p, q in zip(source, station["x"]))
        if when >= emit and (when - emit) ** 2 >= squared_distance:
            mask |= 1 << i
    return mask


def audit():
    here = Path(__file__).resolve().parent
    chart = json.loads((here / "clock-chart.json").read_bytes())
    books = json.loads(gzip.decompress((here / "collector-books.json.gz").read_bytes()))
    receipts, enrolled = {}, set()
    for case in books["cases"]:
        who = str(case["reporter"])
        credit = mask = 0
        for word in bytes.fromhex(case["original"]):
            if word % 8 >= 3:
                credit += 1
                mask |= word >> 3
                key = (who, credit)
                assert receipts.setdefault(key, mask) == mask
        enrolled.add(key)
    positions = {tuple(home["x"]) for home in chart["homes"].values()}
    assert len(positions) == len(chart["homes"]) == 25
    assert positions.isdisjoint(tuple(s[1:]) for s in chart["sources"])
    compared, mismatched = set(), []
    for (who, credit), mask in receipts.items():
        fitted = cone_mask(chart, chart["homes"][who], credit)
        if (who, credit) in enrolled:
            assert fitted == mask
            compared.add(mask)
        elif fitted != mask:
            mismatched.append((int(who), credit, mask, fitted))
    assert compared == set(range(32))
    assert mismatched
    count = len(receipts) - len(enrolled)
    print(
        f"At unit proper time per native credit: all {len(enrolled)} selected masks, "
        f"{len(positions)} distinct stationary reporters."
    )
    print(
        f"Earlier receipts outside selection: {count - len(mismatched)}/{count} masks agree."
    )
    print(
        "First disagreement (home, local credit, observed mask, fitted mask):",
        min(mismatched),
    )


if __name__ == "__main__":
    audit()
