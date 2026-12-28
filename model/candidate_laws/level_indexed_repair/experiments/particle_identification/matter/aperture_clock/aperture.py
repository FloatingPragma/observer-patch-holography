"""Read the two aperture tickets and the separate outlet using only their own books."""

import gzip
import json
from pathlib import Path


def race(word, ascending):
    # Physical payer roster of the commissioned aperture 369.
    roster = [272, 328, 374] if ascending else [374, 328, 272]
    payers = [
        roster[(entry & 7) - 3] for entry in bytes.fromhex(word) if (entry & 7) >= 3
    ]
    if len(payers) < 2:
        return None
    assert sorted(payers) == [328, 374]
    return 1 if payers[0] == 328 else -1


def check():
    cases = json.loads(
        gzip.decompress(Path(__file__).with_name("books.json.gz").read_bytes())
    )
    for asc in (0, 1):
        for length in (0, 3, 7, 11):
            for beam in (0, 1):
                readings = []
                outlet_books = []
                for primer in ("other", "switch"):
                    books = cases[f"{asc}/{primer}/{length}/{beam}"]["settled"]
                    readings.append(race(books.get("369", ""), asc))
                    outlet_books.append(books.get("272", ""))
                expected = {3: [-1, -1], 7: [1, -1], 11: [1, 1]}
                assert readings == (
                    expected[length] if length and beam else [None, None]
                )
                visible = ("0301" if asc else "0401") if length and beam else ""
                assert outlet_books == [visible, visible]
    print("All 32 clock readings and paired outlet books agree with the forecast.")


if __name__ == "__main__":
    check()
