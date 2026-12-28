"""Decode the two earlier spectral standards and all new receiver decisions."""

import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
SHORT = LAW / "openwave/recoil_comparison/port_tracks/short_control"
ENERGY = HERE.parents[1] / "energy"
C, W, ALT, P = 4147, 4684, 4697, 4156


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def main():
    packet = archive(HERE / "books.json.gz")
    direct = archive(SHORT / "books.json.gz")
    tracks = runpy.run_path(str(SHORT.parent / "read.py"))
    paths = {
        "A": [4129, 4134, 4133, 4156, 4147],
        "B": [4156, 4159, 4156, 4147],
        "C": [4154, 4159, 4156, 4147],
        "local": [4159, 4156, 4147],
        "blank": [],
    }
    decode = runpy.run_path(str(ENERGY / "dwell/read.py"))["chamber"].decode
    exposures = json.loads((ENERGY / "dwell/dwell-books.json").read_bytes())[
        "exposures"
    ]
    for label, value in packet["standards"].items():
        old = exposures[label]["acquisition"]["books"]
        for receiver in ("Ada", "Bea"):
            assert decode(old[receiver]) == [value]
    assert packet["standards"] == {"one": -3906502, "two": 1625678}
    assert len(packet["shots"]) == 22
    for key, row in packet["shots"].items():
        priority, preparation, name = key.split("/", 2)
        original = direct[priority]
        roster = original["roster"].copy()
        if preparation == "preset":
            assert (
                row["primer"] == {}
                and row["flight"] == original["trials"][name]["flight"]
            )
        else:
            doors = [4149, 4159, 4139]
            roster["4154"] = [doors, sorted(doors, reverse=priority == "reversed")]
            assert tracks["follow"](row["primer"], roster)[0] == [
                4154 if name == "B" else 4156,
                4159,
            ]
            path = (
                tracks["follow"](row["flight"], roster, row["primer"])[0]
                if row["flight"]
                else []
            )
            assert path == paths[name]
        state = row["receiver"]
        hit = str(C) in row["flight"]
        word = bytes.fromhex(state["words"])
        assert state["words"] == row["flight"].get(str(C), "")
        side = 2 if preparation == "preset" and name.startswith("A/") else 1
        assert state["offer"] == state["ack"] == state["pages"] == [0] * 10
        if hit:
            assert word[0] % 8 == 3 + roster[str(C)][1].index(P) and len(word) == 1
            assert state["dates"] == [1] and state["direct"] == [1, 0, 0, 0, 0, 0]
            assert state["known"] == [1, 1] and state["mask"] == word[0] >> 3
            # Independent reconstruction: the first local outgoing door in
            # the payer's own original notebook, including any earlier primer.
            tape = bytes.fromhex(row["primer"].get(str(P), "") + row["flight"][str(P)])
            assert next(w % 8 for w in tape if w % 8 < 3) == side
            assert state["first"] == [0, side + 1, 0, 0]
        else:
            assert name in ("dark", "direct", "blank") and state["first"] == [0] * 4
        for setting, books in row["reporting"].items():
            receipt = bytes.fromhex(books[str(W)])
            assert len(receipt) == 1 and receipt[0] % 8 >= 3
            payer = roster[str(W)][1][receipt[0] % 8 - 3]
            positive = (
                side == 2 if setting == "first" else packet["standards"][setting] > 0
            )
            assert payer == (C if hit and positive else ALT)
            assert set(books) == {str(payer), str(W)}
            issue = bytes.fromhex(books[str(payer)])
            assert len(issue) == 1 and issue[0] % 8 == (2 if payer == C else 0)
            assert issue[0] >> 3 == receipt[0] >> 3
    for priority in direct:

        def get(key):
            return packet["shots"][f"{priority}/{key}"]["receiver"]

        one, two = get("preset/A/0"), get("preset/B/0")
        assert {k for k in one if one[k] != two[k]} == {"first"}
        assert (
            get("paid/A") == get("paid/B") == get("paid/C") == get("paid/local") == two
        )
    print("22 archived flights and controls matched. 66 new reports at 4684.")
    print("First-door reading differs on preset A/B and agrees on held paid A/B/C.")
    print(
        "Two independently decoded chamber standards give opposite reports on every arrival."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
