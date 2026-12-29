"""Check two crossed gaps with matching incoming doors on releases 15 and 27."""

from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BRIDGE = runpy.run_path(str(HERE.parent / "read.py"))
CASES = {
    15: [(26, 1916, (13, 0, 646)), (13, 1935, (24, 0, 654)),
         (13, 1936, (4, 0, 642)), (26, 1917, (45, 2, 646))],
    27: [(13, 1952, (24, 0, 658)), (26, 1940, (13, 0, 652)),
         (26, 1941, (45, 2, 652)), (13, 1953, (4, 0, 647))],
}


def gap_words(flights, home, initial_credit, first):
    """Include the two dated receipts and every local word in between."""
    words = b"".join(bytes.fromhex(raw.get(str(home), "")) for raw in flights)
    receipts = [i for i, word in enumerate(words) if word & 7 >= 3]
    index = first - initial_credit - 1
    start, end = receipts[index : index + 2]
    return words[start : end + 1]


def verify():
    sites, flights, _, _, _ = BRIDGE["source"]()
    reader = BRIDGE["READER"]["Reader"](sites)
    panels = {}
    for grant, raw in enumerate(flights[:max(CASES)], 1):
        _, legs = reader.read(raw, 47)
        if grant not in CASES:
            continue
        receipts = [
            (receipt[0], receipt[2], ticket)
            for ticket, _, receipt in legs if receipt
        ]
        selected = CASES[grant]
        positions = [receipts.index(event) for event in selected]
        # The same single freely paid flight crosses both clocks between
        # the outer receipts. These comparisons use no order across grants.
        assert positions == sorted(set(positions))
        for start, stop in ((selected[0], selected[3]), (selected[1], selected[2])):
            home, first, launch = start
            assert stop[0] == home and stop[1] == first + 1
            words = gap_words(flights[:grant], home, sites[home]["credit"], first)
            donors = [sites[home]["priority"][(word & 7) - 3]
                      for word in (words[0], words[-1])]
            assert donors == [launch[0], stop[2][0]]
            panels[grant, home] = words.hex()
    assert panels == {
        (15, 26): "fdf8fc", (15, 13): "fcf9fd",
        (27, 26): "fdf8fc", (27, 13): "fcf8fd",
    }
    print("Grant 15: 26's 1916–1917 encloses 13's 1935–1936.")
    print("Grant 27: 13's 1952–1953 encloses 26's 1940–1941.")
    print("Complete compact windows, grant 15 then 27:", panels)
    return panels


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify()
