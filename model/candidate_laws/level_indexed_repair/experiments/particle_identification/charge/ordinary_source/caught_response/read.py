"""Read both ends of every reversal and price the held deposit on its receiver's book."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOCAL = run_path(str(HERE.parent / "read.py"))
TARGET, RELAY, FAR = 1574, 1573, 834


def check_trial(trial, hands, keep, setting):
    stocks = defaultdict(lambda: 1)
    stocks[TARGET] += int(keep)
    expected = defaultdict(list)
    cue = 0
    bill = []
    next_hand = hands.copy()
    transfers = []
    fixed_grants = [FAR, FAR] + {
        "forward": [RELAY, RELAY],
        "backward": [FAR, FAR],
        "idle": [RELAY, FAR],
    }[setting]
    assert [
        a[1] for a in trial["actions"] if a[0] == "grant" and a[1] != TARGET
    ] == fixed_grants
    for kind, u, *receivers in trial["actions"]:
        if kind == "grant":
            stocks[u] += 1
            if u == TARGET:
                assert cue == 1
                bill.append(1)
            continue
        if kind == "refused":
            assert u == TARGET and stocks[u] == 1 and cue == 0
            cue = 1
            continue
        assert kind == "paid" and stocks[u] >= 2
        (v,) = receivers
        if u == RELAY and len(transfers) == (2 if setting == "idle" else 3):
            assert stocks[RELAY] == stocks[FAR] == 2
        side = next_hand[u]
        assert LOCAL["contacts"](u)[side] == v
        priority = sorted(k for k in LOCAL["contacts"](v) if not LOCAL["drains"](5, k))
        expected[u].append(31 * 8 + side)
        expected[v].append(31 * 8 + 3 + priority.index(u))
        next_hand[u] = (side + 1) % 3
        stocks[u] -= 1
        stocks[v] += 1
        transfers.append((u, v))
        if u == TARGET:
            if not cue:
                bill.append(0)
            cue = 0
    assert cue == 0 and len(bill) == 3
    pages = {str(u): bytes(word).hex() for u, word in expected.items()}
    assert pages == trial["pages"]
    assert transfers[:2] == [(FAR, 857), (FAR, 839)]
    switch = {"forward": [(RELAY, FAR)], "backward": [(FAR, RELAY)], "idle": []}
    relay_job = (RELAY, TARGET if setting == "forward" else FAR)
    assert transfers[2:-3] == switch[setting] + [relay_job]
    assert transfers[-3:] == [(TARGET, u) for u in (RELAY, 1569, 1571)]
    return sum(bill)


def main():
    record = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    archive = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    serial = run_path(str(HERE.parent / "far_flight.py"))["LAB"]
    packet = json.loads(
        gzip.decompress((serial["HERE"] / "flights.json.gz").read_bytes())
    )
    start = serial["unpack"](packet, "start", "<i")
    q = LOCAL["METER"]["weights"]()
    signs = {"original": (1, 0), "same": (1, 0), "opposite": (2, 0), "zero": (0, 0)}
    assert set(record) == signs.keys()
    canonical = record["original"]["trials"]
    for name, sign in signs.items():
        arm = archive["arms"][name]
        path, dates, *_ = LOCAL["flight"](arm, q)
        stop = record[name]["cut"]
        assert path[stop - 1 : stop + 1] == [1571, TARGET]
        assert record[name]["receipt"] == list(dates[stop - 1]) == [2322, 2320]
        assert LOCAL["vector"](q, path[0]) == sign
        assert LOCAL["vector"](q, TARGET) == (1, 0)
        # The independent original reader also reconstructs the label just
        # from paid doors after full clearance on the unarrested sibling.
        issued = Counter(path[:stop])
        visits = Counter(path[:stop]) + Counter(path[1 : stop + 1])
        common = {
            1574: "fc",
            1573: "fdfa",
            1571: "fcf9",
            834: "",
            839: "",
            857: "",
            1569: "",
        }
        for u, expected in common.items():
            local = arm["books"].get(str(u), [None, None, None, ""])[3]
            assert bytes.fromhex(local)[: visits[u]].hex() == expected
        hands = {u: (start[u] + issued[u]) % 3 for u in (TARGET, RELAY, FAR)}
        assert record[name]["trials"] == canonical
        prices = {}
        for mode, keep in (("retained", True), ("parked", False)):
            prices[mode] = [
                check_trial(canonical[mode][s], hands, keep, s)
                for s in ("forward", "backward", "idle")
            ]
        assert prices == {"retained": [1, 2, 2], "parked": [2, 3, 3]}
        assert all(
            canonical["retained"][s]["pages"] == canonical["parked"][s]["pages"]
            for s in ("forward", "backward", "idle")
        )
        print("Donor", path[0], "source", sign, "arrival", stop, prices)
    print(
        "Forward minus backward after subtracting the parked control: 0 for every donor."
    )


if __name__ == "__main__":
    assert __debug__
    main()
