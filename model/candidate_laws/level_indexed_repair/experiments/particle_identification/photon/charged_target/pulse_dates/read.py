"""Verify the target's first-pair date, the witness's original and every paid task."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
A, B, T = OLD["A"], OLD["B"], OLD["T"]
W, H, PARK = 32676887, 32676894, 32676874
TRAINS = {
    "two": (0, 2, 4, 6),
    "three": (0, 3, 6, 9),
    "four": (0, 4, 8, 12),
    "irregular": (0, 1, 5, 10),
}
PHYSICAL = OLD["neighbours"]
INBOUND = OLD["inbound"]


def opening(origin, wmark, path):
    region = {A, B, T, W, H, PARK}
    for u in (A, B, T, H):
        region.update(PHYSICAL(u))
    route = {u: i for i, u in enumerate(path[:-1])}
    data = {}
    for u in region:
        stock, hand, mask, date = 1, 0, {T: 1, H: 2, W: wmark}.get(u, 0), 0
        if u in route:
            hand = PHYSICAL(u).index(path[route[u] + 1])
        if u == H:
            hand = PHYSICAL(H).index(B)
        if u == B:
            hand = PHYSICAL(B).index(T)
        if u == T:
            hand = PHYSICAL(T).index(W)
        if origin == "flight" and u in route and u != T:
            hand = (hand + 1) % 3
            date = int(u != 1940)
        elif origin == "local" and u == A:
            hand = (hand + 1) % 3
        if origin != "quiet" and u == T:
            stock, date = 2, 1
        data[u] = [stock, hand, mask, date]
    return data


def check_trial(row, name, origin, k, wmark, path):
    bins = TRAINS.get(name, ())
    initial = opening(origin, wmark, path)
    assert {int(u): v for u, v in row["initial"].items()} == initial
    funds = {B: 39, H: 1}
    if bins:
        funds[A] = 9
    else:
        funds[PARK] = 6 if name == "endowment" else 10
        if name == "endowment":
            funds[T] = 4
    assert {int(u): n for u, n in row["funds"].items()} == funds
    stock, hand, mask, credit = (
        {u: data[i] for u, data in initial.items()} for i in range(4)
    )
    for u, n in funds.items():
        stock[u] += n
    words = {u: bytearray() for u in stock}
    original = dict.fromkeys(stock)

    def pay(u):
        assert stock[u] >= 2
        hand_index = hand[u]
        v = PHYSICAL(u)[hand_index]
        sent = mask[u]
        words[u].append(8 * sent + hand_index)
        words[v].append(8 * sent + 3 + INBOUND(v).index(u))
        stock[u] -= 1
        stock[v] += 1
        hand[u] = (hand_index + 1) % 3
        credit[v] += 1
        merged = mask[v] | sent
        if merged != mask[v] and merged == 3:
            assert original[v] is None
            original[v] = [v, credit[v]]
        if original[v] is None:
            original[v] = original[u]
        mask[v] = merged

    for tick in range(1, 14):
        if tick == k:
            pay(H)
        for _ in range(3):
            pay(B)
        if tick in bins:
            for _ in range(3):
                pay(A)
    assert not words[W] and not any(x % 8 < 3 for x in words[T])
    pay(T)
    date = k + sum(i < k for i in bins)
    assert original[T] == [T, date]
    assert original[W] == ([T, date] if wmark else [W, 1])
    assert bytes(words[W]) == bytes([0x1D])
    assert row["report"] == {
        "target": original[T],
        "witness": original[W],
        "word": 0x1D,
    }
    count = 0
    while stock[T] >= 2:
        pay(T)
        count += 1
    assert (
        row["refused"]
        and stock[T] == 1
        and count == row["paidAfterReport"] == (12 if name == "dark" else 16)
    )
    assert row["words"] == {str(u): s.hex() for u, s in words.items()}
    return row["report"]["witness"][1]


def audit():
    rows = OLD["load"](HERE / "receipts.json.gz")
    held = OLD["load"](HERE.parent / "held.json.gz")[str(A)]["trials"]["1/-1/flight"][
        "science"
    ]
    path = OLD["path_of"](held, 1940)
    assert path[-3:] == [A, T, W] and not {W, H, B, T}.intersection(path[:-2])
    expected = {
        f"{n}/{o}/{k}/4"
        for n in TRAINS
        for o in ("flight", "local")
        for k in (range(1, 14) if o == "local" else (6, 8))
    }
    expected.update(f"{n}/quiet/{k}/4" for n in ("dark", "endowment") for k in (6, 8))
    expected.add("three/local/8/0")
    assert len(rows) == 65 and rows.keys() == expected
    dates = {}
    for key, row in rows.items():
        name, origin, index, mark = key.split("/")
        dates[key] = check_trial(row, name, origin, int(index), int(mark), path)
    windows = {}
    for name, bins in TRAINS.items():
        series = [0] + [dates[f"{name}/local/{k}/4"] for k in range(1, 14)]
        counts = Counter({k: series[k + 1] - series[k] - 1 for k in range(13)})
        assert +counts == Counter(bins) and min(counts.values()) >= 0
        windows[name] = (series[6], series[8])
        for k in (6, 8):
            assert (
                rows[f"{name}/flight/{k}/4"]["words"]
                == rows[f"{name}/local/{k}/4"]["words"]
            )
            assert dates[f"{name}/flight/{k}/4"] == series[k]
    assert windows == {
        "two": (9, 12),
        "three": (8, 11),
        "four": (8, 10),
        "irregular": (9, 11),
    }
    assert all(
        len({dates[f"{name}/local/{k}/4"] for name in TRAINS}) < 4 for k in range(1, 14)
    )
    for c in ("dark", "endowment"):
        assert tuple(dates[f"{c}/quiet/{k}/4"] for k in (6, 8)) == (6, 8)
    return windows


def replay_frame():
    windows = audit()

    def show(name):
        return ", ".join(map(str, windows[name]))

    return {
        "label": "Read two target dates after a four-pulse train",
        "evidence": "../../../../../../photon/charged_target/pulse_dates/README.md",
        "substrate": "Time a reference marker on the sixth or eighth reference payment. Hold the target's service until all four signal pulses and thirteen references have arrived, then let it pay the witness.",
        "observer": "32676887 reads one payment and the original date recorded by 32676884. Two separately repeated settings distinguish four arrival patterns; no single setting identifies all four.",
        "clock": "Target dates count receipts there. The witness reads the target’s original on its own first credit. The train spacing counts reference payments, independently of elapsed time.",
        "reading": "The witness recovers when the drive arrived. Each train funds the same sixteen later tasks. A four-unit endowment funds those tasks too. The incident carrier frequency and energy uptake remain open.",
        "values": [
            {
                "label": "Pulse spacing 2, dates at markers 6 and 8",
                "value": show("two"),
            },
            {
                "label": "Spacing 3 / spacing 4",
                "value": show("three") + " / " + show("four"),
            },
            {"label": "Irregular spacing", "value": show("irregular")},
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit())
