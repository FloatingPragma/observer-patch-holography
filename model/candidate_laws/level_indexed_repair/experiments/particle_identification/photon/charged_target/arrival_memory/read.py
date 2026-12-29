"""Check every physical payment, independently derive the page at the witness."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
A, B, T = OLD["A"], OLD["B"], OLD["T"]
W, MARK, CLOSE = 32676887, 2038, 32676882


def contacts(books, target_in):
    sent, received = Counter(), Counter()
    local = {}
    for u, word in books.items():
        tape = []
        near = OLD["neighbours"](u)
        inlet = target_in if u == T else OLD["inbound"](u)
        for byte in bytes.fromhex(word):
            door, bits = byte % 8, byte // 8
            assert door < 6
            if door < 3:
                v = near[door]
                sent[u, v, bits] += 1
                tape.append((True, v, bits))
            else:
                v = inlet[door - 3]
                received[v, u, bits] += 1
                tape.append((False, v, bits))
        local[u] = tape
    assert sent == received
    return local, sent


def audit():
    books = OLD["load"](HERE / "receipts.json.gz")
    old = OLD["load"](HERE.parent / "held.json.gz")[str(A)]["trials"]
    paths = {
        arm: OLD["path_of"](old[f"1/-1/{arm}"]["science"], 1940)
        for arm in ("flight", "miss")
    }
    flight = paths["flight"]
    assert (
        flight[-3:] == [A, T, W]
        and B not in flight
        and CLOSE not in flight
        and flight.count(MARK) == 1
    )
    roster = list(dict.fromkeys([*flight, B]))
    trials = {}
    expected_keys = {
        f"{mode}/{order}"
        for mode in ("optical", "unmarked", "shutter", "direct", "relay")
        for order in ("science-first", "pilot-first")
    } | {"optical/together/0", "optical/together/1", "dark", "preset"}
    assert books.keys() == expected_keys
    for key, trial in books.items():
        mode, *timing = key.split("/")
        order = timing[0] if timing else None
        source = {"relay": MARK, "direct": A}.get(mode, 1940)
        path = flight[:-1]
        if mode in ("direct", "relay"):
            path = path[path.index(source) :]
        elif mode == "shutter":
            path = paths["miss"]
        elif mode in ("dark", "preset"):
            path = []
        marks = {T: 2, W: 8, B: 4}
        if mode == "direct":
            marks[A] = 1
        elif mode == "preset":
            marks[T] = 7
        elif mode != "unmarked":
            marks[MARK] = 1
        assert {int(k): v for k, v in trial["marks"].items()} == marks
        before = [A, B, T, W]
        expected_funds = []
        issued = Counter()
        n = Counter()

        def admit(ids):
            expected_funds.append([ids, [n[u] for u in before]])

        def pay(u, v):
            issued[u, v, marks.get(u, 0)] += 1
            marks[v] = marks.get(v, 0) | marks.get(u, 0)
            n[v] += 1

        def along(sequence):
            for u, v in zip(sequence, sequence[1:]):
                pay(u, v)

        if mode == "preset":
            admit([T, T])
        elif mode == "dark":
            admit([B])
            pay(B, T)
        elif order == "together":
            admit([source])
            along(path[:-1])
            admit([B])
            assert n[A] == 1 and n[T] == 0
            for u in trial["target_in"]:
                if u in (A, B):
                    pay(u, T)
        elif order == "science-first":
            admit([source])
            along(path)
            admit([B])
            pay(B, T)
        else:
            admit([B])
            pay(B, T)
            admit([source])
            along(path)
        if mode == "preset" or n[T] == 2:
            pay(T, W)
        assert trial["admissions"] == expected_funds
        initial_priority = OLD["inbound"](T)
        assert trial["target_in"] == list(
            initial_priority[::-1] if key.endswith("/together/1") else initial_priority
        )
        raw = {u: w for u, w in zip(roster, trial["words"], strict=True) if w}
        local, actual = contacts(raw, trial["target_in"])
        assert actual == issued
        target_mask = 7 if mode == "preset" else 2
        pages = []
        date = 0
        deliveries = [v for outgoing, v, bits in local.get(T, []) if not outgoing]
        if len(deliveries) == 2:
            expect = (
                list(trial["target_in"])
                if order == "together"
                else [A, B]
                if order == "science-first"
                else [B, A]
            )
            assert deliveries == [v for v in expect if v in (A, B)]
        for outgoing, v, bits in local.get(T, []):
            if outgoing:
                assert v == W and bits == target_mask
                continue
            date += 1
            new = target_mask | bits
            if new != target_mask and new.bit_count() == 2:
                pages.append([new, T, date])
            target_mask = new
        assert trial["target"] == dict(
            credit=date, mask=target_mask, stock=1, pages=pages
        )
        assert trial["witness"] == dict(
            credit=n[W], mask=marks.get(W), stock=n[W], pages=pages if n[W] else []
        )
        close = trial["close"]
        _, closing = contacts(
            {int(u): s for u, s in close["words"].items()}, trial["target_in"]
        )
        assert closing == {(CLOSE, W, 0): 1}
        after = trial["witness"].copy()
        after["credit"] += 1
        after["stock"] += 1
        assert close["witness"] == after
        # The slot remains unchanged through W's positive closing contact.
        trials[key] = (
            raw.get(W, ""),
            close["witness"]["pages"],
            close["witness"]["credit"],
        )
    assert {
        k: trials[k]
        for k in (
            "optical/science-first",
            "optical/pilot-first",
            "optical/together/0",
            "optical/together/1",
            "preset",
        )
    } == {
        "optical/science-first": ("3d", [[3, T, 1]], 2),
        "optical/pilot-first": ("3d", [[6, T, 1]], 2),
        "optical/together/0": ("3d", [[6, T, 1]], 2),
        "optical/together/1": ("3d", [[3, T, 1]], 2),
        "preset": ("3d", [], 2),
    }
    for order in ("science-first", "pilot-first"):
        assert (
            trials["direct/" + order]
            == trials["relay/" + order]
            == trials["optical/" + order]
        )
        assert trials["shutter/" + order] == trials["dark"] == ("", [], 1)
    assert trials["unmarked/science-first"] == ("35", [[6, T, 2]], 2)
    assert trials["unmarked/pilot-first"] == ("35", [[6, T, 1]], 2)
    return trials


def replay_frame():
    trials = audit()

    def pair(key):
        code, _, credit = trials[key][1][0]
        marks = ", ".join(str(b) for b in (1, 2, 4) if code & b)
        return "{" + marks + "} at target credit " + str(credit)

    return {
        "label": "Which arrival changed the target's memory?",
        "evidence": "../../../../../../photon/charged_target/arrival_memory/README.md",
        "substrate": "1940 launches its marked pulse and a separate neighbour pays a pilot. The target starts vacant, receives both and makes one ordinary payment to a witness.",
        "observer": "32676887 receives the same ticket in both orders. It reads which two marks met first at 32676884 from that target's delivered page.",
        "clock": "Both pages originate on the target’s first credit and reach the witness on its first credit. A separate payer closes the reading on the witness’s second credit.",
        "reading": "Swapping the two arrivals changes the retained target record. A local substitute reproduces it. The result resolves contact order; the incoming carrier frequency and uptake of a physical transition energy remain open.",
        "values": [
            {"label": "Optical arrival first", "value": pair("optical/science-first")},
            {"label": "Pilot arrival first", "value": pair("optical/pilot-first")},
            {
                "label": "Same witness ticket with the target preset",
                "value": "No target page",
            },
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit())
