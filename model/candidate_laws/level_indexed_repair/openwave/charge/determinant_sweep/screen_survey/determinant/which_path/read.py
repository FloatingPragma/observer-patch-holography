"""Rebuild the paid comparisons, including the positive answer on the pilot's own clock."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def read():
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))["1"]
    cases = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    near, priority = old["near"], old["priority"]
    geom = run_path(str(HERE.parent / "read.py"))
    rings = [r for _, r in geom["Survey"](1, old["drain"]).based() if r]
    menus = {}
    for lane in (0, 1):
        ref = [rings[0], geom["CHOSEN"]]
        menus[f"bypass/{lane}"] = (geom["trajectory"](ref, lane), old["standards"][f"HK/{lane}"])
    for key, tape in old["science"].items():
        if not key.startswith("HK/"):
            continue
        _, n, h, t, lane = key.split("/")
        assert (h, t) == ("1", "-1")
        arcs = (rings[0], geom["orient"](rings[int(n)], -1), geom["CHOSEN"])
        menus[f"tour/{n}/{lane}"] = (geom["trajectory"](arcs, int(lane)), tape)
    modes = ("marked", "unmarked", "always_late", "stop")
    assert set(cases) == {f"{arm}/{mode}" for arm in menus for mode in modes}
    result = Counter()
    for arm, (route, tape) in menus.items():
        lane = route[0]
        witness, pilot = 6 ^ lane, 3 ^ lane
        tour = arm.startswith("tour/")
        for mode in modes:
            row = cases[f"{arm}/{mode}"]
            start, clash = geom["doors"](route, near)
            assert clash is None
            balance = Counter({u: 1 for u in start})
            if mode == "stop":
                balance[route[1]] -= 1
            assert balance.total() == row["openingResidents"]
            balance[lane] += 1
            hands = defaultdict(int, start)
            marks = defaultdict(int, {lane: 0 if mode == "unmarked" else 1 << lane})

            def payment(u, out, receipt):
                assert balance[u] >= 2 and out % 8 == hands[u]
                assert out >> 3 == marks[u] == receipt >> 3
                v = near[u][out % 8]
                assert v < old["sink"] and 3 <= receipt % 8 < 6 and priority[v][receipt % 8 - 3] == u
                balance[u] -= 1
                balance[v] += 1
                hands[u] = (hands[u] + 1) % 3
                marks[v] |= marks[u]
                return v

            # Compare both ends of every free payment with the older frozen
            # flight, past first return through clearance. Remove the tag or
            # stop after one contact only in their respective controls.
            reference = bytes.fromhex(tape)
            if mode == "stop":
                reference = reference[:2]
            if mode == "unmarked":
                reference = bytes(v % 8 for v in reference)
            words = defaultdict(list)
            u = lane
            for out, receipt in zip(reference[::2], reference[1::2], strict=True):
                v = payment(u, out, receipt)
                words[u].append(out)
                words[v].append(receipt)
                u = v
            assert max(balance.values()) <= 1 and row["refusals"] == [8, 8]
            assert {str(u): bytes(vals).hex() for u, vals in words.items()} == row["prefix"]

            requests = [priority[witness][v % 8 - 3] for v in words[witness] if 3 <= v % 8 < 6]
            assert requests == ([1 ^ lane] if tour and mode != "stop" else [])
            assert row["funds"] == [[pilot, len(words[pilot]), 7], [witness, len(words[witness]), 4]]
            initial_funds = balance.total()
            for u, _, units in row["funds"]:
                balance[u] += units
            pilot_cut = len(words[pilot])
            schedule = []
            for recorded in row["windows"]:
                window = {int(k): bytes.fromhex(v) for k, v in recorded.items()}
                (payer,) = [u for u, book in window.items() if len(book) == 3]
                assert payer in (pilot, witness)
                assert set(window) == {payer, *near[payer]}
                assert all(len(window[v]) == 1 for v in near[payer])
                if payer == witness:
                    # Use only the two inlet doors on the witness's own credit
                    # stream. Derive the required reply turn without the arm label.
                    arrivals = [priority[witness][v % 8 - 3] for v in words[witness] if 3 <= v % 8 < 6]
                    expected = 1 if arrivals[0] != pilot and mode != "always_late" else 2
                    assert arrivals.count(pilot) == expected
                for out in window[payer]:
                    v = near[payer][out % 8]
                    (incoming,) = window[v]
                    assert payment(payer, out, incoming) == v
                    words[payer].append(out)
                    words[v].append(incoming)
                schedule.append(payer)
            assert sorted(schedule) == sorted((pilot, pilot, witness))
            assert balance.total() == initial_funds + 11
            local = words[pilot][pilot_cut:]
            # The pilot's own ledger contains exactly one answer after its
            # funding. Its outgoing tickets before that receipt form its clock.
            (pos,) = [i for i, v in enumerate(local) if 3 <= v % 8 < 6]
            assert priority[pilot][local[pos] % 8 - 3] == witness
            assert len(local) == 7 and all(v % 8 < 3 for i, v in enumerate(local) if i != pos)
            assert pos == (3 if tour and mode not in ("stop", "always_late") else 6)
            assert local[pos] >> 3 == (1 << lane if tour and mode not in ("stop", "unmarked") else 0)
            result[(tour, mode, pos)] += 1
    assert len(menus) == 44 and len(cases) == 176
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for key, count in sorted(read().items()):
        print(("tour" if key[0] else "bypass"), key[1], "answers after", key[2], "issues:", count)
