"""Read the pilot calendars, the passive science books and the marked local rendezvous."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
SIGNED = run_path(str(HERE.parents[1] / "read.py"))
OLD = SIGNED["read"](HERE.parents[1] / "books.json.gz")
RING, RIM = OLD["ring"], OLD["rim"]
SITES = RING + RIM
METERS = {"even": (32676872, 32676961), "odd": (32670729, 32670816)}
OPENINGS = ("020200", "022200")


def load(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def reference(pr, opening, src):
    if src is None:
        return [""] * 12, []
    arm = OLD["priorities"][pr]
    initial = tuple(map(int, opening))
    index = list(product(range(3), repeat=6)).index(initial)
    key = arm["flights"][index][RING[1::2].index(src)]
    raw = arm["books"][key]
    return raw, SIGNED["match"](raw, arm["roster"], SITES, src, initial)


def evidence(words, roster):
    sent, got = Counter(), Counter()
    local = {}
    for name, hexword in words.items():
        u = int(name)
        local[u] = []
        for b in bytes.fromhex(hexword):
            slot = b & 7
            mark = b >> 3
            assert slot < 6
            if slot < 3:
                v = roster[name][0][slot]
                sent[u, v, mark] += 1
                local[u].append(("out", v, mark))
            else:
                v = roster[name][1][slot - 3]
                got[v, u, mark] += 1
                local[u].append(("in", v, mark))
    assert got <= sent
    lost = sent - got
    # These are physical collector contacts, which have no ordinary working receipt.
    assert all(v // 2 % 257 == 139 for _, v, _ in lost)
    return sent, local, lost.total()


def ticks(local, name):
    motor, watcher = METERS[name]
    return local.get(watcher, []).count(("in", motor, 0))


def check_gates():
    bank = load("books.json.gz")
    assert len(bank["rows"]) == 24
    for pr, opening, clock in product((0, 1), OPENINGS, METERS):
        roster = bank["priorities"][pr]
        blank = bank["rows"][f"{pr}/{opening}/{clock}/None"]
        for src in (None, RING[1], RING[3]):
            row = bank["rows"][f"{pr}/{opening}/{clock}/{src}"]
            base, path = reference(pr, opening, src)
            cuts = row["panels"]
            assert len(cuts) == 3
            for j, (item, empty) in enumerate(
                zip(
                    [*cuts, {"words": row["final"]}],
                    [*blank["panels"], {"words": blank["final"]}],
                    strict=True,
                )
            ):
                words = item["words"]
                sent, loc, lost = evidence(words, roster)
                outside = {k: v for k, v in words.items() if int(k) not in SITES}
                assert outside == {
                    k: v for k, v in empty["words"].items() if int(k) not in SITES
                }
                assert all(not empty["words"].get(str(u)) for u in SITES)
                for u, old in zip(SITES, base, strict=True):
                    assert old.startswith(words.get(str(u), ""))
                if j == 3:
                    assert [words.get(str(u), "") for u in SITES] == base
                    assert lost == row["collector"] == blank["collector"]
                    continue
                assert ticks(loc, clock) == j + 1
                wanted = 0 if not src or j == 0 else 2 * j - int(clock == "even")
                assert sum(n for (u, _, _), n in sent.items() if u in RING) == wanted
                assert not src or path[wanted] in RING
                for u in RING:
                    failure, bid = item["bids"][str(u)]
                    jobs, _, lost = evidence(bid, roster)
                    assert len(jobs) == 1 and sum(jobs.values()) == 1 and not lost
                    ((payer, _, _),) = jobs
                    assert payer == u and failure == (
                        0 if src and u == path[wanted] else 8
                    )
                if src and opening == OPENINGS[0] and clock == "odd":
                    assert path[wanted] == (src if j < 2 else RING[RING.index(src) + 2])


def check_arrivals():
    orientations = {}
    bank = load("rendezvous.json.gz")
    assert len(bank["rows"]) == 32
    for pr, src, delay in product((0, 1), RING[1:4:2], (1, 2)):
        roster = bank["priorities"][pr]
        _, track = reference(pr, OPENINGS[0], src)
        dest = track[2 * delay]
        last = track[2 * delay - 1]
        rim = RIM[RING.index(dest)]
        origin = min(set(roster[str(rim)][0]) - {dest})
        science = ("in", last, 0)
        pilot = ("in", rim, 1)
        observed_order = {}
        for mode in ("both", "late", "pilot", "science"):
            windows = bank["rows"][f"{pr}/{src}/{delay}/{mode}"]
            assert len(windows) == 4
            for g, words in enumerate(windows):
                sent, loc, _ = evidence(words, roster)
                assert ticks(loc, "odd") == g + 1
                if g <= delay:
                    science_paid = Counter(
                        {(u, v, m): n for (u, v, m), n in sent.items() if u in RING}
                    )
                    expect = Counter(
                        (u, v, 0) for u, v in zip(track[: 2 * g], track[1 : 2 * g + 1])
                    )
                    assert science_paid == (expect if mode != "pilot" else Counter())
                receiver = loc.get(dest, [])
                if g <= delay:
                    assert (
                        science in receiver
                        if mode != "pilot" and g == delay
                        else science not in receiver
                    )
                target = delay + int(mode == "late")
                if g == target:
                    assert (pilot in receiver) == (mode != "science")
                    if mode != "science":
                        assert sent[origin, rim, 1] == sent[rim, dest, 1] == 1
                if g < target:
                    assert pilot not in receiver
                if mode == "both" and g == delay:
                    visits = [op for op in receiver if op[0] == "in"]
                    assert visits in ([science, pilot], [pilot, science])
                    observed_order["both"] = visits.index(science)
                if mode == "late" and g == target:
                    assert receiver.index(science) < receiver.index(pilot)
        # The two actual receiving priorities reverse the record order of the marked
        # and unmarked arrivals. This tests local sequencing, without a global time.
        if pr == 0:
            orientations[src, delay] = observed_order["both"]
        else:
            assert orientations[src, delay] != observed_order["both"]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check_gates()
    check_arrivals()
    print(
        "Two successive paid ticks locate return then displacement on both flights, with independent bids."
    )
    print(
        "All four science arrivals have a local two-contact pilot; changing priority reverses their order."
    )
    print(
        "A one-tick pilot delay separates both records, and clock-only and original free controls agree."
    )
