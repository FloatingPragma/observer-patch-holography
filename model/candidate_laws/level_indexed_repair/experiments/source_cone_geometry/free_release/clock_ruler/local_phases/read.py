"""Read both local motors and the four endpoint events from signed bilateral books."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPERIMENTS = next(p for p in HERE.parents if p.name == "experiments")
SINGLE = (
    EXPERIMENTS
    / "particle_identification/energy/recoil/shared_motion_reading/echo_clocks/third_port/books.json.gz"
)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def inspect(shot, chart, h, r, mh, mr):
    motor_at = {h: mh, r: mr}
    pages = shot["words"]
    motors = set(shot["motors"])
    turns = Counter(e[0] for e in shot["ledger"])
    assert set(turns) == motors and all(n % 3 == 0 for n in turns.values())
    turns = {m: n // 3 for m, n in turns.items()}
    ordinal = Counter()
    per_site = defaultdict(list)
    clean = {}
    tickets = {}
    dates = {}
    for text, seq in pages.items():
        u = int(text)
        local = bytearray()
        tick = 0
        for raw in bytes.fromhex(seq):
            tag, op = divmod(raw, 8)
            assert op < 6
            incoming = op >= 3
            v = chart[text]["incoming" if incoming else "doors"][op % 3]
            direction = (v, u) if incoming else (u, v)
            who = direction[0]
            side = (*direction, incoming)
            ordinal[side] += 1
            key = (*direction, ordinal[side])
            ticks = tickets.setdefault(key, {})
            assert incoming not in ticks
            ticks[incoming] = tag
            meter = who in motors and ordinal[side] <= turns[who]
            if meter:
                if incoming and who == motor_at.get(u):
                    tick += 1
            else:
                local.append(raw)
                per_site[u].append((key, incoming))
                if u in motor_at and motor_at[u] in motors:
                    dates[(key, incoming)] = tick
        if local:
            clean[text] = local.hex()
    assert all(
        (y is None and set(w) == {False})
        or (set(w) == {False, True} and w[True] == w[False])
        for (_, y, _), w in tickets.items()
    )
    for m, n in turns.items():
        issues = [w % 8 for w in bytes.fromhex(pages[str(m)]) if w % 8 < 3]
        assert len(issues) >= 3 * n
        assert all(set(issues[k : k + 3]) == {0, 1, 2} for k in range(0, 3 * n, 3))
    for first in range(0, len(shot["ledger"]), 3):
        group = shot["ledger"][first : first + 3]
        m = group[0][0]
        assert all(e[0] == m for e in group)
        assert [e[1] for e in group] == chart[str(m)]["doors"]
    # Tie each retirement to its receiver's actual local receipt index at intake.
    checked = Counter()
    for m, u, c, d, stock, sink in shot["ledger"]:
        assert u in chart[str(m)]["doors"] and stock >= 1
        start_c, start_d = shot["opening"][str(u)]
        prefix = bytes.fromhex(pages[str(u)])[: c + d - start_c - start_d]
        assert (
            len(prefix) == c + d - start_c - start_d
            and sum(x % 8 >= 3 for x in prefix) == c - start_c
        )
        checked[(m, u)] += 1
        port = 3 + chart[str(u)]["incoming"].index(m)
        assert sum(x % 8 == port for x in prefix) == checked[(m, u)]
    assert all(
        checked[(m, u)] == turns[m] for m in motors for u in chart[str(m)]["doors"]
    )
    first = reply = None
    for ticket, incoming in per_site[r]:
        if first is None and incoming and ticket[:2] == (h, r):
            first = ticket
        if first and not incoming and ticket[:2] == (r, h):
            reply = ticket
            break
    assert bool(reply) == shot["returned"]
    if reply is None:
        return clean, None
    return clean, tuple(
        dates.get((ticket, incoming))
        for ticket, incoming in (
            (first, False),
            (first, True),
            (reply, False),
            (reply, True),
        )
    )


def verify(panel, shifted, doubled, bracket, reference):
    assert panel["sources"] == reference["sources"]
    for arm, trial in panel["trials"].items():
        prior = reference["trials"][arm]
        app = trial["continuation"]
        h, mh = app["h"], app["mh"]
        assert all(
            other["trials"][arm]["formation"] == trial["formation"]
            and other["trials"][arm]["opening_bids"] == trial["opening_bids"]
            for other in (shifted, doubled, bracket, reference)
        )
        for key, mount in app["series"].items():
            r, mr = mount["r"], mount["mr"]
            shots = mount["shots"]
            for archive, label in ((shifted, "one"), (doubled, "two")):
                seat = archive["trials"][arm]["continuation"]["series"][key]
                assert (r, mr) == (seat["r"], seat["mr"])
                shots = {**shots, label: seat["shots"]["advance"]}
                assert all(
                    panel["roster"][s] == archive["roster"][s]
                    for s in shots[label]["words"]
                )
            assert set(shots) == {
                "bare",
                "clock",
                "caller",
                "remote",
                "both",
                "one",
                "two",
            }
            for shot in shots.values():
                assert not (set(shot["words"]) & set(map(str, panel["sources"])))
                assert shot["bids"] == trial["opening_bids"]
            readings = {
                name: inspect(shot, panel["roster"], h, r, mh, mr)
                for name, shot in shots.items()
            }
            steps = 2 if key.startswith("T") else 1 if arm == "C3" else 3
            end = 1 + steps
            assert (
                readings["clock"] == ({}, None) and len(shots["clock"]["ledger"]) == 66
            )
            bare = readings["bare"][0]
            old = prior["continuation"]["trials"][key[0] + "5/bare"]["cuts"][0]
            assert (
                old["why"] == "reply"
                and bare == old["words"]
                and shots["bare"]["bids"] == old["bids"]
            )
            assert readings["caller"] == (bare, (1, None, None, end))
            intact = key != "T0"
            for name in ("both", "remote", "one", "two"):
                assert (readings[name][0] == bare) == intact
                assert readings[name][0] == readings["both"][0]
            assert readings["remote"][1] == (None, 1, end, None)
            assert readings["both"][1] == (1, 1, end, end)
            assert (
                shots["one"]["words"] == shots["both"]["words"]
                and readings["one"] == readings["both"]
            )
            assert readings["two"][1] == (1, 2, end + 1, end)
            tail = bracket["trials"][arm]["continuation"]["series"][key]["shots"][
                "bracket"
            ]
            assert all(
                tail["first_echo"][field] == shots["both"][field]
                for field in ("words", "ledger", "bids")
            )
            assert tail["bids"] == trial["opening_bids"] and not (
                set(tail["words"]) & set(map(str, panel["sources"]))
            )
            for u, word in tail["first_echo"]["words"].items():
                assert tail["words"][u].startswith(word)
            assert (
                inspect(tail, bracket["roster"], h, r, mh, mr)[1] == readings["both"][1]
            )
            for motor in (mh, mr):
                n_before = sum(e[0] == motor for e in shots["both"]["ledger"])
                assert sum(e[0] == motor for e in tail["ledger"]) >= n_before + 3
            print(
                arm,
                key,
                "intact",
                intact,
                "paired dates",
                readings["both"][1],
                "two-turn advance",
                readings["two"][1],
            )


def main():
    panels = [
        load(HERE / name)
        for name in (
            "books.json.gz",
            "advance.json.gz",
            "two.json.gz",
            "bracket.json.gz",
        )
    ]
    assert all(
        set(group) == {"14", "18"} and group["14"] == group["18"] for group in panels
    )
    reference = load(SINGLE)
    for width in ("14", "18"):
        verify(*(group[width] for group in panels), reference[width])
    print(
        "Both collars, source bids, single-motor reference, bare books and both phase controls verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
