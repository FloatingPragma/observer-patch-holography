"""Trace every one-grant aperture ray through its matched paying and receiving books."""

from collections import Counter, deque
from fractions import Fraction
import gzip
import json
from math import log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAGES = HERE.parents[2]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def trace(v, books, roster):
    queues = {int(site): deque(bytes.fromhex(words)) for site, words in books.items()}
    route = [v]
    home = v
    while queues.get(home):
        issued = queues[home].popleft()
        door = issued % 8
        assert door < 3
        target = roster[str(home)]["doors"][door]
        route.append(target)
        if target is None:
            break
        received = queues[target].popleft()
        port = received % 8 - 3
        assert 0 <= port < 3 and received >> 3 == issued >> 3
        assert roster[str(target)]["incoming"][port] == home
        home = target
    assert not any(queues.values())
    return tuple(route)


def first_excursion(route, inside):
    entry = exit_gate = None
    for u, v in zip(route, route[1:]):
        if v in inside and u not in inside and entry is None:
            entry = (u, v)
        if u in inside and v not in inside:
            assert entry is not None
            exit_gate = (u, v)
            break
    return entry, exit_gate


def summarize():
    old = load(PAGES / "books.json.gz")
    controls = load(PAGES / "held.json.gz")
    src = load(PAGES.parent / "books.json.gz")["2"]
    gate = load(PAGES.parent / "aperture/books.json.gz")["2"]
    inside = set(gate["interior"])
    payers = {v for _, v in gate["gates"]}
    output = load(HERE / "books.json.gz")
    driver = load(HERE.parent / "books.json.gz")
    receipt_reader = run_path(str(PAGES / "read.py"))["Reader"]
    combined = {}
    for width, rec in output.items():
        responses = {}
        for arm, case in rec["arms"].items():
            assert set(map(int, case["rays"])) == payers
            if arm in ("00", "01", "10", "11", "vacant", "restored"):
                bits = "00" if arm in ("vacant", "restored") else arm
                assert case["receipt"] == 1
                assert (
                    case["pages"]
                    == old[width]["settings"]["both"]["arms"][bits]["stages"][8][
                        "receiver"
                    ][1]
                )
                assert all(
                    n == (2 if arm == "vacant" else 1) for n, _ in case["jobs"].values()
                )
                assert controls[width]["flights"][bits]["initial"] == case["pages"]
            assert set(map(int, case["jobs"])) == set(sum(src["groups"], []))
            unsuccessful = case["failed_one_grant_jobs"]
            assert set(unsuccessful) == {
                site for site, (n, _) in case["jobs"].items() if n == 2
            }
            assert all(not words for words in unsuccessful.values())
            for name, (cost, words) in case["jobs"].items():
                tape = bytes.fromhex(words[name])
                assert cost in (1, 2) and tape[0] % 8 < 3
                peer = rec["roster"][name]["doors"][tape[0] % 8]
                first_receipt = bytes.fromhex(words[str(peer)])[0]
                assert 3 <= first_receipt % 8 < 6 and first_receipt >> 3 == tape[0] >> 3
                assert rec["roster"][str(peer)]["incoming"][
                    first_receipt % 8 - 3
                ] == int(name)
            rays = {}
            for payer, shots in case["rays"].items():
                assert len(shots) == 6
                for i, books in enumerate(shots, 1):
                    ray = trace(int(payer), books, rec["roster"])
                    rays[int(payer), i] = ray
            responses[arm] = rays
            outcomes = [first_excursion(ray, inside) for ray in rays.values()]
            entered = sum(x is not None for x, y in outcomes)
            left = sum(y is not None for x, y in outcomes)
            turned = sum(y is not None and y != x[::-1] for x, y in outcomes)
            costs = tuple(
                cost
                for _, (cost, _) in sorted(
                    case["jobs"].items(), key=lambda t: int(t[0])
                )
            )
            print(
                width,
                arm,
                "entries, exits, distinct gate",
                entered,
                left,
                turned,
                "costs",
                costs,
            )
        assert (
            responses["00"]
            == responses["01"]
            == responses["10"]
            == responses["11"]
            == responses["restored"]
        )
        # Absolute emitter clocks as well as the full list of relative probe
        # events agree. Word propagation through every intervening station is
        # checked at both ends of each illumination.
        clocks = []
        for arm in ("00", "01", "10", "11"):
            pan = old[width]
            row = pan["settings"]["both"]["arms"][arm]
            receiver = receipt_reader(pan["settings"]["both"]["marks"], pan["roster"])
            receiver.follow(src["cases"][arm]["pre"])
            receiver.follow(src["cases"][arm]["probe"])
            receiver.follow(row["call"])
            for stage in row["stages"][:9]:
                receiver.follow(stage["words"])
            clocks.append(tuple(receiver.credit[station] for station in sorted(payers)))
        assert clocks.count(clocks[0]) == 4
        sites = set(sum(src["groups"], []))
        stopped = 0
        different_exit = 0
        for (emitter, launch), full in responses["00"].items():
            vacant = responses["vacant"][emitter, launch]
            if launch == 1:
                first = next((i for i, h in enumerate(full) if h in sites), None)
                assert vacant == (full if first is None else full[: first + 1])
                stopped += int(first is not None)
            entrance, out = first_excursion(full, inside)
            vacancy_in, vacancy_out = first_excursion(vacant, inside)
            if entrance is not None and entrance == vacancy_in and out and vacancy_out:
                different_exit += out != vacancy_out
        assert stopped == 8 and different_exit == {"3": 16, "5": 14}[width]
        assert responses["00"][6, 1] == (6, 5, 28)
        assert responses["vacant"][6, 1] == (6, 5)
        for phase in ("first", "next"):

            def distribution(mode):
                pages = driver[width]["outputs"][mode + " " + phase]
                freq = Counter("".join(str(c - 1) for _, c in book) for book in pages)
                return {arm: Fraction(n, len(pages)) for arm, n in freq.items()}

            early, late = distribution("early"), distribution("ordinary")
            # S' at the actual early reference along the declared mixture path.
            slope = -sum(float(late[a] - early[a]) * log(early[a]) for a in early)
            print(
                width,
                phase,
                f"page-entropy slope {slope:+.9f} nats; aperture response zero.",
            )
        combined[width] = responses
    return combined, inside


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    summarize()
