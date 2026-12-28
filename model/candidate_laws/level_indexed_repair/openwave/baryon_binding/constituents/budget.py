"""Recover the admission bound from terminal books and independently price the bypasses."""

import argparse
from collections import Counter, defaultdict
import gzip
from itertools import combinations_with_replacement
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
GUARDS = (330, 1850, 1806)


def raw(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def acquire(width):
    equipment = runpy.run_path(str(HERE / "acquire.py"))
    mount, establish, reserve, advance, mounted, snapshot, books, pages = (
        equipment[k]
        for k in (
            "mounting",
            "Settlement",
            "reserve",
            "advance",
            "mounted",
            "snapshot",
            "books",
            "pages",
        )
    )
    archive = {}
    for priority in (0, 1):
        mesh, ids, sites = mount(1841, 0, width, bool(priority), True)
        index = {h: i for i, h in enumerate(mesh.names)}
        ids = dict(ids)
        ids.update({g: 2 * index[g // 2] + g % 2 for g in GUARDS})
        region = [*sites["inputs"], *sites["relays"], sites["hub"]]
        ends = sites["traps"] + sites["tasks"]
        cold = establish(mesh).advance()
        roster = {}

        def price(bank, site):
            i = ids[site]
            cp = reserve(bank, [i, i])
            attempts = []
            for cost in range(3):
                before = snapshot(cp)
                if cost:
                    advance(cp, [i], limit=0)
                status = int(mounted(cp, [i]))
                attempts.append([status, books(cp, before, roster)])
                if status == 0:
                    return attempts
                assert status == 8
            raise AssertionError("Two admissions must buy the first task")

        def trial(sources):
            funding = [ids[u] for u in sources]
            cp = reserve(cold, funding)
            advance(cp, funding)
            assert cp.settled
            flight = books(cp, snapshot(cold), roster)
            tests = [ids[z] for z in sites["traps"]]
            bought = reserve(cp, tests)
            advance(bought, tests, limit=0)
            trials = []
            for z in tests:
                before = snapshot(bought)
                status = int(mounted(bought, [z]))
                assert status in (0, 8)
                trials.append([status, books(bought, before, roster)])
            originals = pages(bought, ids, sites["tasks"])
            signature = (
                [bought.words(ids[u]).tobytes().hex() for u in ends],
                [t[0] for t in trials],
                originals,
            )
            return (
                dict(
                    donors=sources,
                    flight=flight,
                    detector=dict(trials=trials, original=originals),
                ),
                signature,
                cp,
            )

        _, reference, _ = trial(sites["inputs"])
        survey = [*region, *GUARDS]
        initial = {str(z): price(cold, z) for z in survey}
        cases = []
        for n in range(7):
            for source in combinations_with_replacement(region, n):
                row, sig, bank = trial(source)
                if sig == reference:
                    row["prices"] = {str(z): price(bank, z) for z in survey}
                cases.append(row)
        collectors = sorted(
            {
                v
                for _, (doors, _) in roster.items()
                for v in doors
                if equipment["LAB"]["drain"](v // 2)
            }
        )
        archive[str(priority)] = dict(
            roster=roster,
            sites=sites,
            initial=initial,
            cases=cases,
            collectors=collectors,
        )
    return archive


def verify():
    reader = runpy.run_path(str(HERE / "read.py"))
    verify_detector, read = reader["verify_detector"], reader["read"]
    archive = raw(HERE / "budget-books.json.gz")
    result = {}
    for key, panel in archive.items():
        sites, roster = panel["sites"], panel["roster"]
        collectors = set(panel["collectors"])
        assert all(u // 2 % 257 == 139 and str(u) not in roster for u in collectors)
        region = [*sites["inputs"], *sites["relays"], sites["hub"]]

        def prices(observed):
            outcome = {}
            for site, attempts in observed.items():
                u = int(site)
                assert len(attempts) in (2, 3)
                assert attempts[:-1] == [[8, {}]] * (len(attempts) - 1)
                status, words = attempts[-1]
                paid, _ = read(words, roster)
                assert (
                    status == 0 and paid.total() == 1 and all(x == u for x, _ in paid)
                )
                outcome[u] = len(attempts) - 1
            assert set(outcome) == set(region) | set(GUARDS)
            assert all(outcome[z] == 1 for z in region)
            return tuple(outcome[z] for z in GUARDS)

        assert prices(panel["initial"]) == (2, 2, 2)
        for j, (r, u, g) in enumerate(
            zip(sites["relays"], sites["inputs"], GUARDS, strict=True)
        ):
            order = roster[str(u)][0]
            assert order[(order.index(r) + 1) % 3] == g
            assert order[(order.index(r) + 2) % 3] in sites["tasks"]
            assert set(roster[str(r)][0]) == {sites["hub"], u, sites["traps"][j]}
        assert set(roster[str(sites["hub"])][0]) == set(sites["relays"])
        rows = {tuple(r["donors"]): r for r in panel["cases"]}
        expected = {
            w for n in range(7) for w in combinations_with_replacement(region, n)
        }
        assert set(rows) == expected and len(rows) == len(panel["cases"]) == 1716
        reference = rows[tuple(sites["inputs"])]
        ref = verify_detector(
            reference["flight"], reference["detector"], sites, roster, True
        )
        _, past = read(reference["flight"], roster)
        assert all(
            [x[1] for x in past[t]] == [r]
            for t, r in zip(sites["traps"], sites["relays"], strict=True)
        )
        assert all(not past.get(w) for w in sites["tasks"])
        matched, one, three = {}, {}, {}
        for word, row in rows.items():
            # A true collector can take a payment without writing a reciprocal
            # receipt. If such a flight differs on terminal words, those
            # observable words alone exclude it; the source-page test is
            # unnecessary. Check every working contact in those cases too.
            frames = [row["flight"], *(w for _, w in row["detector"]["trials"])]
            entire = reader["join"](*frames)
            sinks = []
            sent, received = defaultdict(list), defaultdict(list)
            for candidate, hexword in entire.items():
                u = int(candidate)
                doors, priority = roster[candidate]
                for byte in bytes.fromhex(hexword):
                    op = byte % 8
                    if op < 3:
                        v = doors[op]
                        if v in collectors:
                            sinks.append((u, v))
                        else:
                            sent[u, v].append(byte // 8)
                    else:
                        received[priority[op - 3], u].append(byte // 8)
            assert sent == received
            if sinks:
                terminal = [
                    entire.get(str(z), "") for z in sites["traps"] + sites["tasks"]
                ]
                assert terminal != ref["local"] and "prices" not in row
                continue
            obs = verify_detector(row["flight"], row["detector"], sites, roster, True)
            assert ("prices" in row) == (obs == ref)
            if obs != ref:
                continue
            guards = prices(row["prices"])
            matched[word] = guards
            if guards[0] == 2:
                one[word] = guards
            if guards == (2, 2, 2):
                three[word] = guards
        # The rule below uses the full labelled terminal words and one
        # independently priced guard. It uses no imposed admission count.
        assert all(len(set(w)) == 3 for w in one)
        assert all(len(w) == 3 and len(set(w)) == 3 for w in three)
        alt = (335, 1841, 1841, 1841)
        if key == "0":
            assert len(matched) == 8 and len(one) == 4 and len(three) == 1
            assert all(len(set(w)) == 3 for w in matched)
        else:
            assert {w for w in matched if len(set(w)) < 3} == {alt}
            assert matched[alt] == (1, 2, 2)
            assert len(one) == 8 and len(three) == 3
        counts = Counter(len(set(w)) for w in matched)
        result[key] = dict(
            covered=len(rows),
            matching=len(matched),
            sourceCounts=dict(sorted(counts.items())),
            quiet330=len(one),
            allQuiet=len(three),
            quiet330Doses=sorted(set(map(len, one))),
        )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--acquire", action="store_true")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    if args.acquire:
        data = acquire(3)
        assert data == acquire(5)
        frozen = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        archive = HERE / "budget-books.json.gz"
        if args.record:
            with archive.open("xb") as stream:
                stream.write(gzip.compress(frozen, mtime=0))
        assert gzip.decompress(archive.read_bytes()) == frozen
    else:
        calculated = verify()
        frozen = json.dumps(calculated, indent=2) + "\n"
        dest = HERE / "budget-readings.json"
        if args.record:
            with dest.open("x") as stream:
                stream.write(frozen)
        assert dest.read_text() == frozen
        print(calculated)
