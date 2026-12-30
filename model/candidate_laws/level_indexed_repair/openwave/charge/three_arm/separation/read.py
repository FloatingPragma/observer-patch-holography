"""Reconstruct one extracted product using the paid bids, doors and cut currents."""

from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
THREE = run_path(str(HERE.parent / "read.py"))
CHARGE = THREE["READ"]
load = THREE["load"]


def bid(bids, u, ports):
    """Check every trial, including partial payments on an insufficient bid."""
    previous = []
    for n, trial in enumerate(bids):
        assert trial[: len(previous)] == previous
        previous = trial
        for i, (payer, receiver, send, get, debit, credit) in enumerate(trial):
            assert payer == u and receiver is not None and debit >= 1 and credit >= 1
            assert send % 8 < 3 and 3 <= get % 8 < 6 and (send >> 3) == (get >> 3)
            assert ports[str(u)][0][send % 8] == receiver
            assert ports[str(receiver)][1][get % 8 - 3] == u
            if i:
                assert (
                    debit == trial[i - 1][4] + 1
                    and send % 8 == (trial[i - 1][2] % 8 + 1) % 3
                )
        if n:
            assert len(trial) in (len(bids[n - 1]), len(bids[n - 1]) + 1)
    assert previous
    return len(bids) - 1, previous[0][2] % 8


def contacts(pages, ports):
    issues, receipts = {}, {}
    for k, hexwords in pages.items():
        u = int(k)
        for w in bytes.fromhex(hexwords):
            m, code = divmod(w, 8)
            assert code < 6
            if code < 3:
                edge = u, ports[k][0][code]
                issues.setdefault(edge, []).append(m)
            else:
                edge = ports[k][1][code - 3], u
                receipts.setdefault(edge, []).append(m)
    assert issues == receipts
    return issues


def measure():
    archive = load(HERE / "books.json.gz")
    q, offsets = CHARGE["calibrate"](load(THREE["CHARGE"] / "books.json.gz"))
    original = load(HERE.parent / "books.json.gz")
    assert set(archive) == {"0/0", "1/0", "0/1", "1/1"}
    summary = []
    for k, row in archive.items():
        priority, tagged = map(int, k.split("/"))
        paths, ports = row["routes"], row["ports"]
        stops = [p[0] for p in paths]
        assert stops == original["stops"] and [q.get(u, 0) for u in stops] == [2, 0, 1]
        j, z = paths[0][-2:]
        assert all(p[-2:] == [j, z] and len(set(stops) & set(p)) == 1 for p in paths)
        assert all(p[-1] not in original["parked"] for p in paths)
        assert all(
            inc
            == sorted([v for v in doors if v // 2 % 257 != 139], reverse=bool(priority))
            for doors, inc in ports.values()
        )
        guide = set().union(*paths)
        assert set(row["prepared"]) == {str(u) for u in guide}
        assert row["placement"] == {"books": {}, "grants": stops}
        for s in stops:
            for name in ("initial", "direct"):
                assert bid(row[name][str(s)], s, ports)[0] == 1
            if not tagged:
                saved = row["initial"][str(s)][1][0]
                assert (
                    saved
                    == original["archive"][str(priority)]["shots"]["0/joint"]["bids"][
                        str(s)
                    ][1]
                )

        for u, new_resident, receipts in row["jobs"]:
            assert (
                new_resident == 0
            )  # The shortest guide uses already occupied stations.
            assert all(
                int(t[0]) == u and int(t[1]) in ports[str(u)][0] for t in receipts
            )
            for payer, v, send, get, _, _ in receipts:
                assert ports[payer][0][send % 8] == int(v) and ports[v][1][
                    get % 8 - 3
                ] == int(payer)
                assert send >> 3 == get >> 3
        for p in paths:
            for u, v in zip(p, p[1:]):
                n, door = bid(row["prepared"][str(u)], u, ports)
                assert n == 1 and ports[str(u)][0][door] == v
        assert bid(row["prepared"][str(z)], z, ports)[0] == 2

        profiles, terminal_words, all_gains = [], [], []
        for idx, p in enumerate(paths):
            live, blank = [
                row["shots"][f"{idx}/{name}"] for name in ("catch", "withdrawn")
            ]
            assert not blank["early"] and not blank["late"]
            early = contacts(live["early"], ports)
            late = contacts(live["late"], ports)
            assert set(early) == set(zip(p[:-2], p[1:-1]))
            ink = (1 << idx) if tagged else 0
            assert all(v == [ink] for v in early.values()) and late == {(j, z): [ink]}
            assert (
                bid(live["join"], j, ports)[0] == 1
                and bid(blank["join"], j, ports)[0] == 2
            )
            terminal_words.append(live["late"][str(z)])
            assert set(live["local"]) == set(blank["local"]) == {str(u) for u in guide}
            gains = {}
            for u in guide:
                cost, hand = bid(live["local"][str(u)], u, ports)
                base, old = bid(blank["local"][str(u)], u, ports)
                assert base - cost == int(u == z) and (hand - old) % 3 == int(
                    u in p[:-1]
                )
                if u in stops:
                    assert base == cost == 1
                table = offsets.get(u, (0, 0, 0))
                gains[u] = (q.get(u, 0) * (base - cost) + table[hand] - table[old]) % 3
            all_gains.append(gains)
            # Discrete continuity on every cut of the enrolled guide, compared
            # against stock-and-door readings acquired on independent copies.
            edges = [*early, *late]
            for size in range(len(guide) + 1):
                for group in combinations(guide, size):
                    region = set(group)
                    incoming = sum(
                        q.get(v, 0) * ((v in region) - (u in region)) for u, v in edges
                    )
                    initial = q.get(p[0], 0) * (p[0] in region)
                    assert (initial + incoming - sum(gains[u] for u in region)) % 3 == 0
            profile = [sum(gains[u] for u in p[-n:]) % 3 for n in range(1, len(p) + 1)]
            assert profile == [q.get(u, 0) for u in reversed(p)]
            profiles.append(profile)
        assert len(set(terminal_words)) == (3 if tagged else 1)
        if not tagged:
            # A blind recipient even with its own outgoing price, port, mark
            # and local ordinals sees identical detector data on all choices.
            assert (
                len(
                    {str(row["shots"][f"{i}/catch"]["local"][str(z)]) for i in range(3)}
                )
                == 1
            )
        assert len(guide) == 9 and all(profile[:2] == [0, 1] for profile in profiles)
        summary.append(profiles)
    assert all(s == summary[0] for s in summary)
    return summary[0]


if __name__ == "__main__":
    assert __debug__
    print("Enclosed residues from receiver back to each stop:", measure())
