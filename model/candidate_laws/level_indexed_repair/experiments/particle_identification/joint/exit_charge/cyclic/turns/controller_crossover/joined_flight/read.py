"""Read the four cold receivers and retrace single payments through both guides."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def window(case, lo, hi):
    cuts = case["cuts"]
    before = cuts[lo] if lo >= 0 else {}
    after = cuts[hi]
    assert all(before.get(u, 0) <= n for u, n in after.items())
    return {
        int(u): bytes.fromhex(case["books"][u])[before.get(u, 0) : n]
        for u, n in after.items()
        if n > before.get(u, 0)
    }


def trace(mount, pages, start):
    """One initial surplus; match each issue to its receipt in the next book."""
    used = Counter()
    path = [start]

    def take(u):
        used[u] += 1
        return pages[u][used[u] - 1]

    while used[path[-1]] < len(pages[path[-1]]):
        u = path[-1]
        door = take(u)
        assert 0 <= door < 3
        v = mount["roster"][str(u)][0][door]
        assert take(v) == 3 + mount["roster"][str(v)][1].index(u)
        path.append(v)
    assert dict(used) == {u: len(page) for u, page in pages.items()}
    return path


def panel(mount, pages, arms):
    positions = []
    for i, v, p in arms:
        priority = mount["roster"][str(v)][1]
        arrival = 3 + priority.index(mount["rims"][0][i])
        mark = 3 + priority.index(p)
        page = pages[v]
        assert len(page) == 8 and page.count(arrival) == 1 and page.count(mark) == 7
        positions.append(page.index(arrival))
    return tuple(positions)


def audit_survey(mount, case):
    lab = run_path(str(HERE.parents[1] / "release_read.py"))
    book = lab["Ledger"](mount, case)
    for u, page in window(case, -1, 4).items():
        book.count[u] = len(page)
        book.sent[u] = sum(letter < 3 for letter in page)
    workers, arms = mount["layout"][0]
    ring = lab["Ring"](book, workers, mount["rims"][0])
    ports = {i: v for i, v, _ in arms}
    pilots = [p for _, _, p in arms]
    book.mark(pilots)
    for digit in range(6):
        door = ring.flight(digit)
        if door in ports:
            assert book.pay(ring.rim[door]) == ports[door]
        book.mark(pilots)
    assert dict(book.count) == {u: len(page) for u, page in book.pages.items()}


def main():
    d = archive(HERE / "books.json.gz")
    old = archive(HERE.parent / "books.json.gz")
    central, back, common = d["guides"]["joined"]
    split = d["guides"]["separate"]
    assert set(split[0]).isdisjoint(split[1])
    assert set(central) & set(back) == {33}
    arms = old["mount"]["layout"][0][1]
    receiver_sites = run_path(str(HERE.parent / "read.py"))["groups"](old["mount"])[0]
    modes = ("through", "intercept", "replace", "split", "local")
    cases = d["cases"]
    assert set(cases) == {
        source + "/" + mode for source in ("central", "identity") for mode in modes
    }
    results, receiver, paths = {}, {}, {}
    for source, left in (("central", True), ("identity", False)):
        for mode in modes:
            c = cases[source + "/" + mode]
            layout = "separate" if mode == "split" else "joined"
            assert c["layout"] == layout
            mount = d["mounts"][layout]
            prep = window(c, -1, 0)
            assert sum(sum(x < 3 for x in p) for p in prep.values()) == 5599
            assert all(
                bytes.fromhex(
                    old["cases"]["idle-" + source]["books"][str(u)]
                ).startswith(p)
                for u, p in prep.items()
            )
            flight = trace(mount, window(c, 0, 1), 200)
            paths[source, mode] = flight
            if mode == "split":
                guide = split[0 if left else 1]
                start = flight.index(guide[0])
                assert flight[start : start + len(guide)] == guide
                assert len(flight) - 1 == 46 and flight[-1] == 384
                assert c["grants"] == 2035 and sum(c["cuts"][-1].values()) == 2 * 5755
            else:
                branch = central if left else back
                assert flight.count(33) == 1 and flight[11] == 33
                assert flight[12 - len(branch) : 12] == branch
                if mode == "through":
                    assert flight[11 : 11 + len(common)] == common
                    assert flight[-1] == 384 and len(flight) - 1 == 42
                    assert (
                        c["grants"] == 1999 and sum(c["cuts"][-1].values()) == 2 * 5750
                    )
                else:
                    assert flight[-1] == 33
            if mode in ("replace", "local"):
                inlet = 134 if mode == "local" and not left else 133
                replacement = trace(mount, window(c, 1, 2), inlet)
                original = paths[source, "split" if mode == "local" else "through"]
                assert replacement == original[original.index(inlet) :]
            else:
                assert not window(c, 1, 2)
            assert trace(mount, window(c, 2, 3), 0)[-1] == 257
            if mode in ("local", "split"):
                assert trace(mount, window(c, 3, 4), 134)[-1] == 131
            else:
                assert not window(c, 3, 4)
            audit_survey(mount, c)
            last = window(c, 4, 5)
            # The terminal observers receive no payments before their survey.
            assert all(v not in window(c, -1, 4) for _, v, _ in arms)
            results[source, mode] = [
                panel(mount, {v: last[v] for _, v, _ in pair}, pair)
                for pair in (arms[:2], arms[2:])
            ]
            receiver[source, mode] = {
                u: c["books"].get(str(u), "") for u in receiver_sites
            }

    for s in ("central", "identity"):
        assert results[s, "through"] == results[s, "replace"] == [(5, 3), (2, 6)]
        assert results[s, "intercept"] == [(6, 3), (2, 1)]
        expected = [(4, 3), (2, 6)] if s == "central" else [(3, 2), (1, 6)]
        assert results[s, "split"] == results[s, "local"] == expected
    assert paths["central", "through"][11:] == paths["identity", "through"][11:]
    for mode in ("through", "intercept", "replace"):
        assert receiver["central", mode] == receiver["identity", mode]
    print(
        "Common inlet: both payments reach 33 on contact 11, then the receiver exit on 42."
    )
    print(
        "Separate inlets: both paid flights take 46 contacts and both panels distinguish their origins."
    )
    print("All ten histories, local replacements and four-receiver surveys verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
