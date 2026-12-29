"""Read the parent job prices, the late complementary branch and three guide probes."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
TRI = runpy.run_path(str(HERE.parent / "read.py"))
BASE, PAIR, decode = (TRI[k] for k in ("BASE", "PAIR", "decode"))
load, price = BASE["load"], BASE["PRICES"]
words = PAIR["local_words"]


def final_panel(row):
    return row["cuts"][-1]["panel"] if row["cuts"] else row["admission"]


def menu(raw, u):
    tasks = raw[str(u)][:3]
    costs = {door: funds for funds, door, *_ in tasks}
    return tuple(costs[door] for door in range(3))


def join(left, right):
    return {u: left.get(u, "") + right.get(u, "") for u in left.keys() | right.keys()}


def continuation(row, roster, prefix, base):
    """Verify the local clock and ticket ordinal of every price quotation."""
    traffic, credits = decode(prefix, roster)
    state = price(row["cold"], roster, traffic, credits)
    assert state == base
    expected = {u: (n + row["grants"].count(u), h) for u, (n, h) in state.items()}
    assert price(row["admission"], roster, traffic, credits) == expected
    for cut in row["cuts"]:
        paid, dates = decode(cut["entries"], roster)
        incomes = Counter()
        spends = Counter()
        for (u, v), count in paid.items():
            spends[u] += count
            incomes[v] += count
        for u, before in expected.items():
            n, h = before
            assert n + incomes[u] - spends[u] >= 0
            expected[u] = n + incomes[u] - spends[u], (h + spends[u]) % 3
        traffic.update(paid)
        credits.update(dates)
        assert price(cut["panel"], roster, traffic, credits) == expected
    return expected


def check():
    tri = load(HERE.parent / "books.json.gz")
    full = load(HERE / "books.json.gz")
    survey = load(HERE / "survey.json.gz")
    ring, rim = tri["ring"], tri["rim"]
    source = ring[2]
    sites = ring + rim
    probes, targets, markers = (survey[k] for k in ("probes", "targets", "markers"))
    assert probes == [ring[5], 33363971, ring[0]]
    assert targets == [ring[4], rim[2], ring[1]]
    assert markers == [rim[4], 33363973, rim[1]]
    assert len(tri["groups"]) == len(full["groups"]) == len(survey["groups"]) == 2
    savings = []
    for g, triple_group, sg in zip(
        tri["groups"], full["groups"], survey["groups"], strict=True
    ):
        roster = triple_group["roster"]
        assert all(roster[u] == chart for u, chart in g["roster"].items())
        cases = g["cases"]
        groups = set()
        triple_guide = {}
        for h in range(3):
            k = (h + 2) % 3
            pair = cases[f"{h}/2"]
            donor = cases[f"{k}/1"]
            row = triple_group["cases"][str(h)]
            triple, late, bypass, quiet = (
                row[n] for n in ("triple", "late", "bypass", "quiet")
            )
            assert triple["grants"] == [source] * 3 and late["grants"] == [source]
            assert (
                bypass["grants"] == [roster[str(source)][0][k]]
                and quiet["grants"] == []
            )
            assert row["pair"] == words(pair)
            assert triple["cold"] == pair["cold"]
            initial = price(triple["cold"], roster, Counter(), Counter())
            triple_end = continuation(triple, roster, {}, initial)
            paid, dates = decode(words(pair), roster)
            cut = price(final_panel(pair), roster, paid, dates)
            assert late["cold"] == quiet["cold"] == bypass["cold"] == final_panel(pair)
            assert continuation(late, roster, row["pair"], cut) == triple_end
            assert continuation(quiet, roster, row["pair"], cut) == cut
            bypass_end = continuation(bypass, roster, row["pair"], cut)
            assert all(triple_end[u] == bypass_end[u] for u in sites if u != source)
            assert triple_end[source] == (1, h) and bypass_end[source] == (1, k)
            assert words(late) == words(donor)
            assert join(row["pair"], words(late)) == words(triple)
            assert final_panel(late) == final_panel(triple)
            assert words(quiet) == {}
            assert [x for x in bytes.fromhex(words(triple)[str(source)])] == [
                h,
                (h + 1) % 3,
                k,
            ]
            before = menu(pair["cold"], source)
            after = menu(final_panel(pair), source)
            assert sorted(before) == [1, 2, 3] and sorted(after) == [1, 2, 3]
            assert (
                menu(donor["cold"], source) == after
                and menu(final_panel(donor), source) == before
            )
            delta = tuple(x - y for x, y in zip(before, after, strict=True))
            savings.append(delta)
            assert menu(final_panel(triple), source) == before
            for u in sites:
                if u == source:
                    continue
                # The guide's entire compact science record and first prices at
                # its own three doors belong to at most one contributing branch.
                t, p, single = (
                    words(run).get(str(u), "") for run in (triple, pair, donor)
                )
                reading = (t, menu(triple["cold"], u), menu(final_panel(triple), u))
                assert triple_guide.setdefault(u, reading) == reading
                assert not (p and single) and (p or single) == t
                run, idle = (pair, donor) if p else (donor, pair)
                assert menu(final_panel(run), u) == menu(final_panel(triple), u)
                assert menu(final_panel(idle), u) == menu(idle["cold"], u)
                assert (
                    menu(triple["cold"], u)
                    == menu(pair["cold"], u)
                    == menu(donor["cold"], u)
                )
            for n in range(4):
                active = [(h + j) % 3 for j in range(n)]
                science = triple if n == 3 else cases[f"{h}/{n}"]
                views = []
                for fake in (False, True):
                    trial = sg["cases"][f"{h}/{n}/{int(fake)}"]
                    assert trial["science"] == ({} if fake else words(science))
                    assert trial["grants"] == (
                        [markers[i] for i in active for _ in range(2)]
                        if fake
                        else [source] * n
                    )
                    traffic, credits = decode(trial["science"], sg["roster"])
                    assert len(trial["marks"]) == (n if fake else 0)
                    for i, mark in zip(
                        active if fake else [], trial["marks"], strict=True
                    ):
                        moved, stamp = decode(mark, sg["roster"])
                        assert moved == {(markers[i], targets[i]): 1}
                        traffic.update(moved)
                        credits.update(stamp)
                    assert all(
                        u not in {v for edge in traffic for v in edge} for u in probes
                    )
                    stamps = []
                    for u, v, book in zip(
                        probes, targets, trial["probes"], strict=True
                    ):
                        moved, stamp = decode(book, sg["roster"])
                        assert moved == {(u, v): 1}
                        traffic.update(moved)
                        credits.update(stamp)
                        stamps.append(credits[v])
                    counts = [
                        [
                            credits[u],
                            sum(
                                c
                                for (payer, target), c in traffic.items()
                                if payer == u
                            ),
                        ]
                        for u in probes + targets
                    ]
                    assert counts == trial["dates"]
                    assert trial["dates"][:3] == [[0, 1]] * 3
                    assert stamps == [1 + int(i in active) for i in range(3)]
                    views.append((trial["probes"], stamps))
                assert views[0] == views[1]
                groups.add(tuple(views[0][1]))
        assert len(groups) == 8
    assert savings == [(-1, -1, 2), (2, -1, -1), (-1, 2, -1)] * 2
    print(
        "All three pair/source price changes reverse on the omitted single. Both complete-turn controls match."
    )
    print(
        "Three initial probe issues identify all eight subsets on each priority. Source-off markers duplicate their tickets and dates."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
