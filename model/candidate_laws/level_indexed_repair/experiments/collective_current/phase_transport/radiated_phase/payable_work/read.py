"""Price every job from raw local holdings, questions and bilateral signed answers."""

from collections import Counter
from itertools import groupby
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
U, J = "62737", "62832"


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def credits(word):
    return sum(w % 8 >= 3 for w in word)


def events(book):
    return {h: bytes.fromhex(raw) for h, raw in book.items()}


def available(initial, word):
    return max(0, initial + 2 * credits(word) - len(word) - 1)


def verify(payer, signed, prefix, charts):
    n = Counter()
    word = prefix[payer]
    debit = len(word) - credits(word)
    last = next(w % 8 for w in reversed(word) if w % 8 < 3)
    for k, (p, q, w, r, issue, receipt) in enumerate(signed, 1):
        slot = (last + k) % 3
        assert w == slot and p == payer and q == charts[p][0][slot]
        n[q] += 1
        assert (
            r == 3 + charts[q][1].index(p)
            and issue == debit + k
            and receipt == credits(prefix[q]) + n[q]
        )


def main():
    assays = load(HERE / "assays.json.gz")
    neighbour = load(HERE / "payee.json.gz")
    shutters = load(HERE / "shutter.json.gz")
    terminal = load(HERE / "terminal.json.gz")
    geometry = run_path(str(HERE.parent / "layout.py"))["LAB"]["discs"]
    src = load(HERE.parent / "wider.json.gz")
    assert len(assays) == len(neighbour) == 20 and assays.keys() == neighbour.keys()
    for key, row in assays.items():
        rev, sd, arm = key.split("/")
        delay = int(sd)
        genuine = arm in ("both", "swapped")
        d = neighbour[key]
        cohort = src[f"202/44/{rev}/{sd}"]
        original = events(cohort[arm]["books"])
        assert (
            d["station"] == J
            and row["clock"] == "63112"
            and d["charts"][U] == row["chart"]
        )
        chart = d["charts"]
        init = d["initial"]
        stream = original[U]
        clock = 3 + chart[U][1].index(row["clock"])
        p = 6 + delay
        for t in range(5, 10):
            g = row["gates"][str(t)]
            w = stream[: g["length"]]
            assert w.count(clock) == t and w[-1] >= 3 and stream[g["length"]] < 3
            pref = events(d["at"][str(t)])
            assert (
                all(
                    raw == original[h][: len(raw)]
                    for h, raw in pref.items()
                    if h in original
                )
                and pref[U] == w
            )
            measured = available(init[U], w)
            assert measured == 2 + int(genuine and t == p) - int(genuine and t == p + 1)
            for name, gain in (("turn", 0), ("gain", 1)):
                act = g[name]
                offered = measured + gain
                assert act["refused"] == list(range(min(offered, 3), 3))
                assert len(act["tickets"]) == 3 and len(act["extra"]) == max(
                    offered - 3, 0
                )
                verify(U, act["tickets"] + act["extra"], pref, chart)
                assert {v[1] for v in act["tickets"]} == set(chart[U][0])
        for t in (p, p + 1):
            window = d["post"][str(t)]
            pre = events(window["prefix"])
            assert pre[U] == stream[: row["post"][str(t)]]
            assert all(
                raw == original[h][: len(raw)]
                for h, raw in pre.items()
                if h in original
            )
            jobs = window["jobs"]
            assert (
                len(jobs) == available(init[J], pre[J]) == 2 + int(genuine and t == p)
            )
            verify(J, jobs, pre, chart)
            quiet = events(neighbour[f"{rev}/{sd}/blank"]["post"][str(t)]["prefix"])
            # Compare all three inlet creditors, not merely this detector's deposit.
            delta = Counter(pre[J])
            delta.subtract(quiet[J])
            assert {w: n for w, n in delta.items() if n} == (
                {3: 1} if genuine and t == p else {}
            )
            assert chart[J][1][0] == U
            if genuine and t == p:
                assert pre[J][:-3] == quiet[J][:-2]
                assert pre[J][-3:] == bytes((3, 4, 5)) and quiet[J][-2:] == bytes(
                    (4, 5)
                )
            cut = events(d["at"][str(t)])
            shutter = shutters[key][str(t)]
            assert shutter["pass"] == shutter["restore"] == window
            held = events(shutter["hold"]["prefix"])
            before = cut[U]
            issued = pre[U][len(before) :]
            assert len(issued) in (1, 2, 3) and all(x < 3 for x in issued)
            lost = chart[U][0][issued[-1]]
            assert lost == (J if genuine and t == p else "62742")
            assert held[U] == pre[U][:-1] and held[U][: len(before)] == before
            for h in pre:
                if h == U:
                    continue
                if h != lost:
                    assert held[h] == pre[h]
                    continue
                after = pre[h][len(cut[h]) :]
                slot = 3 + chart[h][1].index(U)
                assert after.count(slot) == 1
                assert held[h] == cut[h] + after.replace(bytes([slot]), b"", 1)
            jobs_after = shutter["hold"]["jobs"]
            assert len(jobs_after) == available(init[J], held[J]) == 2
            assert [v[1] for v in jobs_after] == ["62839", "62793"]
            verify(J, jobs_after, held, chart)
        # Include every event from the positive intake through the negative
        # issue group, including the intermediate clockless intake and issues.
        base = row["post"][str(p - 1)]
        # Start at the first receipt of the crest intake (after its prior issue).
        at = row["gates"][str(p)]["length"]
        first = next(i + 1 for i in range(at - 1, -1, -1) if stream[i] < 3)
        assert base <= first
        wave = stream[first : row["post"][str(p + 1)]]
        turns = [len(list(g)) for out, g in groupby(wave, lambda w: w < 3) if out]
        assert turns == ([3, 1, 1] if genuine else [2, 1, 2])
        assert Counter(w % 8 for w in wave if w < 3) == {0: 2, 1: 2, 2: 1}
        assert (row["third"] is not None) == genuine
        if not genuine:
            continue
        z = row["third"]
        assert z["tick"] == p and z["payee"] == J
        pf = events(d["post"][str(p)]["prefix"])
        s = pf[U]
        j = pf[J]
        assert z["prefix"] == {h: pf[h].hex() for h in (U, J)}
        assert z["ordinal"] == [len(s) - credits(s), credits(j)]
        assert s[-3:] == bytes((0, 1, 2)) and chart[U][0][2] == J
        assert s.count(2) == j.count(3) and j[-3:] == bytes((3, 4, 5))
        assert z["restored_jobs"] == z["pass_jobs"] == d["post"][str(p)]["jobs"]
        assert z["held_jobs"] == z["pass_jobs"][:-1]
        assert [job[1] for job in z["pass_jobs"]] == ["62839", "62793", U]
        for h in (U, J):
            field = "detector" if h == U else "payee"
            assert pf[h] + bytes.fromhex(z["branches"]["pass"][field]) == original[h]
        steady = z["branches"]["pass"]
        held = z["branches"]["hold"]
        for h, br in enumerate((steady, held)):
            assert br["budget"][1] == z["initial"][1] + h + br["to_collectors"]
            assert sum(br["budget"]) == sum(z["initial"])
        assert steady["budget"] == held["budget"] == row["final"]
        assert steady["to_collectors"] == held["to_collectors"] + 1
        district = geometry["region"]["region"](32590, 47 + 4 * int(rev))
        reports = {}
        for mode in ("pass", "hold"):
            channels = {}
            for sh, k, sv, inside, count in terminal[key][mode]:
                source, dest = int(sh), int(sv)
                assert (
                    count > 0
                    and 2 * geometry["near"](source // 2)[k] + 1 - source % 2 == dest
                )
                assert inside == (dest // 2 in district or dest // 2 in (0, 3))
                assert not inside or dest // 2 % 257 == 139
                assert (source, k) not in channels
                channels[source, k] = (dest, inside, count)
            assert (
                sum(x[2] for x in channels.values())
                == z["branches"][mode]["to_collectors"]
            )
            reports[mode] = channels
        diff = Counter({k: v[2] for k, v in reports["pass"].items()})
        diff.subtract({k: v[2] for k, v in reports["hold"].items()})
        change = {k: x for k, x in diff.items() if x}
        payer, side, dest, internal = (
            (64008, 1, 64015, True) if rev == "0" else (37159, 2, 37152, False)
        )
        assert change == {(payer, side): 1}
        assert reports["pass"][payer, side][:2] == (dest, internal)
        assert (dest // 2 % 257 == 139) == internal
        print(
            "Changed outlet(s)",
            sorted(
                (k, reports["pass"].get(k, reports["hold"].get(k))[:2], v)
                for k, v in change.items()
            ),
        )
        print(
            key,
            "bills 0/2 vs 1/1; third payee jobs 3/2 vs 2/2;",
            "remaining ordinary outlet payments",
            steady["to_collectors"],
            held["to_collectors"],
        )


if __name__ == "__main__":
    assert __debug__
    main()
