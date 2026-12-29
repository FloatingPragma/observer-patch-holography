"""Rebuild all directed marginal work counts from the paid and unassayed flight books."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EX = run_path(str(HERE.parent / "excursions.py"))
WORK = EX["WORK"]
load = EX["load"]


def payments(tape, local, chart):
    sent, heard = defaultdict(bytearray), defaultdict(bytearray)
    amounts = Counter()
    for k, hexwords in tape.items():
        h = int(k)
        hand = local[k][0]
        for code in bytes.fromhex(hexwords):
            payload, port = divmod(code, 8)
            if port < 3:
                assert port == hand
                hand = (hand + 1) % 3
                v = chart[k]["doors"][port]
                amounts[h, port] += 1
                if v is not None:
                    sent[h, v].append(payload)
            else:
                assert port < 6
                u = chart[k]["incoming"][port - 3]
                assert u is not None
                heard[u, h].append(payload)
    assert sent == heard
    return amounts


def assay(view, chart, sites):
    base = payments(view["control"], view["local"], chart)
    out = {}
    assert set(view["columns"]) == {str(h) for h in sites}
    for h in sites:
        total = payments(view["columns"][str(h)], view["local"], chart)
        total.subtract(
            base
        )  # Counter subtraction via '-' would silently drop a negative count.
        assert all(v >= 0 for v in total.values())
        out[h] = +total
    return out


def squared(response, sites):
    def issues(payer, station):
        return sum(response[payer][station, port] for port in range(3))

    return tuple(
        Fraction(issues(i, i) + issues(j, j) - issues(i, j) - issues(j, i), 288)
        for i, j in combinations(sites, 2)
    )


def length(edges, multiplicities):
    return sum(
        (
            WORK["exact"](n) * WORK["sqrt_enclosure"](value)
            for n, value in zip(multiplicities, edges[:3], strict=True)
        ),
        WORK["exact"](0),
    )


def main():
    data = load(HERE / "books.json.gz")
    archive = load(EX["LABDIR"] / "extension" / "books.json.gz")
    opening = load(EX["LABDIR"].parent / "books.json.gz")
    audited = 0
    for width, date, name, landmarks, _, best in EX["cases"]():
        key, (i, shot, first, last, credit), oldlo, oldhi = best[1]
        assert key == (2, 2, 2)
        r = data[width]["records"][name]
        sites = landmarks[:4]
        sender = landmarks[i]
        assert (
            r["landmarks"],
            r["anchor"],
            r["shot"],
            r["first"],
            r["last"],
            r["credit"],
        ) == (landmarks, i, shot, first, last, credit)
        chart = data[width]["roster"]
        cuts = r["cuts"]
        assert set(cuts) == {
            "before",
            "after",
            *(str(k) for k in range(first, last + 1)),
        }
        ext = archive[width]
        held = ext["rows"][ext["settings"][name]][i][shot - 25]
        route = EX["R"]["check_ray"](sender, r["start"], held, landmarks, ext["roster"])
        assert (
            route[first] == route[last] == sender
            and sender not in route[first + 1 : last]
        )
        assert all(
            cuts[k]["control"] == {} and cuts[k]["owner"] == []
            for k in ("before", "after")
        )
        assert r["start"] == [cuts["before"]["local"][str(v)][1] for v in landmarks]
        after = assay(cuts["after"], chart, sites)
        current = squared(after, sites)
        pre = squared(assay(cuts["before"], chart, sites), sites)
        original = WORK["geometry"](
            landmarks,
            opening[width]["roster"],
            opening[width]["cases"][name]["ordinary"]["book"],
            96,
        )[0]
        pre_len, now = length(pre, key), length(current, key)
        old = length(original, key)
        assert (old.lo, old.hi) == (oldlo, oldhi)
        path_counts = Counter()
        for cut in range(first, last + 1):
            view = cuts[str(cut)]
            assert view["owner"] == [route[cut]]
            assert tuple(route[cut:]) == WORK["TRACE"](
                route[cut], view["control"], chart
            )
            for h in sites:
                start_hand, start_credit, start_debit = cuts["before"]["local"][str(h)]
                issues = route[:cut].count(h)
                assert view["local"][str(h)] == [
                    (start_hand + issues) % 3,
                    start_credit + route[1 : cut + 1].count(h),
                    start_debit + issues,
                ]
            assert view["local"][str(sender)][1] == credit + int(cut == last)
            measured = assay(view, chart, sites)
            assert (
                measured == after
            )  # Every marginal signed door count, at all responding stations.
            if cut < last:
                a, b = route[cut : cut + 2]
                if a == sites[0] and b in sites[1:]:
                    path_counts[b] += 1
                if b == sites[0] and a in sites[1:]:
                    path_counts[a] += 1
            audited += 1
        assert tuple(path_counts[h] for h in sites[1:]) == key
        numerators = tuple(v * 288 for v in current)
        expected = {
            ("3", 1): (189, 190, 189, 279, 280, 277),
            ("3", 2): (188, 189, 188, 280, 278, 275),
            ("5", 1): (191, 188, 191, 281, 284, 283),
            ("5", 2): (190, 188, 189, 281, 282, 282),
        }
        assert numerators == expected[width, date] and current != pre
        assert (now - old).sign() == (-1 if (width, date) == ("5", 2) else 1)
        print(
            f"Collar {width}, date (1,{date}), sender …{str(sender)[-6:]} [{credit},{credit + 1}], launch {shot}, {last - first} transfers."
        )
        print(
            f"  Post-report {old.mid():.10f}; before launch {pre_len.mid():.10f}; from all {last - first + 1} live cuts {now.mid():.10f}, Δ={((now - old).mid()):+.10f}."
        )
    assert audited == 44


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
