"""Rebuild one regional correlation and the paid two-bit report from local receipts."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import pairwise
from math import log, log2
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
GUIDE = HERE.parents[1]
SIX = GUIDE.parents[1]
PHASE = SIX.parents[1]
CHANNEL = run_path(str(PHASE / "read.py"))
source = CHANNEL["SOURCE"]
KEYS = ("00/11", "01/10", "10/01", "11/00")


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def tapes(frames):
    homes = set().union(*(f.keys() for f in frames))
    return {
        int(h): b"".join(bytes.fromhex(f.get(h, "")) for f in frames) for h in homes
    }


def paired(book, roster):
    """Match the nth payment, its payload and the receiving door on every working link."""
    debit = defaultdict(bytearray)
    credit = defaultdict(bytearray)
    for h, tape in book.items():
        for w in tape:
            tag, op = divmod(w, 8)
            assert op < 6
            if op < 3:
                v = roster[str(h)]["doors"][op]
                if v is not None:
                    debit[h, v].append(tag)
            else:
                u = roster[str(h)]["incoming"][op - 3]
                assert u is not None
                credit[u, h].append(tag)
    assert debit == credit


def report(row, receipt, expected, roster):
    book = tapes([receipt])
    paired(book, roster)
    path = row["path"]
    z = row["z"]
    ack = row["ack"]
    rails = (path[:4], list(reversed(path[3:])))
    entries = {}
    for h in [*path, ack]:
        entries[h] = [
            (
                op < 3,
                roster[str(h)]["doors"][op]
                if op < 3
                else roster[str(h)]["incoming"][op - 3],
            )
            for w in book[h]
            for op in [w % 8]
        ]
    # A relay's predecessor burst closes at the relay's first issue.
    for route, bit in zip(rails, expected, strict=True):
        count = 1 + bit
        assert entries[route[0]].count((True, route[1])) == count
        for prev, h, nxt in zip(route, route[1:], route[2:]):
            issue = next(i for i, e in enumerate(entries[h]) if e[0])
            assert entries[h][:issue].count((False, prev)) == count
            assert entries[h].count((True, nxt)) == count
    end = entries[z]
    assert (
        end[-1] == (False, ack) and end.count((False, ack)) == 1 and (True, ack) in end
    )
    assert entries[ack].index((False, z)) < entries[ack].index((True, z))
    observed = tuple(end.count((False, p[-2])) - 1 for p in rails)
    assert observed == expected
    return tuple(v for payer, v in end if not payer), sum(
        1 for tape in book.values() for w in tape if w % 8 < 3
    )


def natural(width, sources):
    R = run_path(str(SIX / "read.py"))
    src, panels, original = sources
    new = load(SIX / "books.json.gz")[width]
    old = load(SIX.parents[2] / "books.json.gz")[width]
    dates = load(PHASE / "dates.json.gz")[width]
    streams = R["held_streams"](new, old, original[width], src, panels[width], dates)
    counts = {}
    for name, sequence in streams.items():
        c = Counter(f"{a}/{b}" for a, b in pairwise(sequence))
        counts[name] = tuple(c[key] for key in KEYS)
    return counts


def main():
    archive = load(HERE / "books.json.gz")
    fixed = load(GUIDE / "books.json.gz")
    parent = load(PHASE / "books.json.gz")
    full = load(PHASE / "dates.json.gz")
    src, _, panels, original = source["source_books"]()
    for width, r in archive.items():
        R = r["roster"]
        z = r["z"]
        stages = r["cases"]
        bymode = defaultdict(list)
        geometry = {}
        zbooks = set()
        returns = Counter()
        charges = []
        codes = CHANNEL["date_decoder"](full[width]["tests"]["00/00"], z)
        for key in KEYS:
            s, x = key.split("/")
            bits = tuple(map(int, s))
            old = parent[width]["shots"][key]
            ref = full[width]["tests"][key]["ordinary"]
            nomark = stages[key]["never"]
            assert [*nomark["layers"], *nomark["through"]] == [
                src["cases"][s]["pre"],
                *old["frames"],
            ]
            assert nomark["report"] == ref["words"]
            for mode, shot in stages[key].items():
                assert tuple(
                    CHANNEL["donor_bits"](f, r["hubs"]) for f in shot["layers"]
                ) == (bits, tuple(map(int, x)))
                frames = [*shot["layers"], *shot["through"], shot["report"]]
                replay = CHANNEL["Reader"](
                    panels[width]["settings"]["both"]["marks"], R
                )
                for i, f in enumerate(frames):
                    if {"early": 0, "between": 1, "late": 2}.get(mode) == i:
                        for h, marker in zip(r["hubs"], (1, 4), strict=True):
                            replay.labels[h] |= marker
                    if i == len(frames) - 1:
                        assert replay.credit[z] == 9
                        for j, (h, writer, stamp) in enumerate(shot["meters"]):
                            assert replay.snapshot(h)[1][j // 3] == [writer, stamp]
                    replay.follow(f)
                assert replay.credit[z] == shot["z_start"]
                book = tapes(frames)
                for f in frames:
                    paired(tapes([f]), R)
                bymode[mode].append(book)
                p = CHANNEL["receipts"](shot["report"][str(z)])
                assert CHANNEL["decode"](p, codes) == (1, 1)
                assert shot["meters"] == ref["meters"] and shot["z_start"] == 17
                zbooks.add(book[z])
                flags = []
                for i, (h, donor, m) in enumerate(
                    zip(r["witness"], r["hubs"], (1, 4), strict=True)
                ):
                    first = book[h][0]
                    assert first % 8 == 3 + R[str(h)]["incoming"].index(donor)
                    flags.append(int((first >> 3 & m) == 0))
                expected = {
                    "early": (0, 0),
                    "late": (1, 1),
                    "never": (1, 1),
                    "between": bits,
                }[mode]
                assert tuple(flags) == expected
                for how, columns in shot["assays"].items():
                    reference = fixed[width]["cases"][key]["settings"][how]["book"][
                        "columns"
                    ]["96"]
                    assert columns == reference == geometry.setdefault(how, columns)
                for setting, receipt in shot["requests"].items():
                    sent = (
                        (1 - expected[0], expected[1])
                        if setting == "flip"
                        else expected
                    )
                    incoming, cost = report(r, receipt, sent, R)
                    assert len(incoming) == 3 + sum(sent)
                    returns[shot["z_start"] + len(incoming)] += 1
                    charges.append(cost)
        assert len(zbooks) == 1
        bad = r["extra_marker"]
        replay = CHANNEL["Reader"](panels[width]["settings"]["both"]["marks"], R)
        for h in r["hubs"]:
            replay.labels[h] |= 16
        for stage in bad["stages"]:
            replay.follow(stage)
        for index, (h, author, stamp) in enumerate(bad["meters"]):
            assert (author, stamp) == (None, 0)
            assert replay.snapshot(h)[1][index // 3] is None

        for mode, books in bymode.items():
            allsites = set().union(*books)
            patterns = Counter()
            for h in allsites:
                words = [q.get(h, b"") for q in books]
                patterns[tuple(words.index(w) for w in words)] += 1
            constant = (0, 0, 0, 0)
            n = 101 if width == "3" else 130
            assert len(allsites) == n
            assert patterns == (
                {constant: n}
                if mode != "between"
                else {constant: n - 10, (0, 0, 2, 2): 5, (0, 1, 0, 1): 5}
            )
        # The signed likelihood ratio cannot be fitted by separate whole-journal scores:
        # every site's word is constant, a function of the first bit, or a function of the second.
        plus = (3, 1, 1, 3)
        minus = (1, 3, 3, 1)
        ratios = tuple(F(a, b) for a, b in zip(plus, minus))
        assert (
            ratios[0] * ratios[3] / (ratios[1] * ratios[2]) == 81
            and sum(plus) == sum(minus) == 8
        )
        for pop in (plus, minus, (2, 2, 2, 2), (4, 0, 0, 4), (0, 4, 4, 0)):
            assert pop[0] + pop[1] == pop[0] + pop[2] == 4
        cohorts = natural(width, (src, panels, original))
        if width == "5":
            observed_early = cohorts["early 49-72"]
            observed_late = cohorts["ordinary 49-72"]
            assert observed_early == (2, 3, 1, 3) and observed_late == (1, 2, 3, 2)
            early = [F(n, sum(observed_early)) for n in observed_early]
            late = [F(n, sum(observed_late)) for n in observed_late]
            likelihoods = [p / q for p, q in zip(early, late, strict=True)]
            cross = likelihoods[0] * likelihoods[3] / (likelihoods[1] * likelihoods[2])
            assert likelihoods == [F(16, 9), F(4, 3), F(8, 27), F(4, 3)] and cross == 6
            divergence = sum(
                p * log(ratio) for p, ratio in zip(early, likelihoods, strict=True)
            )
            print(
                f"Held wide date-11 conditional cohorts: D(early || late)={divergence:.9f} nats, signed interaction ln(6)={log(cross):.9f} nats."
            )
        if width == "3":
            assert cohorts["early first"] == (1, 1, 1, 1) and cohorts[
                "ordinary 73-96"
            ] == (2, 1, 1, 0)
            actual = 2 * (-F(3, 4) * log2(F(3, 4)) - F(1, 4) * log2(F(1, 4))) - 1.5
            p = [F(k, 4) for k in cohorts["ordinary 73-96"]]
            d = sum(v * log2(4 * v) for v in p if v)
            assert d == 0.5
            print(
                f"Date-11 ticket cohorts: D(held || discovery)={d} bit; discovery 0 vs held {actual:.9f} bits of mutual information."
            )
        print(
            f"Collar {width}: {n} identical unmarked compact journals; 5 left only and 5 right only with interlayer marks. Z closing-credit counts {dict(sorted(returns.items()))}, {min(charges)}–{max(charges)} actual transfers across reporting controls."
        )
    print(
        f"At fixed surveyed geometry D(P+ || P−) = (ln 3)/2 = {log(3) / 2:.9f} nats. Signed interaction contrast 4 ln 3."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
