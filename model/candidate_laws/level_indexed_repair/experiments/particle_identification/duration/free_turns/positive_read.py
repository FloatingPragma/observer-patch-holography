"""What 44 can identify from its own two receipts and the pages they delivered."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "page_read.py"))
K, M, C, STAMP = (W[k] for k in ("K", "M", "C", "STAMP"))


def credit(sample):
    # The bank displays the last credit of the intake. Count back to the
    # individual receipt from 27 using only the other receipts in that intake.
    return sample[0] - sample[1]


def detector(samples):
    if len(samples) != 2:
        return None
    reply = samples[1]
    a, b = reply[3]
    return {(76, True, False): 6, (76, False, True): 7,
            (79, False, False): 3}.get((credit(reply), a == STAMP, b == STAMP))


def profiles(chart, pasts):
    single = C["R"]["load"]("two_clocks.json.gz",
                             "38d698be4412ed8d3192e2fbadad77bb78951cd8b7d8e89407b15182644e693d")
    double = C["R"]["load"]("peer.json.gz",
                             "15ac7cdcd3be696cd5423ec882d6e04e094e423c7a7328daa042729f58d58950")
    for group in (single, double):
        for v, ports in M["read_chart"](group).items():
            assert chart.setdefault(v, ports) == ports
    for z, row in single["cases"].items():
        for k in ("10", "69"):
            clear = pasts[k].isdisjoint({int(z), *map(int, row["prior"]["books"])})
            yield f"{z}+{k}", row["prior"]["books"], row[k], clear
    for key, row in double["cases"].items():
        pre = row["prior"]["books"]
        clear = pasts["10"].isdisjoint(set(map(int, pre)) | set(map(int, key.split("/"))))
        yield key, pre, row["trial"], clear


def duration(chart, prior, trial, fit, units):
    if 0 in bytes(op & 7 for op in bytes.fromhex(prior.get("27", ""))):
        assert chart[27][0][0] == 44
        return "prior"
    edges = list(K["charge"](chart, W["plain"](trial["books"]), trial["purchase"][0]))
    full = K["ROUTES"][12]
    hits = []
    for m, route in ((3, K["ROUTES"][44]), (6, full[:10]+full[12:]), (7, full)):
        terms = K["trace"](edges, route)
        if None not in terms:
            assert all(K["equal"](fit, terms, unit, m) for unit in units)
            hits.append(m)
    assert len(hits) <= 1
    return hits[0] if hits else None


def main():
    chart, panels = K["purchases"]()
    fit, at44, at14, _ = K["calibrate"](chart, panels)
    pasts = {k: set(M["past"](chart, panels["6"][k]["books"], (27, 44, 2)))
             for k in ("10", "69")}
    cases = C["R"]["load"]("positive.json.gz",
                            "41e9600672d70680f982769073b50734c85db45e465fbc170525169f61a41ac6")
    eligible, outside = Counter(), Counter()
    control = {}
    seen = set()
    for key, pre, trial, clear in profiles(chart, pasts):
        seen.add(key)
        records = cases[key]
        guess = detector(records)
        time = duration(chart, pre, trial, fit, (at44, at14))
        signed = W["together"](pre, trial["books"])
        payers = [chart[44][1][(t & 7)-3] for t in signed["44"] if (t & 7) >= 3]
        assert [credit(r) for r in records] == [i for i, p in enumerate(payers, 74) if p == 27][:2]
        if not clear:
            if time == "prior" and guess:
                # A guard found after scoring. It preserves all primary calls.
                assert guess == 3 and credit(records[0]) in (74, 75)
            if time in (3, 6, 7) and guess:
                assert time == guess
                assert credit(records[0]) == (76 if guess == 3 else 74)
            outside[time, guess] += 1
            continue
        assert guess == time and time in (3, 6, 7)
        assert credit(records[0]) == (76 if time == 3 else 74)
        assert records[0][3] == [0, 0]
        if time == 3:
            assert records[1][:2] == [80, 1]
            assert records[1][3] == [0, 0]
        else:
            assert records[1][:2] == [76, 0]
            direct = [chart[5][1][(x & 7)-3] for x in signed["5"] if (x & 7) >= 3]
            assert direct[:3] == ([12, 0, 14] if time == 6 else [12, 14, 0])
            assert records[1][3] == ([STAMP, (158 << 32)+15] if time == 6 else [0, STAMP])
            if "/" in key:
                assert records[1][2] == [159 if time == 6 else 160, 164]
        eligible[time, records[1][2][0]] += 1
        if key in ("21+10", "307+10"):
            control[key] = signed["44"], [r[:3] for r in records]
    assert control["21+10"] == control["307+10"]
    assert seen == cases.keys() and len(seen) == 1088
    assert eligible == {(6, 159): 192, (7, 159): 193, (7, 160): 186, (3, 156): 204}
    assert outside == {("prior", None): 208, ("prior", 3): 42, (None, None): 30,
                       (6, None): 12, (6, 6): 7, (7, 7): 4, (3, 3): 10}
    print(eligible, outside)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
