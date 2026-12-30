"""Read the actual pair, the selected outgoing payment and the shared analyzer independently."""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
VERTEX = run_path(str(HERE.parent / "read.py"))
load = VERTEX["load"]
A, INLET, B = 32670734, 32670733, 32670729
C, D = 32670731, 33358352


def tickets(path, chart):
    pages = defaultdict(bytearray)
    for u, v in zip(path, path[1:]):
        pages[u].append(chart[str(u)][0].index(v))
        pages[v].append(3 + chart[str(v)][1].index(u))
    return {str(u): page.hex() for u, page in pages.items()}


def concatenate(before, after):
    return {
        u: before.get(u, "") + after.get(u, "") for u in before.keys() | after.keys()
    }


def main():
    panel = load(HERE / "releases.json.gz")
    original = load(VERTEX["standard"]["PAIRED"] / "books.json.gz")
    controls = load(HERE.parent / "controls.json.gz")
    paths, chart = panel["paths"], panel["chart"]
    sites = original["sites"]
    rim = sites[6:12]
    weights = VERTEX["signed"]["effective_meter"](sites[:12])
    field = {"out": [A, B], "in": [B, A], "zero": []}
    signal = {"out": [C], "in": [B, D], "zero": [B, A, C]}
    assert [p[0] for p in paths] == rim
    assert all(p[-2:] == [INLET, A] and len(set(p)) == len(p) for p in paths)
    assert [len(p) - 1 for p in paths] == [4, 27, 22, 17, 12, 7]
    for mode, control in panel["dark"].items():
        assert control["field"] == tickets(field[mode], chart)
        assert control["one"] == [{}] * 6
        assert control["two"] == [tickets(p + signal[mode], chart) for p in paths]

    enrolled = {key for key, (event, _) in controls.items() if event}
    assert set(panel["cases"]) == enrolled and len(enrolled) == 210
    pairs = list(combinations_with_replacement(range(6), 2))
    counts = Counter()
    early_changes = Counter()
    lost = Counter()
    views = defaultdict(set)
    for key, case in panel["cases"].items():
        n, axis = map(int, key.split("/"))
        event, _ = controls[key]
        paid = original["pairs"][n][pairs.index((axis, axis + 3))]
        assert case["science"] == {str(sites[int(i)]): s for i, s in paid.items()}
        start = [1] * 6 + [0] * 18
        start[axis] += 1
        start[axis + 3] += 1
        cut, meetings, _ = VERTEX["decode"](
            event["prefix"], start, sites, original["chart"]
        )
        vertex = event["worker"]
        assert (
            meetings == [(vertex, len(bytes.fromhex(event["prefix"][str(vertex)])))]
            and cut[vertex] == 3
        )
        ends = VERTEX["assays"](event["assays"], sites, original["chart"])
        assert list(ends) == case["ends"]
        whole = {weights[6 + i] for i in ends} == {1, -1}
        assert set(case["responses"]) == set(field)
        for mode, trial in case["responses"].items():
            assert trial["drive"] == tickets(field[mode], chart)
            for (j, other), shot in zip(
                (ends, ends[::-1]), trial["shots"], strict=True
            ):
                path = paths[j]
                release = shot["release"]
                assert release == tickets(path + signal[mode], chart)
                assert release == panel["dark"][mode]["two"][j]
                expected = concatenate(case["science"], release)
                prefix = {str(sites[int(i)]): w for i, w in event["prefix"].items()}
                assert concatenate(prefix, shot["postvertex"]) == expected
                early = shot["passage"]
                changed = {
                    u
                    for u in expected.keys() | early.keys()
                    if early.get(u) != expected.get(u)
                }
                assert changed <= {str(h) for h in sites[:6]}
                early_changes[mode] += bool(changed)
                has_meeting = False
                for i, worker in enumerate(sites[:6]):
                    work = start[i] - 1
                    for word in bytes.fromhex(early.get(str(worker), "")):
                        work += 1 if word >= 3 else -1
                        assert 0 <= work <= 2
                        has_meeting |= work == 2
                if not has_meeting:
                    lost[mode, whole] += 1
                unsuccessful, receipt = shot["partner"]
                assert unsuccessful == {"books": {}, "status": 8}
                partner = rim[other]
                outgoing = chart[str(partner)][0][
                    int(receipt["books"][str(partner)], 16)
                ]
                assert receipt == {
                    "books": tickets([partner, outgoing], chart),
                    "status": 0,
                }
                assert str(partner) not in release
                record = release[str(A)]
                views[mode, weights[6 + j]].add(record)
                counts[whole] += 1
    assert counts == {True: 378, False: 882}
    assert early_changes == {"in": 0, "out": 420, "zero": 0}
    assert lost == {("out", True): 78, ("out", False): 198}
    for mode in field:
        expected = tickets([INLET, A] + signal[mode], chart)[str(A)]
        assert views[mode, 1] == views[mode, -1] == {expected}
        print(mode, "analyzer's post-drive page:", expected)
    assert len(set.union(*(views[mode, 1] for mode in field))) == 3
    print("210 live two-unit meetings; 63 oppositely signed whole-unit pairs.")
    print("1,260 one-output continuations per timing, 378 at the whole-unit pairs.")
    print("Pre-arming the outward current lost a meeting in 276/420 continuations.")
    print(
        "All 1,260 post-vertex free passages equal the original science plus the late redemption."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
