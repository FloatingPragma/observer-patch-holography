"""Read bilateral work, observer clocks and possible grant assignments without the simulator."""

from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
from funding import assignments
from relay import past, strip, tape_graph

TRIGGER = {2000: 2007, 1833: 2000, 1896: 1903}
FORKS = (2000, 1896)


def project(row, cut):
    return {u: strip(row["pages"][u][: 2 * n]) for u, n in cut.items()}


def local(row, u):
    return [w % 8 for w in bytes.fromhex(row["pages"].get(str(u), ""))]


def work(row, u, graph, start, end):
    _, issues, receipts, credits = graph
    paid = {event: ticket for ticket, (event, _) in issues.items()}
    reading = []
    for k in range(start + 1, end + 1):
        ticket = paid[u, k]
        payer, payee, ordinal = ticket
        assert payer == u
        e = receipts[ticket][0]
        reading.append((payee, ordinal, credits[e], e))
    return reading


def gates(arm, members, chart):
    row = arm[members]
    graph = tape_graph(row["pages"], chart)
    marginal = {}
    for key, grant in row["grants"].items():
        u = int(key)
        n = grant["cut"].get(key, 0)
        if members != "after":
            assert grant["cut"] == row["heard"][key]
            words = local(row, u)[:n]
            gate = 3 + chart[key][1].index(TRIGGER[u])
            assert words.count(gate) == 1 and words[-1] == gate
        assert sum(w < 3 for w in local(row, u)[:n]) == grant["debits"]
        tasks = work(row, u, graph, n, grant["end"])
        assert len(tasks) == (1 if members == "after" else 2)
        marginal[u] = tasks[-1]
    return graph, marginal


def run():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    reference = json.loads(
        gzip.decompress((HERE.parents[1] / "books.json.gz").read_bytes())
    )
    chart = archive["aperture"]
    standard = {}
    for key, row in archive["standards"].items():
        u, previous, dose = map(int, key.split("/"))
        graph = tape_graph(row["pages"], chart)
        n = row["cut"].get(str(u), 0)
        assert sum(w < 3 for w in local(row, u)[:n]) == previous
        tasks = work(row, u, graph, n, len(local(row, u)))
        assert len(tasks) == dose
        standard[u, previous, dose] = [t[0] for t in tasks]
    for u in TRIGGER:
        for prior in (0, 1):
            assert standard[u, prior, 2][:-1] == standard[u, prior, 1]
    counts, causal, funding, long_payers = Counter(), Counter(), Counter(), Counter()
    joint_ack = Counter()
    examples = {}
    all_groups = archive["cases"]
    for setting, group in all_groups.items():
        guide, marks = setting.split("/")
        for case, arm in group.items():
            reference_shot = reference[guide]["cases"][case]
            plain = all_groups[guide + "/silent"][case]
            for label, row in arm.items():
                if marks != "silent":
                    assert {u: strip(raw) for u, raw in row["pages"].items()} == plain[
                        label
                    ]["pages"]
                    assert {k: v for k, v in row.items() if k != "pages"} == {
                        k: v for k, v in plain[label].items() if k != "pages"
                    }
                else:
                    assert all(strip(v) == v for v in row["pages"].values())
                # Recheck both payers and receivers, including the passive marks.
                tape_graph(row["pages"], chart)
            assert {
                u: strip(raw) for u, raw in arm["off"]["pages"].items()
            } == reference_shot["pages"]
            if marks != "silent":
                if case.startswith("0,2"):
                    for site in (2007, 1903) if marks == "gates" else (2004, 1900):
                        assert any(
                            w // 8
                            for w in bytes.fromhex(arm["both"]["pages"][str(site)])
                        )
                continue
            off = arm["off"]
            graph, both = gates(arm, "both", chart)
            for u in TRIGGER:
                k = str(u)
                row = arm[k]
                single_graph, single = gates(arm, k, chart)
                if k not in off["heard"]:
                    assert not single and row["pages"] == off["pages"]
                    continue
                cut = off["heard"][k]
                assert project(row, row["grants"][k]["cut"]) == project(off, cut)
                words = local(off, u)
                n = cut[k]
                following = []
                for word in words[n:]:
                    if word >= 3:
                        break
                    following.append(chart[k][0][word])
                prior = sum(v < 3 for v in words[:n])
                assert following == standard[u, prior, 1]
                full = work(row, u, single_graph, n, row["grants"][k]["end"])
                assert [t[0] for t in full] == standard[u, prior, 2]
                if u == 1833:
                    assert single[u][0] == 1838 and single[u][2] == 1
                else:
                    assert both[u][:3] == single[u][:3]
            if not case.startswith("0,2"):
                n = 0 if case == "sham" else 1
                assert len(both) == n and all(both[u][0] == TRIGGER[u] for u in both)
                counts[("blank" if n == 0 else "single")] += 1
                continue
            mode = case.split("/")[-1]
            assert set(both) == set(FORKS)
            returned = [u for u in FORKS if both[u][0] == TRIGGER[u]]
            expected = (
                list(FORKS) if mode == "joint" else [FORKS[0 if mode == "ij" else 1]]
            )
            assert returned == expected
            counts[mode] += 1
            parents = graph[0]
            cap = (1841, 2)
            cap_past = past(parents, cap)
            ack_before = {}
            for u, result in both.items():
                payee, _, credit, witness = result
                assert credit == 2 and cap not in past(parents, witness)
                key = "before" if witness in cap_past else "unordered"
                causal[guide, mode, key] += 1
                ack_before[str(u)] = witness in cap_past
                # Change just this detector's dose. The complete books agree up
                # to the switch with the other detector already in operation.
                other = arm[str(next(site for site in FORKS if site != u))]
                baseline = other["heard"][str(u)]
                grant = arm["both"]["grants"][str(u)]
                assert project(arm["both"], grant["cut"]) == project(other, baseline)
                start = baseline[str(u)]
                ordinary = local(other, u)[start:]
                paid = local(arm["both"], u)[start : grant["end"]]
                assert ordinary[0] == paid[0] and len(paid) == 2
                assert len(ordinary) == 1 or ordinary[1] >= 3
            if mode == "joint":
                joint_ack[guide] += sum(ack_before.values())
                assert all(
                    project(arm["both"], arm["both"]["heard"][str(u)])
                    == project(off, off["heard"][str(u)])
                    for u in FORKS
                )
            _, late = gates(arm, "after", chart)
            for u in FORKS:
                assert late[u][0] == standard[u, 1, 2][-1]
                assert (
                    project(arm["after"], arm["after"]["grants"][str(u)]["cut"])
                    == off["pages"]
                )
            sources = {int(u): n for u, n in arm["both"]["sources"].items()}
            assert set(sources) == {
                u for batch in reference_shot["funding"] for u in batch
            }
            probe_deposits = {
                int(u): v["cut"][u] for u, v in arm["both"]["grants"].items()
            }
            original = assignments(
                tape_graph(off["pages"], chart), {u: 0 for u in sources}
            )
            possible = assignments(graph, sources | probe_deposits)
            assert len(original) == 1 and set(original[0]) == set(sources)
            if mode == "joint":
                assert original[0] not in possible
            funding[
                guide,
                mode,
                len(possible),
                original[0] in possible,
                any(set(p) == set(sources) for p in possible),
            ] += 1
            unchanged = local(arm["both"], 1841) == local(off, 1841)
            assert unchanged == (guide == "short")
            if guide == "long":
                long_payers[
                    tuple(chart["1841"][1][w - 3] for w in local(arm["both"], 1841))
                ] += 1
            if "/00/" in case:
                examples[guide + "/" + mode] = {
                    "marginalPayersAndWitnesses": {
                        str(u): [*both[u][:3]] for u in FORKS
                    },
                    "acknowledgementsBeforeSecondCapture": ack_before,
                    "ordinaryFunding": [list(pair) for pair in original],
                    "instrumentedFunding": [list(pair) for pair in possible],
                }
    assert counts == Counter(joint=8, ij=8, ji=8, single=8, blank=2)
    assert joint_ack == {"long": 5, "short": 8}
    assert long_payers == Counter({(1846, 328): 10, (1846, 1888): 2})
    return {
        "shots": dict(counts),
        "funding": [
            dict(
                guide=g,
                release=m,
                assignments=n,
                originalOrderPossible=order,
                bothDonorsPossible=donors,
                shots=v,
            )
            for (g, m, n, order, donors), v in sorted(funding.items())
        ],
        "timeOrder": [
            dict(guide=g, release=m, relation=k, receipts=v)
            for (g, m, k), v in sorted(causal.items())
        ],
        "examples": examples,
        "counterfactualSwitches": 2 * (counts["joint"] + counts["ij"] + counts["ji"]),
        "longThirdSide": long_payers[1846, 328],
    }


if __name__ == "__main__":
    result = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    target = HERE / "readings.json"
    if sys.argv[1:] == ["--record"]:
        target.write_text(result)
    assert target.read_text() == result
    print("In-flight work and independently traced funding verified.")
