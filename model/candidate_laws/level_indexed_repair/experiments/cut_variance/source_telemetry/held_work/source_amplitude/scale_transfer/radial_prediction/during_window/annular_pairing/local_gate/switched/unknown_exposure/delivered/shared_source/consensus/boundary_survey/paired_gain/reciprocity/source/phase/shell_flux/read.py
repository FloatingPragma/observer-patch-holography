"""Recover shell admissions by comparing paid boundary records on the two annular openings."""
from argparse import ArgumentParser
from collections import defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SILENT = {4, 43}


def read_shells(words, sites, cuts):
    """Withhold donor sides of crossings. Match both reports wherever available."""
    assert all(str(h) not in words for h in SILENT)
    sent, received = defaultdict(list), defaultdict(list)
    participants = {h for _, boundary in cuts for edge in boundary for h in edge}
    for home in participants - SILENT:
        for entry, word in enumerate(bytes.fromhex(words.get(str(home), "")), 1):
            port = word & 7
            assert port < 6
            if port < 3:
                peer = sites[home]["near"][port]
                sent[home, peer].append((entry, word >> 3))
            else:
                peer = sites[home]["priority"][port - 3]
                received[peer, home].append((entry, word >> 3))

    def count(payer, payee):
        assert payer not in SILENT or payee not in SILENT
        edge = payer, payee
        if payer not in SILENT and payee not in SILENT:
            assert [w for _, w in sent[edge]] == [w for _, w in received[edge]]
        return len(received[edge] if payer in SILENT else sent[edge])

    fluxes = []
    for interior, boundary in cuts:
        assert all(i in interior and j not in interior for i, j in boundary)
        assert len(set(boundary)) == len(boundary)
        outward = sum(count(i, j) for i, j in boundary)
        inward = sum(count(j, i) for i, j in boundary)
        fluxes.append([outward, inward])
    cumulative = [outward - inward for outward, inward in fluxes]
    doses = [n - p for n, p in zip(cumulative, [0] + cumulative[:-1], strict=True)]
    return doses, fluxes, received[4, 1]


def check(phase):
    lab = run_path(str(phase.parents[3] / "limit.py"))["survey"]
    archive = json.loads(gzip.decompress((phase / "books.json.gz").read_bytes()))
    assert len(archive) == 22
    geometry = {}
    for case, sites, cuts, gates, *_ in lab["cases"]():
        if case in ("1500/10/annulus", "1500/11/annulus"):
            mask = case.split("/")[1]
            assert len(cuts) == 9
            shell = {}
            for radius, (ball, edges) in enumerate(cuts):
                assert set(shell).issubset(ball)
                shell.update({h: radius for h in ball - set(shell)})
                assert set(edges) == {
                    (h, v) for h in ball for v in sites[h]["near"] if v not in ball
                }
            assert set(gates) == {j for _, j in cuts[-1][1]}
            assert [shell[h] for h in (1, 4, 13, 15)] == [5, 6, 7, 7]
            assert all(not ({i, j} <= SILENT) for _, edges in cuts for i, j in edges)
            geometry[mask] = sites, cuts, shell
            if len(geometry) == 2:
                break
    assert set(geometry) == {"10", "11"}
    results = {}
    for code, record in sorted(archive.items()):
        mask, arm = code.split("/")
        sites, cuts, shell = geometry[mask]
        # Neither preparation labels nor individual grants enter the detector.
        doses, fluxes, first = read_shells(record["words"], sites, cuts)
        truth = [0] * len(cuts)
        for home, amount in record["grants"].items():
            truth[shell[int(home)]] += amount
        assert doses == truth
        results[code] = dict(shellAdmissions=doses, outwardInward=fluxes)
        if arm in ("three", "threeNeighbours"):
            assert first == ([(1, 31), (3, 31), (9, 31)] if arm == "three" else [(1, 31), (3, 31)])
            assert fluxes[5] == ([5, 5] if arm == "three" else [5, 4])
            results[code]["receiptsAt1From4"] = first
    return results


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--phase", type=Path, default=HERE.parent)
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Enable assertions")
    exact = json.dumps(check(a.phase.resolve()), sort_keys=True, indent=2) + '\n'
    target = HERE / "readings.json"
    if a.record:
        target.write_text(exact)
    assert exact == target.read_text()
    print("Verified nine shell admissions from paid boundary records on all 22 clearings.")
