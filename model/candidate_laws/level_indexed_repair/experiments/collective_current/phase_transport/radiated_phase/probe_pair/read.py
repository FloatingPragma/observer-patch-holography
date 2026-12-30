"""Verify both books for each paid switch and score the fixed exterior terminals."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
U, F, C, D = 62737, 62832, 63112, 64146
SENSORS = (F, C)
ENDS = ({62793: 1, 62839: -1, U: 0}, {63201: 1, 63119: -1, U: 0})


def words(book):
    return {int(k): bytes.fromhex(v) for k, v in book.items()}


def append(prefix, panel):
    return {u: start + panel[u] for u, start in prefix.items()}


def counts(word):
    issues = sum(v < 3 for v in word)
    return issues, len(word) - issues


def passive_score(output, charts):
    """This scorer receives only the two outgoing notebooks and their port maps."""
    result = []
    for u, registered, terminals in zip(SENSORS, (3, 1), ENDS, strict=True):
        codes = output[u]
        assert all(op < 3 for op in codes)
        result.append(0 if len(codes) < registered else terminals[charts[u][0][codes[registered - 1]]])
    return tuple(result)


def verify_payments(tickets, prefix, panel, charts):
    """Each named payment is the next word and ordinal in both physical books."""
    pos = Counter()
    paid = {s: list(counts(w)) for s, w in prefix.items()}
    for u, v, issue, receive, debut, credit in tickets:
        assert charts[u][0][issue] == v
        assert 3 <= receive < 6 and charts[v][1][receive - 3] == u
        assert panel[u][pos[u]] == issue and panel[v][pos[v]] == receive
        pos[u] += 1
        pos[v] += 1
        paid[u][0] += 1
        paid[v][1] += 1
        assert (debut, credit) == (paid[u][0], paid[v][1])
    assert all(pos[u] == len(w) for u, w in panel.items())


def verify_panel(row, cut, charts, supplier=None, requested=None):
    prefix = words(cut["prefix"])
    setup, source, output = (words(row[k]) for k in ("conditioning", "input", "output"))
    start = append(prefix, setup)
    verify_payments(row["setup"], prefix, setup, charts)
    assert len(row["setup"]) == 8
    assert all(t[0] in (F, C, D) for t in row["setup"])
    assert D not in set(charts[U][0]) | set(charts[F][0]) | set(charts[C][0])
    assert D % 2 != U % 2
    # Each setup payment has a separate one-grant loan at its payer and its
    # matching one-unit recovery at the named payee; every stock is restored.
    for u in SENSORS:
        d, c = counts(prefix[u])
        stock, first = cut["initial"][str(u)]
        assert stock + c - d == 1
        first = (first + d) % 3
        for op in setup[u]:
            if op < 3:
                assert op == first
                first = (first + 1) % 3
        assert all(op >= 3 for op in source[u])
        assert tuple(output[u]) == tuple((first + j) % 3 for j in range(len(source[u])))
    if supplier is None:
        assert source == words(cut["untouched"]) and not row["arrival"]
    else:
        verify_payments(row["arrival"], start, source, charts)
        sources = tuple(list(t)[:2][supplier] for t in ENDS)
        for u, payer, n in zip(SENSORS, sources, requested, strict=True):
            assert [charts[u][1][op - 3] for op in source[u]] == [payer] * n
        assert all(t[0] in sources for t in row["arrival"])
    jobs = [t for u in SENSORS for t in row["jobs"][str(u)]]
    verify_payments(jobs, append(start, source), output, charts)
    # Both workers exhaust their payable budgets and finish at their one reserve.
    funded = tuple(len(source[u]) for u in SENSORS)
    assert funded == tuple(len(row["jobs"][str(u)]) for u in SENSORS)
    doors = tuple((cut["initial"][str(u)][1] + counts(start[u])[0]) % 3 for u in (F, C, D))
    return funded, passive_score(output, charts), doors


def main():
    data = json.loads(gzip.decompress((HERE / "switches.json.gz").read_bytes()))
    old = json.loads(gzip.decompress((HERE.parent / "wider.json.gz").read_bytes()))
    charts = {int(k): v for k, v in data["chart"].items()}
    cal = data["commissioning"]
    training = {}
    for supplier in range(2):
        for f in range(4):
            for c in range(3):
                scores = []
                for b in cal[f"{supplier}/{f}/{c}"]:
                    funded, scored, _ = verify_panel(b, cal["cut"], charts, supplier, (f, c))
                    assert funded == (f, c)
                    scores.append(scored)

                assert training.setdefault((f, c), scores) == scores
    gains = [sum(v) for v in training[0, 1]]
    assert sorted(gains) == [-1, 0, 1]
    for (f, c), measured in training.items():
        assert measured == [(s * int(f >= 3), s * int(c >= 1)) for s in gains]

    cases = data["science"]
    assert len(cases) == 20
    resets = 0
    for key, cuts in cases.items():
        rev, delay, arm = key.split("/")
        joint = arm in ("both", "swapped")
        originals = old[f"202/44/{rev}/{delay}"][arm]["books"]
        for time in range(5, 8):
            tick = time + int(delay)
            cut = cuts[str(tick)]
            prefix = words(cut["prefix"])
            clock = 3 + charts[U][1].index(C)
            last_issue = max((j for j, op in enumerate(prefix[U]) if op < 3), default=-1)
            assert prefix[U].count(clock) == tick and clock in prefix[U][last_issue + 1:]
            for site, raw in originals.items():
                if int(site) in prefix:
                    assert raw.startswith(cut["prefix"][site] + cut["untouched"][site])
            results = [verify_panel(row, cut, charts) for row in cut["boards"]]
            inputs, outcomes, doors = zip(*results, strict=True)
            assert len({t[2] for t in doors}) == 1
            for k, board in enumerate(cut["reset"]):
                assert board["setup"][:4] == cut["boards"][k]["setup"][:4]
                funds, paired, setting = verify_panel(board, cut, charts)
                assert (funds, paired, setting) == (inputs[2], (0, 0), doors[2])
                resets += 1
            # Reveal the source and event prediction after scoring both watchers.
            guess = {5: (2, 1), 6: (3, 1), 7: (2, 0)}[time] if joint else (2, 1)
            assert set(inputs) == {guess} and list(outcomes) == training[guess]
            assert list(map(sum, outcomes)) == [s * (1 + int(joint and time == 6)
                                                      - int(joint and time == 7)) for s in gains]
    print("72 source-and-port calibration trials; 180 held readings on 20 native exposures.")
    assert resets == 120
    print("120 paid blind reset readings; eight setup payments on every trial.")
    print("Centered scores (+ board / − board / neutral): crest +1/−1/0, trough −1/+1/0.")


if __name__ == "__main__":
    assert __debug__
    main()
