"""Audit the marks and recover the same eight-state action at four catchers."""

from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GROUP = run_path(str(HERE / "cover.py"))
LAB = GROUP["LAB"]
TOUR = (HERE / "TICKET_PLAN.md").read_text(encoding="utf-8").split("```text\n")[1].splitlines()[0]
TRIALS = {"tour": TOUR, "hk": "UVVU", "kh": "VUUV"}
# Number of marks received strictly before the answer to question i.
FULL = (1, 2, 3, 4, 5, 6)
WINDOWS = {
    "seven": (FULL,) * 4,
    "six": ((1, 1, 3, 3, 3, 5), (1, 1, 5, 5, 5, 5), FULL, FULL),
    "shift": ((1, 1, 3, 3, 3, 5), (1, 1, 4, 5, 5, 5), FULL, FULL),
}
CHARTS = ("76105423", "63274015", "60724351", "37610542")
WORKER = (0, 2, 7, 5, 4, 6, 3, 1)
TARGET = {"U": "25716043", "V": "14623705"}


def target():
    """Compute both block permutations from the independent matrix convention."""
    mul, lift = GROUP["mul"], GROUP["lift"]
    u = lift("U")
    subgroup = GROUP["ONE"], u, mul(u, u)
    words = (w for n in range(6) for w in product("UV", repeat=n))
    labels = sorted({min(mul(c, lift(w)) for c in subgroup) for w in words})
    assert len(labels) == 8 and labels.index(min(subgroup)) == 4

    def right(g):
        return "".join(str(labels.index(min(mul(c, mul(x, g)) for c in subgroup)))
                       for x in labels)

    assert {b: right(mul(GROUP["MINUS"], lift(b))) for b in "UV"} == TARGET
    assert right(GROUP["MINUS"]) == "32106745"


def update(state, ticket):
    return WORKER[state] if ticket == 0 else (state + 1) % 8


def trace(stream, chart, marks):
    """The memory sees only the next payer. The reader samples by local marks."""
    state = chart.index("4")
    samples, buffer = [], bytearray()
    count = 0
    for ticket in stream:
        state = update(state, ticket)
        buffer.append(ticket)
        count += ticket
        if count == 2 * marks:
            samples.append((chart[state], bytes(buffer)))
            buffer.clear()
            count = 0
    assert not buffer
    return samples


def local(data, books, index, slots):
    j = (0, 1, 2, 5)[index]
    u = str(data["rim"][j])
    row = data["roster"][u][1]
    ports = (data["ring"][j], data["pilots"][index])
    raw = bytes.fromhex(books[u])
    assert set(raw) <= {3 + row.index(p) for p in ports}
    stream = bytes(ports.index(row[t-3]) for t in raw)
    marks = slots[-1] + 1
    positions = LAB["positions"](stream, 0, 1) if slots == FULL else None
    parts = stream.split(b"\x01")
    assert not parts[0] and not parts[-1] and len(parts) % marks == 1
    paid = []
    for k in range(1, len(parts), marks):
        windows = parts[k:k+marks-1]
        assert b"".join(windows) == b"\x00"
        paid.append(1 + windows.index(b"\x00"))
    assert positions is None or positions == paid
    # Four surveys pay for the opening and AAA. Never cut on a donor report.
    start = sum(map(len, parts[:4*marks])) + 4*marks
    return paid, trace(stream[start:], CHARTS[index], marks)


def check(data, case, tag, word, observed):
    slots = WINDOWS[tag]
    cadence = []
    for row in slots:
        edges = (0,) + row + (row[-1] + 1,)
        cadence.append([y-x for x, y in zip(edges, edges[1:])])
    records = [local(data, case["books"], i, row) for i, row in enumerate(slots)]
    script = "AAA" + "".join(GROUP["BLOCK"][b] for b in word)
    surveys = LAB["audit"](data, case, script, cadence=cadence)
    expected = [0]
    for c, cost in zip(script, case["costs"], strict=True):
        assert cost == LAB["COST"][c][expected[-1]]
        expected.append(LAB["AFTER"][c][expected[-1]])
    for panel, pair in enumerate(LAB["PANELS"]):
        i = 2 * panel
        lookup = [(slots[i][a-1], slots[i+1][b-1]) for a, b in LAB["PREDICTED"][panel]]
        assert len(set(lookup)) == 5
        assert [lookup.index(p) for p in zip(records[i][0], records[i+1][0], strict=True)] == expected
        for x, survey in zip(expected, surveys, strict=True):
            assert tuple(survey.index((j,))+1 for j in pair) == LAB["PREDICTED"][panel][x]
    answers = []
    for i, (_, samples) in enumerate(records):
        for b, (_, block) in zip(word, samples, strict=True):
            assert observed.setdefault((tag, i, b), block) == block
        answers.append("".join(x for x, _ in samples))
    return answers


def action(chart, stream):
    result = ""
    for label in "01234567":
        state = chart.index(label)
        for t in stream:
            state = update(state, t)
        result += chart[state]
    return result


def main():
    target()
    assert len(TOUR) == 134 and {TOUR[i:i+7] for i in range(128)} == {
        "".join(p) for p in product("UV", repeat=7)
    }
    data = json.loads(gzip.decompress((HERE / "tickets.json.gz").read_bytes()))
    assert set(data) == {"0", "4", "5"} and data["4"] == data["5"]
    observed = {}
    for key, mount in data.items():
        cases = mount["cases"]
        assert set(cases) == {a + "/" + b for a in TRIALS for b in WINDOWS}
        for name, word in TRIALS.items():
            state, prediction = "4", ""
            for b in word:
                state = TARGET[b][int(state)]
                prediction += state
            assert state == {"tour": "5", "hk": "5", "kh": "7"}[name]
            runs = {t: cases[name + "/" + t] for t in WINDOWS}
            result = {t: check(mount, c, t, word, observed) for t, c in runs.items()}
            assert result["six"] == [prediction] * 4
            for i in (0, 2, 3):
                assert result["shift"][i] == prediction
            assert runs["six"]["books"].keys() == runs["shift"]["books"].keys()
            for u, book in runs["six"]["books"].items():
                assert Counter(bytes.fromhex(book)) == Counter(bytes.fromhex(runs["shift"]["books"][u]))
            if name == "tour":
                wrong = sum(a != b for a, b in zip(prediction, result["shift"][1], strict=True))
                assert wrong == 115 and result["shift"][1][-1] == state
                print(key, len(word), "prefixes verified, shifted misses", wrong)
            else:
                assert result["shift"][1][-1] == "1"
                assert result["seven"][1][-1] == "4"
    for i, chart in enumerate(CHARTS):
        for letter in "UV":
            assert action(chart, observed["six", i, letter]) == TARGET[letter]
    return observed


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
