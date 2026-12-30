"""Read each bilateral receipt, every independent purchase, and the catcher's answer."""
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
MASKS = (1, 2, 4, 8, 14, 13, 11, 7)
PAIRS = (3, 12, 5, 10, 9, 6)
PALETTES = ((1, 2, 4, 0), (2, 4, 8, 0))


def books(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def majority(signal, pair):
    return 2 * (signal & pair).bit_count() > signal.bit_count()


def local_answer(word):
    # Only the incoming word on catcher credit two is used.
    count = (word >> 3).bit_count()
    return {2: 1, 4: -1}.get(count, 0)


def check(run, data, enrolled, signal, pair, ref, mode):
    chart, science = data["chart"], data["science"]
    motor, source, first_relay = science[:3]
    catch, witness = science[-2:]
    credits, debits, journal = Counter(), Counter(), defaultdict(list)

    def append(u, v, out, inc):
        assert out >> 3 == inc >> 3
        assert (out & 7) < 3 and (inc & 7) in (3, 4, 5)
        assert chart[str(u)][0][out & 7] == v and chart[str(v)][1][(inc & 7) - 3] == u
        journal[u].append(out)
        journal[v].append(inc)
        debits[u] += 1
        credits[v] += 1

    def words():
        return {str(u): bytes(ws).hex() for u, ws in journal.items() if ws}

    contacts, prefix = run["contacts"], run["prefix"]
    for u, v, out, inc, debit, credit in contacts[:prefix]:
        append(u, v, out, inc)
        assert (debits[u], credits[v]) == (debit, credit)
    old_ready = enrolled["ready"]
    # The old run had already commissioned both plates and the reference. Its
    # independent source tree nevertheless wrote the same source-branch books.
    science_out = 1 if mode == "dark" else 2
    old_prep = enrolled["prep"][3:]
    assert [c[:2] for c in contacts[:prefix - science_out]] == old_prep
    for u, _ in old_prep:
        if u not in (motor, source):
            assert bytes(journal[u]).hex() == old_ready[str(u)]
    assert contacts[prefix - science_out][:2] == [motor, source]
    assert credits[first_relay] == int(mode != "dark")
    if mode == "dark":
        assert len(contacts) == prefix and words() == run["before"] == run["books"]
        assert credits[catch] == credits[witness] == 0
        return None
    assert contacts[prefix - 1][:2] == [source, first_relay]
    assert journal[first_relay] == [contacts[prefix - 1][3]]
    assert journal[first_relay][0] >> 3 == signal

    # Every commissioning payment is a real transaction along the selected
    # branch. The alternative donors cannot enter the science path.
    expected = []
    for i, (palette, tree) in enumerate(zip(PALETTES, data["colors"], strict=True)):
        if mode == "stop" and i == 0:
            continue
        bits = [b for b in (1, 2, 4, 8) if b & pair]
        color = 0 if mode == "blank" else bits[i]
        branch = tree[palette.index(color)]
        assert not set(branch[:-1]).intersection(science)
        assert len({len(p) for p in tree}) == 1
        expected.extend((u, v, color) for u, v in zip(branch, branch[1:]))
    reference_donor = enrolled["prep"][2][0]
    expected.append((reference_donor, catch, ref))
    after = contacts[prefix:]
    assert [(u, v, out >> 3) for u, v, out, *_ in after] == expected
    for u, v, out, inc, debit, credit in after:
        append(u, v, out, inc)
        assert (debits[u], credits[v]) == (debit, credit)
    assert words() == run["before"] and credits[catch] == 1
    assert journal[catch][0] >> 3 == ref

    old_paid = enrolled["books"]
    # The only unfinished flight starts at first_relay. Read the old native
    # paid words independently to check each door on the continuing route.
    prior = {int(u): len(bytes.fromhex(ws)) for u, ws in old_ready.items()}
    for u, v in zip(science, science[1:]):
        out = bytes.fromhex(old_paid[str(u)])[prior.get(u, 0)]
        inc = bytes.fromhex(old_paid[str(v)])[prior.get(v, 0)]
        assert chart[str(u)][0][out & 7] == v and chart[str(v)][1][(inc & 7) - 3] == u
        prior[u] = prior.get(u, 0) + 1
        prior[v] = prior.get(v, 0) + 1

    paid = {int(u): bytes.fromhex(ws) for u, ws in run["books"].items()}
    flight = science[2:4] if mode == "stop" else science[2:]
    for u, v in zip(flight, flight[1:]):
        append(u, v, paid[u][len(journal[u])], paid[v][len(journal[v])])
    assert words() == run["books"]
    if mode == "stop":
        assert credits[catch] == 1 and credits[witness] == 0
        return None
    assert credits[catch] == 2 and debits[catch] == credits[witness] == 1
    assert (journal[catch][0] & 7) != (journal[catch][1] & 7)
    incoming = journal[catch][1]
    assert incoming >> 3 == (signal if mode == "blank" else signal | pair)
    return local_answer(incoming)


def verify(level, data, old):
    arms = data["arms"]
    assert len(arms) == 120
    answers, common = {}, {}
    for signal, pair, ref in product(MASKS, PAIRS, (3, 12)):
        run = arms[f"{signal}/{pair}/{ref}/open"]
        prefix = run["contacts"][:run["prefix"]]
        assert common.setdefault(signal, prefix) == prefix
        enrolled = old[f"{signal}/{ref}/0/0/open"]
        answer = check(run, data, enrolled, signal, pair, ref, "open")
        assert answers.setdefault((signal, pair), answer) == answer
    for signal, mode in product(MASKS, ("blank", "stop", "dark")):
        run = arms[f"{signal}/9/12/{mode}"]
        enrolled = old[f"{signal}/12/0/0/open"]
        answer = check(run, data, enrolled, signal, 9, 12, mode)
        assert answer == (0 if mode == "blank" else None)
        if mode != "dark":
            assert common[signal] == run["contacts"][:run["prefix"]]
    for probe, pole in product(PAIRS, PAIRS):
        hist = Counter(answers[s, probe] for s in MASKS if majority(s, pole))
        expected = {1: 2, 0: 2} if probe == pole else (
            {-1: 2, 0: 2} if (probe ^ pole) == 15 else {1: 1, -1: 1, 0: 2})
        assert hist == expected
    for signal, pair in product(MASKS, PAIRS[::2]):
        first, second = answers[signal, pair], -answers[signal, pair ^ 15]
        assert sorted(map(abs, (first, second))) == [0, 1]
        assert first + second == (1 if majority(signal, pair) else -1)
    print(f"Level {level}: 96 open flights, 8 blanks, 8 stops, 8 dark; all 36 signed tables "
          "and 24 complementary-mount pairs match; two terminal references agree.")


def main():
    native = books(HERE / "books.json.gz")
    original = books(HERE.parent / "books.json.gz")
    assert set(native) == {"1", "202"}
    for level, data in native.items():
        verify(level, data, original[f"{level}/22"]["arms"])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
