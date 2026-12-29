"""Blind catcher comparisons and an independent ticket audit of every intervention."""

from collections import Counter
from functools import cache
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
T = runpy.run_path(str(HERE / "translations.py"))
OLD, add = T["OLD"], T["add"]
MENU = ("", "A", "B", "AA", "BB", "AB", "BA", "AAA", "BBB", "C", "AC", "CA")


def panel(word, parity):
    """What three catchers can see. Each of the twelve probes has its own gate."""
    return tuple(tuple(hit[parity::2]) for hit in word)


def expected(signatures):
    return {
        q: tuple(tuple(int(i == e) for i in range(6)) for e in exits)
        for q, exits in signatures.items()
    }


def forecast(reference, observed, menu, predictions, parity):
    """Keep distinct possible answers. AB and BA can name the same answer."""
    return {
        panel(predictions[q], 1 - parity)
        for d in menu
        if panel(predictions[q := add(reference, d)], parity) == observed
    }


def decode_frames(data, archive):
    ring, rim, roster = data["ring"], data["rim"], data["roster"]
    assert ring == archive["ring"] and rim == archive["rim"]
    physical = OLD["PHYSICAL"]
    for name, (doors, slots) in roster.items():
        assert doors == [physical["door"](202, int(name), k)[0] for k in range(3)]
        assert slots == sorted((v for v in doors if not physical["drains"](202, v)), reverse=True)
    return [OLD["observe"](frame, roster, ring, rim) for frame in data["frames"]]


def compare(data):
    archive, shifts, signature, coords = T["instrument"]()
    pulse = T["census"](shifts)
    prediction = expected(signature)
    decoder = {word: q for q, word in prediction.items()}
    offsets = {arm: add(*(pulse[c] for c in arm)) for arm in MENU}
    choices = set(offsets.values())
    frames = decode_frames(data, archive)

    @cache
    def advance(q, grants):
        # A prediction from older single-exit tests, with no new ring words.
        tally = [0] * 6
        for i in grants:
            tally[signature[q][2 * i]] += 1
            q = add(q, shifts[i])
        return q, tally

    def audit(q, grants, frame):
        exits, returns = frames[frame]
        extra = tuple(i for i, count in enumerate(returns) for _ in range(count))
        after, tally = advance(q, grants + extra)
        assert exits == tally
        return after, bool(extra)

    totals, panels, disagreements = Counter(), Counter(), Counter()
    seen = set()
    baseline = None
    for index, (inward, batches, trials) in enumerate(data["rows"]):
        assert type(inward) is bool
        assert inward == bool(index % 2)
        assert set(batches) == set(MENU[1:]) and set(trials) == set(MENU)
        # Match the blank on this particular preparation by external receipts alone.
        def readout(arm):
            pairs = trials[arm]
            assert len(pairs) == 6 and all(len(p) == 2 for p in pairs)
            return tuple(tuple(frames[f][0]) for pair in pairs for f in pair)

        # Inward control can feed back even during its own blank.
        # Use the paired outward blank on both copies.
        if not inward:
            baseline = decoder[readout("")]
        reference = baseline
        assert (inward, reference) not in seen
        seen.add((inward, reference))
        ends = {"": (reference, False)}
        for arm in MENU:
            answer = readout(arm)
            guesses = [
                forecast(reference, panel(answer, p), choices, prediction, p)
                for p in (0, 1)
            ]
            if arm:
                q, prior = ends[arm[:-1]]
                after, returned = audit(q, T["BATCH"][arm[-1]], batches[arm])
                ends[arm] = after, prior or returned
            q, feedback = ends[arm]
            if not feedback:
                assert q == add(reference, offsets[arm])
            disturbed = False
            for i, (one, two) in enumerate(trials[arm]):
                next_q, first = audit(q, (i,), one)
                _, second = audit(next_q, (i,), two)
                disturbed |= first or second
            status = "launch" if feedback else "probe" if disturbed else "clean"
            totals[inward, arm, status] += 1
            if answer != prediction[add(reference, offsets[arm])]:
                disagreements[inward, arm] += 1
            if status == "clean":
                assert decoder[answer] == q
                assert (q[0] - reference[0]) % 5 == 0
            for p, guess in enumerate(guesses):
                truth = panel(answer, 1 - p)
                if status == "clean":
                    assert truth in guess
                result = ("unique" if len(guess) == 1 else "tie") if truth in guess else "miss"
                panels[inward, status, p, result] += 1
    assert seen == {(gate, q) for gate in (False, True) for q in coords.values()}
    return totals, disagreements, panels


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows, misses, holdout = compare(OLD["load"](HERE / "books.json.gz"))
    for inward in (False, True):
        for arm in MENU:
            print(inward, arm or "-", *(rows[inward, arm, k] for k in ("clean", "probe", "launch")),
                  "uncorrected misses", misses[inward, arm])
    print(holdout)
