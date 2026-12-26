"""An active local probe with a return determined by earlier direct reports."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ...janus_carry.trial import bit, check, encoded, neighbours
from .. import stationary
from . import reading, rule, transfer, trial

RECORD = Path(__file__).with_name("echo.json")
HOMES = (43, 45)
OPENINGS = transfer.OPENINGS[::2]
WAITS = (None, 0, 1, 2)


class Receiver:
    def __init__(self, wait):
        self.wait = wait
        self.opening = {}
        self.trigger = None

    def __call__(self, t, heard):
        if t == 1:
            self.opening = {j: bit(word) for j, word in heard.items()}
        expected = (t-1) % 4 in (1, 2)
        if self.trigger is None and any(
            bit(word) ^ self.opening[j] != expected for j, word in heard.items()
        ):
            self.trigger = t
        return self.trigger is not None and self.wait is not None and t == self.trigger+self.wait


def relative(log):
    return "".join(str(int(bit(e.reply) ^ bit(log[0].reply))) for e in log[:-1])


def detect(reference, received):
    return next((t for t, (a, b) in enumerate(zip(reference, received, strict=True))
                 if a != b), None)


def incoming(log):
    """Direct words on arrival, each compared with that author's first product."""
    opening = {j: bit(word) for j, word in log[1].received}
    return [tuple((j, bit(word) ^ opening[j]) for j, word in e.received) for e in log]


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    near = neighbours(1)
    pages, journals = sha256(), sha256()
    count = 0

    def run(seed, x, source, wait):
        nonlocal count
        target = next(h for h in HOMES if h != source)
        detector = Receiver(wait)
        pulses = {source: lambda t, heard: t == 1, target: detector}
        books = rule.settle(1, seed, x, pulses=pulses)
        check(books, near)
        marks = stationary.arrivals(books[source], 42)
        assert len(marks) == 12 and marks == stationary.arrivals(books[target], 42)
        assert detector.trigger == 3
        pages.update(encoded(books))
        journals.update(sha256(repr(books).encode("ascii")).digest())
        count += 1
        return books

    pilots = {h: run(14883999, OPENINGS[0], h, None)[h] for h in HOMES}
    reference = {h: relative(log) for h, log in pilots.items()}
    settings = {}
    for seed in range(14884000, 14884004):
        questions = None
        for h in HOMES:
            for wait in WAITS:
                previous = None
                for arm, x in enumerate(OPENINGS):
                    books = run(seed, x, h, wait)
                    requests = [p.q for log in books for e in log[:-1] for p in e.reply]
                    if questions is None:
                        questions = requests
                    assert requests == questions
                    field = [relative(log) for log in books]
                    if previous is not None:
                        assert field == previous
                    previous = field
                    t = detect(reference[h], field[h])
                    first = detect(incoming(pilots[h]), incoming(books[h]))
                    counts = trial.actions(books[h])
                    outcome = dict(home=h, wait=wait, arm=arm, arrival=t,
                                   counts="".join(map(str, counts)),
                                   direct_arrival=first,
                                   before=None if first is None else sum(counts[1:first-1]),
                                   elapsed=None if t is None else sum(counts[1:t]))
                    assert settings.setdefault((h, wait, arm), outcome) == outcome

    misses = Counter()
    direct = set()
    for seed in range(14884100, 14884196):
        log = run(seed, OPENINGS[1], 43, 0)[43]
        possible = reading.possible(*transfer.observe(log)[1])
        for j in range(5):
            misses[str(j)] += j not in possible
        direct.add(trial.actions(log)[1])

    return dict(pilot={str(h): field for h, field in reference.items()},
                settings=list(settings.values()), excluded=misses, direct=sorted(direct),
                count=count, pages=pages.hexdigest(), journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
