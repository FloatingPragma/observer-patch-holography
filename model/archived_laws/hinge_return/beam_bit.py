"""What a prepared source and two receivers can agree on after one bit."""

from collections import defaultdict
from hashlib import sha256
import json

import numpy as np

from .beam import Bench, SEED, survey
from .beam_blind import MASKS, catalogue, distinguish, placements


class Reader:
    """Learn a list of predictions and one fixed yes/no question from the chart."""

    def __init__(self, configs, words, arm):
        self.by_reply = defaultdict(list)
        for i, (_, mask) in enumerate(configs):
            self.by_reply[tuple(words[i, arm, 4])].append((mask, words[i]))
        high, low = set(), set()
        for options in self.by_reply.values():
            assert len({m for m, _ in options}) == 1
            if len(options) > 1:
                a, b = sorted(tuple(z[1 - arm, 4]) for _, z in options)
                low.add(a)
                high.add(b)
        if low & high:
            raise ValueError("A single triple would have to send two different bits")
        self.yes = high
        self.arm = arm

    def bit(self, opposite):
        return tuple(opposite) in self.yes

    def predict(self, own, answer):
        options = self.by_reply.get(tuple(own), [])
        return [(m, z) for m, z in options if self.bit(z[1 - self.arm, 4]) == answer]


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    bench = Bench()
    configs, words, scale = catalogue(bench, False)
    readers = [Reader(configs, words, a) for a in range(2)]
    scores = [dict(source=0, ambiguous=0, shared=0) for _ in readers]
    received = []
    runs = {}
    for edge in placements(bench):
        batch, record = survey(Bench(extra=edge), False, SEED + 6)
        runs["-".join(map(str, edge))] = sha256(
            json.dumps(record, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest()
        for mask in MASKS:
            z = batch[mask] * scale
            for arm, reader in enumerate(readers):
                own = z[arm, 4]
                options = reader.by_reply.get(tuple(own), [])
                scores[arm]["source"] += int({m for m, _ in options} == {mask})
                if len(options) > 1:
                    assert not np.array_equal(
                        options[0][1][1 - arm, 5], options[1][1][1 - arm, 5]
                    )
                    scores[arm]["ambiguous"] += 1
                answer = reader.bit(z[1 - arm, 4])
                choices = reader.predict(own, answer)
                scores[arm]["shared"] += int(
                    len(choices) == 1 and np.array_equal(choices[0][1], z)
                )
            assert np.array_equal(z, words[len(received)])
            received.append(z.astype(np.int64))
    return dict(
        law="hinge_return",
        scores=scores,
        analysis=distinguish(configs, np.stack(received), scale),
        batches=runs,
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
