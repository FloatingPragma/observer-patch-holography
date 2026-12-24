"""Hinge Return. Store one word at the home for each incident reversal."""

from fractions import Fraction

from ..hinge.local_protocol import LocalProtocol


def reflect(values):
    twice_mean = Fraction(2 * sum(values), len(values))
    return [twice_mean - x for x in values]


class ReturnProtocol(LocalProtocol):
    """Reuse Hinge's local settlement, release guards, lanes and delivery calls."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.retained = [[] for _ in self.inbox]

    def send(self, h):
        t = self.sent[h]
        if t == self.horizon or not self.released(h):
            return False
        inbox = self.inbox[h]
        if t and not all(lane.available for lane in inbox):
            return False
        s = self.screen
        remote = [self.inbox[s.across[h, k]][s.back[h, k]] for k in range(3)]
        if any(len(lane.queue) >= 2 for lane in remote):
            raise RuntimeError("Two-slot bound violated")
        if t:
            incoming = [lane.consume() for lane in inbox]
        else:
            count = int(self.deposits[h])
            incoming = [count] * 3
            self.retained[h] = [0] * (count - 3)
        response = reflect(incoming + self.retained[h])
        for k, lane in enumerate(remote):
            lane.queue.append(int(self.signs[h, k]) * response[k])
        self.retained[h] = response[3:]
        self.sent[h] += 1
        return True
