"""Audit an event-generated channel by a genuinely local asynchronous replay."""

from collections import defaultdict
from random import Random
from .machine import (
    POS,
    NEG,
    TURN,
    WORK,
    REFUND,
    BANK_IN,
    BANK_OUT,
    OUT_A,
    OUT_B,
    FIRE,
    SENT,
    ECHO,
    PING,
    REPLY,
    SECOND,
    AGAIN,
    LATER,
    LAST,
    ACCEPT,
    ARRIVE,
    REJECT,
    RISING,
    FLASH,
    TO_SOURCE,
    TO_MIRROR,
    FAR_SOURCE,
    FAR_MIRROR,
    WIDTH,
    LEFT,
    RIGHT,
    SOURCE,
    need,
    longest,
)
import numpy as np
from .stages import DISPLAY, local_cost


class Home:
    def __init__(self, x, h, gain, mirror, settings):
        self.x = x
        self.h = h
        self.mark = 20 + h
        self.gain = gain
        self.mirror = mirror
        self.setting = settings if x == SOURCE else None
        self.delay = 0

    def serve(self, received, initial):
        events = {}
        outputs = []

        def record(key, value=1):
            need(key not in events, "coincidence")
            events[key] = self.mark if key in DISPLAY else value

        def send(s, k, payload=1):
            need(0 <= self.x + s <= RIGHT and abs(s) == 1, "one hop")
            outputs.append((self.x + s, (s, k, payload)))

        def relay(obj):
            direct, positive, negative, side, left, completed = obj
            send(direct * side, "body", obj)
            return POS if direct * side == 1 else NEG

        def flash(i):
            if self.x:
                send(-1, FLASH + i)
            else:
                record(FLASH + i)
            if self.x != RIGHT:
                send(1, FLASH + i)
            else:
                record(FLASH + i)

        # A sampled departure belongs to the later, acknowledged record.
        after = None
        if initial:
            if self.x in (LEFT, RIGHT):
                s = 1 if self.x == LEFT else -1
                record(SENT if s == 1 else SECOND)
                send(s, "watch", 0)
                send(s, PING if s == 1 else LATER)
                send(s, TO_SOURCE if s == 1 else FAR_SOURCE)
                send(s, TO_MIRROR if s == 1 else FAR_MIRROR)
            if self.x == SOURCE:
                r = self.setting[0]
                record(FIRE)
                flash(0)
                after = relay((1, r, r, 1, r, 0))
            return events, outputs, after
        if self.delay:
            self.delay -= 1
            if not self.delay:
                record(AGAIN)
                send(1, LAST)
        for s, k, v in received:
            if k == "watch-return":
                self.mark += self.gain
                if not v:
                    record(RISING)
                send(-s, "watch", 1)
        for s, k, v in received:
            if k == "watch-return":
                continue
            if k == "watch":
                send(-s, "watch-return", v)
            elif k == "body":
                direct, a, b, side, left, c = v
                left -= 1
                if left == 0:
                    side = -side
                    left = b if side < 0 else a
                    if side == 1:
                        c += 1
                        flash(c)
                        record(TURN, c)
                        if c == 2:
                            gain = self.setting[1]
                            record(WORK, gain)
                            boxes, failed = divmod(a * b, a + gain)
                            record(REJECT if failed else ACCEPT)
                            send(-1, REFUND, gain if failed else b - boxes)
                            if not failed:
                                a, b = a + gain, boxes
                                left = a
                        elif c > 2 and self.x == self.mirror and direct == 1:
                            record(BANK_IN, a - b)
                            send(1, BANK_OUT, a - b)
                            direct = -1
                        if c >= 2 and self.x == SOURCE and (a == b or direct == -1):
                            record(ARRIVE, c)
                            send(-1, OUT_A, a)
                            send(1, OUT_B, b)
                            continue
                after = relay((direct, a, b, side, left, c))
            elif k in (TO_SOURCE, FAR_SOURCE, TO_MIRROR, FAR_MIRROR):
                if self.x == (SOURCE if k in (TO_SOURCE, FAR_SOURCE) else self.mirror):
                    record(k)
                    send(-s, k + 2)
                else:
                    send(s, k)
            elif self.x in (LEFT, RIGHT):
                record(k, v)
                if k == PING:
                    record(REPLY)
                    send(-s, ECHO)
                elif k == LATER:
                    self.delay = 2
            else:
                send(s, k, v)
        return events, outputs, after


def local(info, setting, seed):
    # No event can run until its neighbours dispatched their previous messages.
    line = longest(info["neighbors"])
    width = local_cost(info)
    n = len(line)
    count = min(128, info["passes"] * width)
    homes = [
        Home(x, h, info["initial_loads"][h] + 1, setting[2], setting)
        for x, h in enumerate(line)
    ]
    marks = np.zeros((info["passes"], n, WIDTH), dtype="<i4")
    queue = defaultdict(list)
    progress = [0] * n
    local_departure = [None] * n
    rng = Random(seed)
    peak = 0
    while min(progress) < count:
        ready = [
            i
            for i, t in enumerate(progress)
            if t < count
            and (i == 0 or progress[i - 1] >= t)
            and (i == n - 1 or progress[i + 1] >= t)
        ]
        i = rng.choice(ready)
        t = progress[i]
        events, outputs, after = homes[i].serve(queue.pop((i, t), []), t == 0)
        if local_departure[i] is not None:
            events[local_departure[i]] = 1
        local_departure[i] = after
        for to, packet in outputs:
            need(progress[to] <= t + 1, "late transmission")
            queue[to, t + 1].append(packet)
        for k, v in events.items():
            marks[t // width, i, k] += v
        progress[i] += 1
        peak = max(peak, max(progress) - min(progress))
    return marks, peak
