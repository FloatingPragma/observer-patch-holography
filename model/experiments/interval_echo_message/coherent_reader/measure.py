"""Producer-side record extraction for the fixed 24 settings."""
from pathlib import Path
import numpy as np
from ..contact_deadline import measure as pilot
from ..passive_echo import measure as producer

HERE = Path(__file__).resolve().parent
PAIRS = ((82, 74), (72, 77), (182, 184))
LAWS = (("native", 1.), ("half_exchange", .5))


def columns():
    board, x, y, _, kinetic, contrast = pilot.flight()
    if (board.cells, producer.HAND, producer.GATEWAY, producer.PAIRS, producer.TICKS) != (
            20, 2, 1, PAIRS, (1, 2, 3, 4)):
        raise ValueError("service changed")
    for law, strength in LAWS:
        history = producer.histories(strength * kinetic + contrast, x, y, board.n)
        for pair in PAIRS:
            for source in pair:
                j = producer.PORTS.index(source)
                failures = []
                for n in producer.TICKS:
                    before, after = history[n-1][:, j], history[n][:, j]
                    failures.append(np.vdot(before, before).real - np.vdot(after, after).real)
                    yield (law, source, n), (after, np.array(failures))
