"""Recover an opening from three adjacent payment ledgers."""


def decode(sent, received, answer=None):
    """Sent by the neighbours to the hidden station. Received back, in its door order."""
    assert len(sent) == len(received) == 3 and min(*sent, *received) >= 0
    n = 1 + sum(received) - sum(sent)
    assert n > 0 and max(received) - min(received) <= 1
    turns, extra = divmod(sum(received), 3)
    if extra:
        first = received.index(turns + 1) if extra == 1 else (received.index(turns) + 1) % 3
        if answer is not None:
            assert answer == (first + extra) % 3
    else:
        first = answer
    assert first in (0, 1, 2, None)
    return n, first
