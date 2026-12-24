"""Invert the opening from a prefix and predict future conditions at every home."""

from ..janus_carry.reader import parity, row, mask, reduce_row


def predict(near, u, v, steps, swap=False):
    """Fixed contact choice u, immediate launch v. Swap is an apparatus control."""
    x = y = v
    earlier = 0
    forecast = []
    for _ in range(steps):
        z = x
        for h in range(len(near)):
            target = earlier if swap else y
            z ^= (
                parity(mask(h, target, near)) ^ parity(row(h, y ^ earlier, near) & u)
            ) << h
        earlier ^= y
        x, y = y, z
        forecast.append(y)
    return tuple(forecast)


def recover(near, visible):
    """Recover the contact selection only when the whole cut is determined."""
    basis = {}
    x = visible[0]
    earlier = 0
    for y, z in zip(visible[:-1], visible[1:], strict=True):
        for h in range(len(near)):
            key = row(h, y ^ earlier, near)
            val = ((x ^ z) >> h & 1) ^ parity(mask(h, y, near))
            key, val = reduce_row(basis, key, val)
            if key:
                basis[key.bit_length() - 1] = key, val
            elif val:
                raise ValueError("Inconsistent product history")
        earlier ^= y
        x = y
    if len(basis) != len(near) - 1:
        return None
    opened = 0
    for i, (r, b) in sorted(basis.items()):
        if parity(r & opened) != b:
            opened |= 1 << i
    return opened
