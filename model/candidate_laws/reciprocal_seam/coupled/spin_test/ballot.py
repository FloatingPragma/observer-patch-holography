"""Recover the coupled sampler's scheduling seed from an owner's cut-zero ballot."""

import numpy as np


def seed_from_ballot(owner, ballot):
    """Invert ballot = mix(owner + seed) using the kernel key (public address minus address_base)."""
    address, word = map(np.asarray, (owner, ballot))
    if address.shape != word.shape:
        raise ValueError("Each sealed ballot requires its own native owner address")
    for values in (address, word):
        if values.dtype.kind not in "iu" or values.dtype.itemsize > 8 or np.any(values < 0):
            raise ValueError("Owner addresses and ballots must be unsigned 64-bit words")
    address = address.astype(np.uint64, copy=False)
    word = word.astype(np.uint64, copy=False)

    def undo_xor_shift(value, shift):
        # All three native shifts exceed 64 / 3, so the third shifted term vanishes.
        return value ^ (value >> np.uint64(shift)) ^ (value >> np.uint64(2 * shift))

    # Reverse the assignments in coupled_run.cpp::mix using integer arithmetic modulo 2**64.
    word = undo_xor_shift(word, 31)
    word = np.multiply(word, np.uint64(pow(0x94d049bb133111eb, -1, 1 << 64)))
    word = undo_xor_shift(word, 27)
    word = np.multiply(word, np.uint64(pow(0xbf58476d1ce4e5b9, -1, 1 << 64)))
    return np.subtract(undo_xor_shift(word, 30), address)
