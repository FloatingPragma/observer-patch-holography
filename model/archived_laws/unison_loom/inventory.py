"""Compare the opening pair census with the first observed minimum in Unison Loom."""
from hashlib import sha256
import json

from ..unison import pair_inventory
from .latency import packet
from .law import HERE, BOOKINGS


def run():
    manifest = (HERE/'manifest.json').read_bytes()
    if sha256(manifest).hexdigest() != 'e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902':
        raise ValueError('different Loom release')
    return {f'L{l}-{s}': pair_inventory.assess(packet(f'L{l}-{s}')[0]) for l, s in BOOKINGS}


if __name__ == '__main__':
    print(json.dumps(run(), indent=2, allow_nan=False))
