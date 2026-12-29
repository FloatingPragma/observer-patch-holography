"""Acquire complete unaligned releases for the missing-contact challenge."""

import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire import ROOTS, Settlement, mount, prepare  # noqa: E402


def collect(reverse=False):
    records = []
    for level, origin in ROOTS.items():
        for seed in (range(1482, 1485) if reverse else range(1479, 1482)):
            a = prepare(level, seed=seed, stock=1, reverse_priority=reverse)
            a.stock[::2] = 3*a.active[::2]
            a.mask.fill(0)
            bank = Settlement(a).advance()
            check = Settlement(a).advance(reverse=True)
            assert bank.settled and check.settled and bank.fingerprint() == check.fingerprint()
            for phase in range(3):
                # Only addresses from the old openings. The hands stay random.
                _, ring, pilots, _ = mount(level, origin, phase)
                sites = ring + pilots
                sizes = [len(sites)]
                for _ in range(1 if reverse else 4):
                    extra = {int(v) for u in sites for v in a.near[u]
                             if v != a.sink and a.active[v]}
                    sites.extend(sorted(extra.difference(sites)))
                    sizes.append(len(sites))
                pages = [bank.words(u)[:192].tobytes().hex() for u in sites]
                records.append(dict(level=level, seed=seed, phase=phase, sites=sites,
                                    sizes=sizes,
                                    names=[a.address(u) for u in sites],
                                    doors=a.near[sites].tolist(), slots=a.priority[sites].tolist(),
                                    arms={"fresh": dict(pages=pages)}))
    return records


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for reverse, name in enumerate(("unaligned", "bracket")):
        data = collect(bool(reverse))
        file = HERE / f"{name}.json.gz"
        if sys.argv[1:] == ["--write"] and not file.exists():
            file.write_bytes(gzip.compress(json.dumps(data).encode(), mtime=0))
        assert data == json.loads(gzip.decompress(file.read_bytes()))
        print(name, "notebooks match.")
