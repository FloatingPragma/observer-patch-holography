"""Single opening bursts, with later work probes on the first continuing bank."""

import argparse
from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
EXTRA = (3, 3, 1, 2, 3, 1)


def probes(bank, reverse, sites):
    grants = {s: 6480 for s in sites}
    live = LAB["reserve"](bank, grants)
    tests = []
    for s, n in grants.items():
        cuts = [len(live.words(i)) for i in range(38)]
        LAB["advance_reserved"](live, {s: n}, reverse=reverse)
        assert live.settled and (live.stock[:38] == 1).all()
        tests.append(dict(source=s, count=n, digest=live.fingerprint(),
                          tape=[live.words(i)[cut:].tobytes().hex() for i, cut in enumerate(cuts)]))
    assert not live.remaining
    return tests


def record(seed, extra, priority, reverse):
    opts = dict(level=int(seed >= 63449), placement=1, seed=seed, stock=1,
                reverse_priority=priority)
    a = LAB["prepare"](**opts)
    sites = list(map(int, a.active.nonzero()[0]))
    a.stock[sites[::2]] += extra
    assert all(a.stock[i] == 1+extra*int(i % 2 == 0) for i in sites)
    bank = LAB["Settlement"](a).advance(reverse=reverse)
    assert bank.settled and (bank.stock[sites] == 1).all()
    books = [bank.words(i).tobytes().hex() for i in sites]
    data = dict(law=LAB["VERSION"], options=opts, sites=sites,
                names=[a.address(i) for i in sites], extra=extra, sink=a.sink,
                graph=a.near[sites].tolist(), intake=a.priority[sites].tolist(),
                digest=bank.fingerprint(), tape=books)
    if seed == 63445 and not priority:
        assert sites == list(range(38))
        data["trials"] = probes(bank, reverse, (21, 32, 22))
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create a missing archive")
    args = parser.parse_args()
    cases = []
    for seed, extra in enumerate(EXTRA, 63445):
        for priority in (False, True):
            data = record(seed, extra, priority, False)
            assert data == record(seed, extra, priority, True)
            cases.append(data)
            print(seed, priority, len(data["sites"]), sum(map(len, data["tape"]))//2, flush=True)
    raw = json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "returns.json.xz"
    if args.record and not file.exists():
        with file.open("xb") as out:
            out.write(lzma.compress(raw, preset=4))
    assert raw == lzma.decompress(file.read_bytes())
    print(sha256(raw).hexdigest(), file.stat().st_size)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
