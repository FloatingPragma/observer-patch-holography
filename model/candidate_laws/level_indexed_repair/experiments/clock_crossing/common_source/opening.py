"""One large opening on the uncut sphere, all stations through settlement."""

import argparse
from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
PROGRAM = {63430: [6], 63431: [12], 63432: [6, 12], 63433: [0, 6], 63434: [0, 6, 12],
           63435: [3], 63436: [0], 63437: [12], 63438: [0, 12], 63439: [6], 63444: [12]}
EXTRA = {63435: 81001, 63436: 70003, 63437: 79007, 63438: 87011, 63439: 83021}


def release(seed):
    sources = PROGRAM[seed]
    options = dict(level=0, seed=seed, placement=1, stock=1, reverse_priority=bool(seed % 2))
    a = LAB["prepare"](**options)
    assert a.active[:38].all() and a.active.sum() == 38
    for u in sources:
        a.stock[u] += EXTRA.get(seed, 72000)
    run = LAB["Settlement"](a).advance()
    assert run.settled and (run.stock[:38] == 1).all()
    other = LAB["Settlement"](a).advance(reverse=True)
    assert other.settled and other.fingerprint() == run.fingerprint()
    return dict(law=LAB["VERSION"], options=options, sink=a.sink,
                graph=a.near[:38].tolist(), intake=a.priority[:38].tolist(),
                names=[a.address(u) for u in range(38)], digest=run.fingerprint(),
                extra=EXTRA.get(seed, 72000), sources=sources,
                tape=[run.words(u).tobytes().hex() for u in range(38)])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create missing books")
    parser.add_argument("--seed", type=int, choices=PROGRAM)
    options = parser.parse_args()
    for seed in PROGRAM if options.seed is None else [options.seed]:
        data = release(seed)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        target = HERE / f"{seed}.json.xz"
        if options.record and not target.exists():
            with target.open("xb") as file:
                file.write(lzma.compress(raw, preset=4))
        assert raw == lzma.decompress(target.read_bytes())
        print(seed, sha256(raw).hexdigest(), target.stat().st_size, flush=True)
