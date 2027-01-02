"""Purchase from two distant stations in succession without resetting the bank."""

import argparse
from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))


def release(seed, reverse):
    if seed == 63427:
        sources = [24, 22, 22, 24]
    else:
        sources = [22, 24] + ([22, 24, 24, 22] if seed % 2 else [24, 24, 22, 22])
    options = dict(level=0, seed=seed, placement=1, stock=4,
                   reverse_priority=(seed != 63427 and bool(seed % 2)))
    a = LAB["prepare"](**options)
    cold = LAB["Settlement"](a).advance(reverse=reverse)
    assert cold.settled and (cold.stock[:38] == 1).all()
    bank = LAB["reserve"](cold, {x: 6480*sources.count(x) for x in set(sources)})
    starts = [len(cold.words(i)) for i in range(38)]
    trials = []
    for x in sources:
        LAB["advance_reserved"](bank, {x: 6480}, reverse=reverse)
        assert bank.settled and (bank.stock[:38] == 1).all()
        trial = [bank.words(i)[j:].tobytes().hex() for i, j in enumerate(starts)]
        trials.append(dict(source=x, tape=trial, digest=bank.fingerprint()))
        starts = [len(bank.words(i)) for i in range(38)]
    assert not bank.remaining
    return dict(law=LAB["VERSION"], options=options, sink=a.sink,
                graph=a.near[:38].tolist(), intake=a.priority[:38].tolist(),
                names=[a.address(u) for u in range(38)], digest=cold.fingerprint(),
                opening=[cold.words(u).tobytes().hex() for u in range(38)],
                trials=trials)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create a missing archive")
    args = parser.parse_args()
    cases = []
    for seed in (63427, 63440, 63441, 63442, 63443):
        data = release(seed, False)
        assert data == release(seed, True)
        cases.append(data)
    raw = json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "order.json.xz"
    if args.record and not target.exists():
        with target.open("xb") as file:
            file.write(lzma.compress(raw, preset=4))
    assert raw == lzma.decompress(target.read_bytes())
    print(sha256(raw).hexdigest(), target.stat().st_size)
