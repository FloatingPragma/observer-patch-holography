"""Extend the no-release calibration up to the first quiet (34,1)."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from engine import Settlement, prepare  # noqa: E402


def capture():
    held = json.loads(
        decompress(
            (
                HERE.parent / "charge/junctions/return_probe/held/calibration.json.gz"
            ).read_bytes()
        )
    )
    for seed in range(5064, 5320):
        opening = prepare(0, placement=1, seed=seed, stock=4, reverse_priority=False)
        first = Settlement(opening).advance()
        assert first.near[:38].tolist() == held["near"]
        assert first.priority[:38].tolist() == held["priority"][0]
        assert first.settled and all(first.stock[:38] == 1)
        assert all(first.mask[:38] == 31)
        again = Settlement(
            prepare(0, placement=1, seed=seed, stock=4, reverse_priority=False)
        ).advance(reverse=True)
        assert again.settled
        books = [first.words(i).tobytes().hex() for i in range(38)]
        assert books == [again.words(i).tobytes().hex() for i in range(38)]
        assert all(again.hand[:38] == first.hand[:38])
        yield dict(seed=seed, books=books)
        if first.hand[34] == 1:
            return


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    data = list(capture())
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    print(len(data), data[-1]["seed"], sha256(raw).hexdigest(), flush=True)
    path = HERE / "continued.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    main()
