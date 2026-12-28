"""Freeze predictions before opening the receiving answers."""

import argparse
import gzip
from hashlib import sha256
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if __package__:
    from .compare import prepare
    from .panels import archive, disclose, encode, panels
else:
    sys.path.insert(0, str(HERE))
    from compare import prepare
    from panels import archive, disclose, encode, panels


def forecast(sites, panel):
    data = disclose(sites, panel)
    if isinstance(data, int):
        return dict(insufficient=data)
    predict = prepare(*data)
    return dict(forward=predict(forward=True), signed=predict(), control=predict(control=True))


def results():
    return [
        [forecast(sites, panel) for panel in panels({h: r["near"] for h, r in sites.items()})]
        for sites in archive()
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze", action="store_true", help="Write a new file once")
    args = parser.parse_args()
    raw = encode(results())
    path = HERE / "forecast.json.gz"
    if args.freeze:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Uncompressed SHA256", sha256(raw).hexdigest())


if __name__ == "__main__":
    main()
