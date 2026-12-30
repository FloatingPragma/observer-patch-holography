"""Execute each registered program on one uninterrupted ordinary four-home bank."""
from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent

if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    acquire = run_path(str(HERE.parent / "acquire.py"))["acquire"]
    for name, plan in json.loads((HERE / "forecast.json").read_text())["runs"].items():
        data = acquire(plan)
        path = HERE / f"{name}-books.json.gz"
        if args.record:
            with path.open("xb") as out:
                out.write(gzip.compress(data, mtime=0))
        assert gzip.decompress(path.read_bytes()) == data
        print(name, json.loads(data)["collector"], "paid purchases, including opening")
