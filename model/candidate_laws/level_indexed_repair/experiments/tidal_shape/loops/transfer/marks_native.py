"""Two passive registrations at 5 on the same q97 payments, from the opening."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
NATIVE = run_path(str(HERE.parent / "listener_native.py"))
KINDS = ("collar", "moved", "twice")


def acquire():
    """Index by arm / units moved / priority reversed / peer / receiver.

    Each list starts at the receiver's first receipt after the cut.
    Values are absolute carried credits on the other book.
    """
    old = json.loads(gzip.decompress((HERE.parent / "listener.json.gz").read_bytes()))
    twice = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    data = {}
    for priority in (False, True):
        order = str(int(priority))
        for peer in (12, 46):

            def run(reverse):
                return NATIVE["record"](
                    reverse, priority, readers=(peer, 5), shifts=(0, 1, 2)
                )

            runs = run(False)
            assert runs == run(True)
            assert runs.keys() == old.keys() == twice.keys()
            for arm, cases in runs.items():
                source = NATIVE["SOURCE"][arm]
                assert source["start"]["18"][0] == 57
                for shift, kind in enumerate(KINDS):
                    record = cases[kind]
                    if shift == 2:
                        reference = twice[arm][order]
                    else:
                        earlier = old[arm][kind]
                        reference = source[kind] if shift == 0 else earlier
                    words = reference["words"].copy()
                    if shift < 2 and priority:
                        words["27"] = earlier["reversed"]["word"]
                    assert words == record["words"]
                    assert reference["loss"] == record["loss"]
                    assert reference.get("extra", {}) == record["extra"]
                    front = record["front"]
                    assert set(front) == {"5", str(peer)}
                    for v, marks in front.items():
                        assert len(marks) == sum(
                            t >= 3 for t in bytes.fromhex(words[v])
                        )
                        assert marks == sorted(marks)
                    entry = data.setdefault(arm, {}).setdefault(str(shift), {})
                    entry.setdefault(order, {})[str(peer)] = front
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes once.")
    raw = acquire()
    path = HERE / "marks.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both orders agree on all 36 registrations and match the earlier payments.")
