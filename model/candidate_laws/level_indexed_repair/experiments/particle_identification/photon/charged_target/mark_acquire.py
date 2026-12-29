"""Ask the charged target for the payload on its own first receipt."""

from collections import deque
from dataclasses import replace
from pathlib import Path
import gzip
import json
import runpy
import sys

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE / "acquire.py"))
READ = runpy.run_path(str(HERE / "read.py"))
A, B, T = LAB["A"], LAB["B"], LAB["T"]
MARKER, CLOSE = 2038, 32676887
ARCHIVE = READ["load"](HERE / "held.json.gz")


def serialize(words, path):
    queue = {int(u): deque(bytes.fromhex(s)) for u, s in words.items()}
    pairs = bytearray()
    for u, v in zip(path, path[1:]):
        out, inc = queue[u].popleft(), queue[v].popleft()
        assert out % 8 == READ["neighbours"](u).index(v)
        assert inc % 8 == 3 + READ["inbound"](v).index(u)
        assert out // 8 == inc // 8
        pairs.extend((out, inc))
    assert all(not remain for remain in queue.values())
    return pairs.hex()


def take(width):
    output = {}
    for donor in (B, A):
        for turn in (1, -1):
            for sign in (-1, 0, 1):
                old = ARCHIVE[str(donor)]["trials"]
                for arm in ("flight", "direct", "miss", "blank", "relay"):
                    if arm == "relay" and turn == -1:
                        continue
                    baseline = "flight" if arm == "relay" else arm
                    previous = old[f"{turn}/{sign}/{baseline}"]["science"]
                    start = donor if arm == "direct" else 1940
                    path = READ["path_of"](previous, start)
                    if arm == "relay":
                        assert path[:3] == [1940, 2035, MARKER]
                        path = path[2:]
                    for mounted in (0, 1):
                        mesh, ids = LAB["setup"](width, turn, sign, arm, donor)
                        stock, mask = mesh.stock.copy(), mesh.mask.copy()
                        assert not mask.any()
                        mask[ids[MARKER]] = mounted
                        if arm != "blank":
                            stock[ids[path[0]]] += 1
                        bank = LAB["SP"]["Settlement"](
                            replace(mesh, stock=stock, mask=mask)
                        )
                        if arm in ("blank", "miss"):
                            bank.advance()
                        else:
                            bank.advance(limit=len(path) - 1 + path[0] % 2)
                        science = serialize(LAB["book"](bank), path)
                        # The named closing contact is distinct from the two
                        # scientific incident payers. Only CLOSE can issue now.
                        child = LAB["reserve"](bank, {ids[CLOSE]: 3})
                        LAB["admit"](child, {ids[CLOSE]: 3}, limit=0)
                        close = []
                        for _ in range(3):
                            assert LAB["ATTEMPT"](child, ids[CLOSE])
                            out = int(child.words(ids[CLOSE])[-1])
                            v = LAB["peers"](CLOSE)[out % 8]
                            inc = int(child.words(ids[v])[-1])
                            close.append((out, inc))
                            if v == T:
                                break
                        assert v == T
                        output[f"{donor}/{turn}/{sign}/{arm}/{mounted}"] = [
                            science,
                            close,
                            child.words(ids[T]).tobytes().hex(),
                        ]
    return output


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing book.")
    data = take(2)
    assert data == take(3)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "mark.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(data), "matched native marked and unmarked trials.")
