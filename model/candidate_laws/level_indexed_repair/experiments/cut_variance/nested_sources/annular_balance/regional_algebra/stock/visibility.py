"""Which two interior observers positively read the optional grant at 6?"""

from argparse import ArgumentParser
from collections import deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def read(ann):
    cut = ann.parents[1]
    setup = load(cut / "books-202-1500.json.gz")
    sites = {int(h): row for h, row in setup["sites"].items()}
    inside = list(
        run_path(str(cut / "shared/measure.py"))["rims"](sites, setup["sink"])
    )[3][0]
    original = load(ann / "books.json.gz")["1502"]["arms"]
    probes = load(ann / "exit_aperture/probe-books.json.gz")["cases"]
    assert {5, 12, 14, 27} <= inside and 6 not in inside
    history = {}
    replies = {}
    for donor in (0, 3):
        for mask in range(8):
            bank = original[f"{mask}/{donor}"]
            history[donor, mask] = tuple(
                bytes.fromhex(bank.get(str(h), "")) for h in sorted(inside)
            )
            probe = probes[f"1502/{mask}/{donor}"]["walks"]["5"]
            queues = {int(h): deque(bytes.fromhex(words)) for h, words in probe.items()}
            # The mounted packet starts at 5, then only its recipient may issue.
            # Recover the two signed reports from actual paired contacts.
            emitter, receiver, path = 5, None, []
            while queues[emitter]:
                w = queues[emitter].popleft()
                assert w & 7 < 3
                receiver = sites[emitter]["near"][w & 7]
                v = queues[receiver].popleft()
                assert v & 7 == 3 + sites[receiver]["priority"].index(emitter)
                assert v >> 3 == w >> 3 == 31
                path.append((emitter, receiver))
                emitter = receiver
            assert not any(queues.values())
            first_issue = path[0]
            first_receipt = next(t for t in path if t[1] == 12)
            upto = path[: path.index(first_receipt) + 1]
            homes = [5, *(v for _, v in upto)]
            # The slow route leaves the selected interior at 46 and reenters at 27.
            assert homes == (
                [5, 12] if donor == 3 and mask & 4 else [5, 14, 31, 46, 27, 12]
            )
            assert 46 not in inside
            assert first_issue[0] == 5
            word5, word12 = (bytes.fromhex(probe[str(h)])[0] for h in (5, 12))
            assert word5 & 7 < 3 and sites[5]["near"][word5 & 7] == first_issue[1]
            assert (
                word12 & 7 >= 3
                and sites[12]["priority"][(word12 & 7) - 3] == first_receipt[0]
            )
            replies[donor, mask] = (first_issue[1], first_receipt[0])
    for donor in (0, 3):
        for x in range(8):
            for y in range(8):
                kept = 1 if donor == 0 else 5
                assert (history[donor, x] == history[donor, y]) == (
                    (x & kept) == (y & kept)
                )
                assert replies[donor, x] == (
                    (12, 5) if donor == 3 and x & 4 else (14, 27)
                )
        for mask in range(4):
            a, b = history[donor, mask], history[donor, mask + 4]
            assert all(
                later.startswith(earlier) for earlier, later in zip(a, b, strict=True)
            )
            assert (a == b) == (donor == 0)
    return replies


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--area", type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    ann = args.area or next(p for p in HERE.parents if p.name == "annular_balance")
    read(ann.resolve())
    print(
        "Opening 1502, cut 3: observer 5 pays 14 or 12; 12 receives from 27 or 5. Verified 16 paired positive responses and all original journal partitions."
    )
