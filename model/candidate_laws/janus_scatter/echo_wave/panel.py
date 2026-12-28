"""Export just the received words after two complete, agreeing settlements."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from ...janus.fields.transit.erasure import contacts
from .release import encode, paired


def received(books, near):
    # A packet is measured by its receiver. Compare the other end only for audit.
    data = bytearray()
    for i, history in enumerate(books):
        for r, entry in enumerate(history[1:]):
            if len(entry.received) != 3:
                raise ValueError("A contact is missing")
            for k, (j, word) in enumerate(entry.received):
                if j != near[i][k] or word != books[j][r].reply:
                    raise ValueError("Correspondence changed")
                if len(word) != (10 if r else 4) or word[0] != int(r > 0):
                    raise ValueError("Unexpected word")
                data.extend(encode(word)[1:])
    return data


def write_part(job, *, check=None):
    root, directory, level, mode, start, count = job
    near = contacts(20*4**level)
    if mode not in ("survey", "echo", "literal"):
        raise ValueError("Unknown panel")
    survey = mode == "survey"
    literal = mode == "literal"
    suffix = mode if survey else str(int(literal))
    path = directory / f"{start}-{suffix}.bin"
    with path.open("xb") as out:
        for seed, digest, arms in paired(root, level, start, count,
                                         literal=literal, survey=survey):
            out.write(seed.to_bytes(4, "big"))
            out.write(digest)
            for books in arms:
                if check is not None:
                    check(books, near)
                out.write(received(books, near))
    return path.name


REFERENCE_START = 54300000
REFERENCE_COUNT = 1024


def jobs(root, directory, *, small=False, survey=False, reference=False):
    if reference:
        for first in range(REFERENCE_START, REFERENCE_START+REFERENCE_COUNT, 32):
            yield root, directory, 1, "echo", first, 32
        return
    spec = ((0, 54100000, 2048), (1, 54200000, 2048)) if survey else (
        (0, 53800000, 2048), (1, 53900000, 1024))
    for level, base, n in spec:
        size = 2 if small else 32
        if small:
            base -= 100
            n = size
        for first in range(base, base+n, size):
            for mode in (("survey",) if survey else ("literal", "echo")):
                yield root, directory, level, mode, first, size


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kernel", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("-j", type=int, default=2)
    parser.add_argument("--small", action="store_true", help="use only separate smoke seeds")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--survey", action="store_true", help="run the three return settings")
    mode.add_argument("--reference", action="store_true", help="run the fixed wave comparison")
    args = parser.parse_args()
    if args.reference and args.small:
        parser.error("The reference test requires the complete panel")
    args.out.mkdir(exist_ok=False)
    with ProcessPoolExecutor(max_workers=args.j) as pool:
        tasks = jobs(args.kernel, args.out, small=args.small, survey=args.survey,
                     reference=args.reference)
        for i, name in enumerate(pool.map(write_part, tasks)):
            if i % 8 == 0:
                print(i+1, name, flush=True)
