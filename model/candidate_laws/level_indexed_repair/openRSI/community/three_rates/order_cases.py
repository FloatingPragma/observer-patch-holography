"""Check the 160 half-success transports for the first sign at A."""

from gzip import decompress
from itertools import product
from json import loads
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("compressed.py")))
BITS = (0, 1)


def patterns():
    # Singleton demands are positive. Positive record digits 1,2 give bits 0,1.
    for d, f in product(BITS, product(BITS, repeat=4)):
        m = dict.fromkeys(C["RECORDS"], C["ZERO"])
        for z in m:
            a, b, c = z
            if a and b and c:
                m[z] = (1, 1, f[2 * (a - 1) + b - 1])
            elif a and b:
                m[z] = (b - 1, 1, 0)
            elif a and c:
                m[z] = (1, 0, d)
            elif b and c:
                m[z] = (0, c - 1, 1)
        yield m

    for d, e, g, f in product(BITS, BITS, BITS, product(BITS, repeat=4)):
        m = dict.fromkeys(C["RECORDS"], C["ZERO"])
        for z in m:
            a, b, c = z
            if a and b and c:
                m[z] = (0, f[2 * (a - 1) + c - 1], g)
            elif a and b:
                m[z] = (b - 1, 1, 0)
            elif a and c:
                m[z] = (1, 0, a - 1)
            elif b and c:
                m[z] = (0, d, e)
        yield m


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    data = loads(
        decompress(Path(__file__).with_name("order_cases.json.gz").read_bytes())
    )
    assert len(data) == 160
    for m, row in zip(patterns(), data, strict=True):
        C["check"](row, m, 1, 2, False)
    print("Verified 32 + 128 half-success transports including all failures.")


if __name__ == "__main__":
    main()
