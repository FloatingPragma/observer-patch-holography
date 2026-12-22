"""Bounded standard-library replay of the contact ruler, isolation census and sky test."""

from array import array
import ast
import gzip
import json
import math
from pathlib import Path
import struct
import sys
import zipfile

HERE = Path(__file__).resolve().parent


def column(archive, name):
    with archive.open(name + ".npy") as src:
        if src.read(8) != b"\x93NUMPY\x01\x00":
            raise ValueError("Unexpected NPY revision")
        header = ast.literal_eval(
            src.read(struct.unpack("<H", src.read(2))[0]).decode("ascii")
        )
        element = {"<i4": "i", "|i1": "b", "|u1": "B", "<u2": "H"}[header["descr"]]
        flat = array(element)
        flat.frombytes(src.read())
    if sys.byteorder == "big" and flat.itemsize > 1:
        flat.byteswap()
    if len(flat) != math.prod(header["shape"]) or header["fortran_order"]:
        raise ValueError("Unexpected contact record layout")
    return flat


def track(archive, depth):
    key = f"L{depth}_"
    adj, back, gates, first, second = [
        column(archive, key + item)
        for item in ("adj", "back", "gate", "first", "second")
    ]

    def cross(dart):
        other = 3 * adj[dart] + back[dart]
        if adj[dart] < 0 or 3 * adj[other] + back[other] != dart:
            raise ValueError("Contact is absent or nonreciprocal")
        if (gates[other], first[other], second[other]) != (
            16 * (gates[dart] % 16) + gates[dart] // 16,
            first[dart],
            second[dart],
        ):
            raise ValueError("Shared records disagree")
        return other

    def ring(start):
        route = [start]
        while len(route) <= 6:
            face, slot = divmod(cross(route[-1]), 3)
            nxt = 3 * face + (slot + 1) % 3
            if nxt == start:
                return route
            route.append(nxt)
        raise ValueError("Corner circuit does not close")

    face, slot = column(archive, key + "seed")
    dart = 3 * face + slot
    assert len(ring(dart)) == 5
    for hops in range(1, 20_001):
        ports = ring(cross(dart))
        if len(ports) == 5:
            return hops
        assert len(ports) == 6
        dart = ports[3]
    raise ValueError("Route is too long for the protocol")


def isolated(rows):
    count = 0
    for off in range(0, len(rows), 24):
        blocked = []
        for j in (off, off + 8, off + 16):
            own, peer, g, h, a, b, c, d = rows[j : j + 8]
            assert (h, b, d) == (16 * (g % 16) + g // 16, a, c)
            blocked.append(((own >> (g % 16)) ^ (peer >> (g // 16))) & 1)
        count += all(blocked)
    return count, len(rows) // 24


def main():
    receipt = json.loads((HERE / "results.json").read_bytes())
    with zipfile.ZipFile(HERE / "contacts.npz") as survey:
        for depth in (0, 1, 2, 6, 12, 13):
            row = receipt["surveys"][str(depth)]
            hops = track(survey, depth)
            assert row["straight_path_edges"] == hops == 2**depth
            if depth:
                cuts, n = isolated(column(survey, f"L{depth}_stars"))
                assert (cuts, n) == (row["isolated"], row["stars"])
                print(f"OW-28 level {depth}: {hops} edges, {cuts}/{n} isolated cells")
    source = HERE.parents[2] / "row_28/submission"
    settings = json.loads((source / "inputs.json").read_bytes())
    lp = float(settings["planck_length_m"])
    value = 3 * math.pi * 1e122 / (5 * float(settings["pixel"]) * 4**202)
    observations = []
    with gzip.open(source / "inputs-desi.txt.gz", "rt") as columns:
        for line in columns:
            if not line.startswith("#"):
                _, w, h, omega = map(float, line.split())
                x = (
                    3
                    * omega
                    * (h * 1e3 / 3.0856775814913673e22 * lp * 1e61 / 299792458) ** 2
                )
                observations.append((x, w))
    weight = math.fsum(w for _, w in observations)
    mean = math.fsum(x * w for x, w in observations) / weight
    sigma = math.sqrt(math.fsum(w * (x - mean) ** 2 for x, w in observations) / weight)
    z0, z1 = (value - mean) / sigma, (value * 8 / 7 - mean) / sigma
    assert len(observations) == 59891 and weight == 169444
    expected = json.loads((HERE / "sky.json").read_bytes())
    assert abs(z0 - expected["whole_offset_posterior_sd"]) < 1e-10
    assert abs(z1 - expected["at_mean_loss_offset_posterior_sd"]) < 1e-10
    assert 5.75 < z1 < 5.78 and -4.29 < z0 < -4.28
    print(f"DESI posterior SD offsets: whole {z0:+.5f}, mean loss {z1:+.5f}")


if __name__ == "__main__":
    main()
