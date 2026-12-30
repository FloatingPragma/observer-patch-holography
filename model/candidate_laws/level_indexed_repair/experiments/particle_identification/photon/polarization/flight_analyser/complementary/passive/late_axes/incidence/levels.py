"""Certify the local optical instrument and all its ports on every level 10–202."""
from pathlib import Path
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
PARTICLES = next(parent for parent in HERE.parents if parent.name == "particle_identification")
grid = runpy.run_path(str(PARTICLES / "levels.py"))


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))["202"]


def complete_chart(archive):
    # Exactly one physically live neighbour was outside the eight-contact collar.
    observer = 32676938
    donor = 32676943
    port = archive["chart"][str(observer)]
    assert port == [[None, donor, 32676981], [32676981, donor, None]]
    port[0][0] = 32676955
    port[1] = [32676981, 32676955, donor]
    for arm in archive["arms"].values():
        for kind in ("before", "books"):
            if kind in arm:
                word = bytes.fromhex(arm[kind][str(observer)])
                assert len(word) == 2 and word[0] & 7 == 4 and word[1] & 7 == 2
                arm[kind][str(observer)] = bytes([word[0] + 1, word[1]]).hex()
        arrivals = [row for row in arm["contacts"] if row[1] == observer]
        assert len(arrivals) == 1 and arrivals[0][0] == donor and arrivals[0][3] & 7 == 4
        arrivals[0][3] += 1
    return archive


def main():
    parent = HERE.parent
    optics = complete_chart(read(parent / "books.json.gz"))
    incidence = complete_chart(read(HERE / "books.json.gz"))
    work = read(parent / "absorption/jobs.json.gz")
    roster = {}
    for archive in (optics, incidence, work):
        for name, ports in archive["chart"].items():
            assert roster.setdefault(int(name), ports) == ports
    for archive in (optics, incidence):
        for arm in archive["arms"].values():
            assert set(map(int, arm["books"])) <= roster.keys()
            assert all(row[0] in roster and row[1] in roster for row in arm["contacts"])
    for job in (*work["trials"].values(), *work["scale"], work["substitute"]["job"]):
        assert set(map(int, job["payee_books"])) <= roster.keys()
        assert all(src in roster and dst in roster for src, dst, *_ in job["sales"])
        assert all(writer in roster for _, _, writer in job["pages"])
    # The archive omits the name on an edge leading to a physical drain.
    # Check also those geometric neighbours and the reciprocal slots.
    reference = {u: [grid["door"](202, u, k) for k in range(3)] for u in roster}
    names = set(roster) | {v for ports in reference.values() for v, _ in ports}
    assert len(roster) == 60 and len(names) == 87
    assert 40 * 4**9 <= min(names) <= max(names) < 40 * 4**10
    for level in range(10, 203):
        assert not {u // 2 for u in names} & grid["protected"](level)
        for u, (outgoing, incoming) in roster.items():
            assert not grid["drains"](level, u)
            neighbors = []
            for k, (v, back) in enumerate(reference[u]):
                assert grid["door"](level, u, k) == (v, back)
                assert grid["door"](level, v, back) == (u, k)
                neighbors.append(None if grid["drains"](level, v) else v)
            assert outgoing == neighbors
            ordered = sorted((v for v in neighbors if v is not None), reverse=True)
            assert incoming == ordered + [None] * (3 - len(ordered))
    assert (len(optics["arms"]), len(incidence["arms"]), len(work["trials"])) == (120, 360, 72)
    print("193 levels: identical ports, reciprocal slots, drains and priorities at the "
          "60 optical workers, covering 87 registers and neighbours.")
    print("Transfer covers 120 late settings and controls, 360 incidence trials, "
          "72 downstream work assays, three standards and the local replacement.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
