"""Check all inquiry payments, priced holdings and the 85-station ternary inventories."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PAIR = runpy.run_path(str(HERE.parents[5] / "joint/pair_line/read.py"))
read_books, signed, meter, readings = (
    PAIR[k] for k in ("read_books", "signed", "meter", "readings")
)
DONORS = (32674328, 32674332, 33360898)
EXTERNAL, A, B, WATCH = 32674323, 33360896, 32674305, 33360903
NEAR, FAR = 32674317, 32674318


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def local(arm):
    return [bytes.fromhex(frame.get(str(WATCH), "")) for frame in arm["shots"]]


def main():
    data = load(HERE / "inquiry.json.gz")
    original = load(HERE / "books.json.gz")
    assert data["watch"] == WATCH and len(data["groups"]) == 2
    for priority, group in enumerate(data["groups"]):
        roster, cases = group["roster"], group["cases"]
        old = next(
            g for g in original["groups"] if g["priority"] == priority and g["routed"]
        )
        q, offsets = meter(roster, original["support"], original["reporters"])
        assert [signed(q.get(u, 0)) for u in (*DONORS, B, A, EXTERNAL, WATCH)] == [
            0,
            1,
            -1,
            0,
            1,
            0,
            0,
        ]

        def measure(panel):
            return readings(panel, roster, original["reporters"], q, offsets)

        baseline = measure(cases[f"{DONORS[0]}/route"]["cold"])[1]

        def advance(initial, grants, frames, final):
            holding, charge = measure(initial)
            for u in grants:
                holding[u] += 1
                charge[u] += q.get(u, 0)
            for frame in frames:
                _, paid = read_books(frame, roster)
                for (u, v, tag), n in paid.items():
                    assert tag == 0
                    holding[u] -= n
                    holding[v] += n
                    charge[u] -= n * q.get(v, 0)
                    charge[v] += n * q.get(v, 0)
            measured, net = measure(final)
            assert all(measured[u] == holding[u] for u in measured)
            assert all(net[u] == signed(charge[u]) for u in net)
            return signed(sum(net.values()) - sum(baseline.values()))

        for key, row in cases.items():
            source, mode = key.split("/")
            source = int(source)
            path = original["leads"][str(source)]
            if mode == "preset":
                assert row["grants"] == [B] and not row["feed"]
            else:
                extra = {"outside": [EXTERNAL], "near": [NEAR], "far": [FAR, NEAR]}.get(
                    mode, []
                )
                route = extra + path
                expected = {
                    "outside": [EXTERNAL, EXTERNAL],
                    "balanced": [source, EXTERNAL],
                    "near": [NEAR],
                    "far": [FAR],
                }.get(mode, [source])
                assert row["grants"] == expected
                for frame, (u, v) in zip(
                    row["feed"], zip(route[:-2], route[1:-1]), strict=True
                ):
                    assert read_books(frame, roster)[1] == Counter({(u, v, 0): 1})
            assert read_books(row["common"], roster)[1] == Counter({(B, A, 0): 1})
            initial = signed(
                sum(measure(row["cold"])[1].values()) - sum(baseline.values())
            )
            assert initial == (
                signed(q.get(source, 0))
                if mode == "preset"
                else int(mode in ("near", "far"))
            )
            fed = advance(row["cold"], row["grants"], row["feed"], row["held"])
            assert fed == signed(initial + sum(q.get(u, 0) for u in row["grants"]))
            for enable in (0, 1):
                arm = row["arms"][str(enable)]
                end = advance(
                    row["held"], [A] * enable, [row["common"], *arm["cuts"]], arm["end"]
                )
                assert end == signed(fed + enable)
                assert (
                    len(arm["shots"]) == 30
                    and advance(arm["end"], [WATCH] * 30, arm["shots"], arm["after"])
                    == end
                )
                if mode == "route":
                    archive = old["cases"][f"{source}/{enable}"]
                    assert [*row["feed"], row["common"]] == [
                        w for code, w in archive["feed"] if code == 0
                    ]
                    assert arm["cuts"] == [c["words"] for c in archive["cuts"]]
                    assert arm["end"]["assay"] == archive["end"]["assay"]
                    assert all(
                        arm["end"]["prices"][k] == v
                        for k, v in archive["end"]["prices"].items()
                    )
            if mode == "route":
                preset = cases[f"{source}/preset"]
                assert (row["held"], row["common"], row["arms"]) == (
                    preset["held"],
                    preset["common"],
                    preset["arms"],
                )
        near, far = (cases[f"32674328/{name}"] for name in ("near", "far"))
        assert (signed(q.get(NEAR, 0)), signed(q[FAR])) == (0, -1)
        assert (
            near["cold"] == far["cold"]
            and near["feed"] == far["feed"][1:]
            and near["common"] == far["common"]
        )

        def difference(n, f):
            nstock, ncharge = measure(n)
            fstock, fcharge = measure(f)
            assert nstock == fstock
            assert {
                u: signed(fcharge[u] - ncharge[u])
                for u in ncharge
                if fcharge[u] != ncharge[u]
            } == {FAR: -1}

        difference(near["held"], far["held"])
        for enable in ("0", "1"):
            narm, farm = (r["arms"][enable] for r in (near, far))
            assert narm["cuts"] == farm["cuts"] and narm["shots"] == farm["shots"]
            assert all(
                str(FAR) not in frame
                for frame in [near["common"], *narm["cuts"], *narm["shots"]]
            )
            assert local(narm) == local(cases["32674328/route"]["arms"][enable])
            for section in ("end", "after"):
                difference(narm[section], farm[section])
            for arm, first in ((narm, NEAR), (farm, 32674313)):
                task = arm["after"]["prices"][str(FAR)]
                assert task["cost"] == 1 and not task["free"]
                assert read_books(task["words"], roster)[1] == Counter(
                    {(FAR, first, 0): 1}
                )
            words = [local(cases[f"{u}/route"]["arms"][enable]) for u in DONORS]
            assert words[0][:29] == words[1][:29]
            assert (
                next(
                    i + 1
                    for i, (a, b) in enumerate(zip(words[0], words[2], strict=True))
                    if a != b
                )
                == 4
            )
            if enable == "0":
                assert words[0] == words[1] and len({tuple(w) for w in words}) == 2
                continue

            def receipts(raw):
                return [roster[str(WATCH)][1][b - 3] for b in raw if b >= 3]

            counts = [(len(receipts(w[3])), len(receipts(w[29]))) for w in words]
            assert counts == [(0, 3), (0, 4), (1, 3)]
            x, y, z = 33360898, 33360900, 33360896
            assert [receipts(w[29]) for w in words] == [
                [x, y, z],
                [x, y, z, x],
                [y, z, x],
            ]
            outside, balanced = (
                local(cases[f"32674332/{mode}"]["arms"][enable])
                for mode in ("outside", "balanced")
            )
            assert [
                i
                for i, (a, b) in enumerate(zip(outside, balanced, strict=True), 1)
                if a != b
            ] == [12, 13, 14]
            assert b"".join(outside) != b"".join(balanced)
            assert (
                outside[29] == balanced[29] == words[1][29]
                and not receipts(outside[3])
                and not receipts(balanced[3])
            )
    print(
        "Original donor residues 0,+1,-1: catcher receipt counts at grants 4 and 30 are (0,3),(0,4),(1,3)."
    )
    print(
        "All 30 whole-apparatus books repeat on their preset copies. Added charge on every preset is +1 when A is enabled."
    )
    print(
        "On the common opening a second zero-coefficient donor reproduces the grant-30 positive-route word; full local records distinguish the funded controls at grants 12–14."
    )
    print(
        "On one extended opening equal work at two upstream donors adds different charge; every post-inlet word agrees through grant 30. The far donor's one-grant issue exposes the difference."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
