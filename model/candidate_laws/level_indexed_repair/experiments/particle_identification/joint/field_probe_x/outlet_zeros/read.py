"""Cross-read the three physical outlets before transferring any electric gain."""

from fractions import Fraction as F
from itertools import accumulate
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
PI = HERE.parents[2]
MOBILE = PI / "energy/rest_pair/optical_x/mobile_meter/single_redemption"
PORT = PI / "photon/static_response/mass_support/charged_probe/packet/same_port"
REGION = PI / "joint/exit_charge"
PT, WEST, EAST = 33363974, 32670726, 32676864
W, P, T = 32670721, 33363969, 33363973
N, Z = 33358336, 33358343


def load(p):
    with gzip.open(p) as f:
        return json.load(f)


def clocks():
    reader = run_path(str(MOBILE / "read.py"))
    archives = load(MOBILE / "receipts.json.gz")
    out = reader["OUT"]
    columns, g = reader["standards"]()
    half = dict(zip(out, (-2, 1, F(-5, 2), 3, -3, -3, 0, 1, 2), strict=True))
    # These opposite candidate gains on the same nine received-count panel
    # both predict the independent measured purchased standards.
    for u, value in ((T, 1), (Z, 1), (N, 0), (33358338, 0)):
        assert all(
            sum(columns[u][v] * h.get(v, 0) for v in out) == 822 * value
            for h in (g, half)
        )
    for key in ("5/1/P", "6/-1/P"):
        row = archives[key]
        assert row["tickets"][7][1] == row["site"] == P
        pilots = {int(v): u for v, u in row["pilots"].items()}
        assert (pilots[PT], pilots[WEST], pilots[EAST]) == (
            33363971,
            32670723,
            32676871,
        )
        inputs = {}
        for arm in ("held", "redeemed"):
            _, bins = reader["checked_books"](row["arms"][arm], row["graph"], pilots)
            inputs[arm] = {v: list(accumulate(bins[v])) for v in out}
        held, loaded = inputs["held"], inputs["redeemed"]
        for v, mark, counts in (
            (PT, 46, (17, 18)),
            (WEST, 430, (4, 5)),
            (EAST, 161, (1, 2)),
        ):
            i = mark - 1
            assert (held[v][i], loaded[v][i]) == counts
            assert all(held[v][j] == loaded[v][j] for j in range(i))
            assert [loaded[u][i] - held[u][i] for u in out] == [
                int(u == v) for u in out
            ]
            assert set(row["graph"][str(v)][1]) & set(reader["CREW"]) == (
                {P, T} if v == PT else {W}
            )
    assert [g.get(v, 0) for v in (PT, WEST, EAST)] == [0, 0, 0]
    assert [half[v] for v in (PT, WEST, EAST)] == [1, -2, F(-5, 2)]
    return g, half


def regional():
    r = run_path(str(REGION / "read.py"))
    scans, tasks = load(REGION / "books.json.gz"), load(REGION / "tasks.json.gz")
    sites = scans["ring"] + scans["rim"]
    weights = []
    dark = r["paid_boundary"](tasks, "out/blank", sites, scans["roster"])
    assert dark == [[2] * 3] * 6
    for j, u in enumerate(scans["rim"]):
        key = f"out/{j + 6}"
        assert scans["cases"][key]["grants"] == [u]
        bids = r["paid_boundary"](tasks, key, sites, scans["roster"])
        savings = [
            [a - b for a, b in zip(c, e, strict=True)]
            for c, e in zip(dark, bids, strict=True)
        ]
        assert savings == [[int(k == j)] * 3 for k in range(6)]
        weights.append(r["differential"](savings))
    interior = r["exit_calibration"](
        load(PI / "charge/buried_target/books.json.gz"), weights, sites
    )
    regional_gain = dict(zip(sites, interior + weights, strict=True))
    assert [regional_gain[u] for u in (PT, WEST, EAST, N, Z)] == [
        1,
        1,
        -F(1, 3),
        F(1, 3),
        F(1, 3),
    ]
    signs = run_path(str(PI / "charge/read.py"))
    q, covered = signs["calibrate"](load(PI / "charge/books.json.gz"))
    assert {WEST, EAST, N, Z} <= set(covered) and PT not in covered
    assert [q.get(u, 0) for u in (WEST, EAST, N, Z)] == [2, 2, 2, 0]

    # On independently composed triples the registered work and regional
    # observables agree and the modulo-three reading cancels on both arms.
    def measured(site):
        return 3, 3 * regional_gain[site], (3 * q.get(site, 0)) % 3

    assert measured(N) == measured(Z) == (3, 1, 0)
    return regional_gain


def physical_contacts():
    # In the optical experiment the shared outlet accepts the registered CLOCK
    # payer, a third incoming door; never mistake that for a P or T transfer.
    optical = load(HERE.parent / "books.json.gz")
    for group in optical.values():
        for order in ("pn", "np"):
            row = group["panels"][order]
            contacts = [t for _, t in row["events"] if t[1] == PT]
            assert len(contacts) == 1
            u, v, a, b, d, c = contacts[0]
            assert (u, v) == (33363971, PT) and set(row["chart"][str(v)][1]) == {
                P,
                T,
                u,
            }
            assert row["chart"][str(u)][0][a % 8] == v
            assert row["chart"][str(v)][1][b % 8 - 3] == u and a // 8 == b // 8
            assert c == 1 and d > 0
            assert row["returns"] == {
                "optical": None,
                "probe": None,
                "dark": None,
                "joint": row["hit"],
            }
            assert row["hit"][:2] == [32676889, 32676876]
    # Two W jobs purchased in the same four-step inquiry, including both
    # signed sides of each ticket and the independently counted third receipt.
    reader = run_path(str(PORT / "read.py"))
    data = load(PORT / "books.json.gz")
    x = 33358336
    for k in (0, 1):
        graph = data["charts"][str(k)]
        for guide, closer in (("direct", 3), ("used", 2)):
            row = data["rows"][f"{k}/{guide}/plain/plus"]
            inquiries = [cut for cut in row["cuts"] if "inquiry" in cut]
            assert len(inquiries) == 1 and inquiries[0]["clock"] == [2, 1]
            probe = inquiries[0]["inquiry"]
            assert probe["closing"] == closer
            for j, v in ((0, WEST), (2, EAST)):
                status, b = probe["shots"][j]
                reader["bilateral"](b, graph)
                assert status == 0 and reader["payment"](b, graph)[:2] == (W, v)
            st, b = probe["shots"][-1]
            reader["bilateral"](b, graph)
            if closer == 3:
                assert st == 0 and reader["payment"](b, graph)[:2] == (W, x)
            else:
                assert st == 8 and not b


def main():
    g, half = clocks()
    reg = regional()
    physical_contacts()
    for name, weights in (
        ("Specified", g),
        ("Independent-outlet alternative", half),
        ("Regional work", reg),
    ):
        print(name, weights.get(PT, 0), weights.get(WEST, 0) + weights.get(EAST, 0))
    print("Same P stop: closure 46 shared, closures 430 and 161 W exits; both collars.")
    print(
        "Three N and three Z match in total work, signed regional work and ternary residue."
    )


if __name__ == "__main__":
    assert __debug__
    main()
