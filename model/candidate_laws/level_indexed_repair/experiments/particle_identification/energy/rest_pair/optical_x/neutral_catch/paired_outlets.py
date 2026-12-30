"""Check the two signed outlets in N's restored work purchase."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
WORK = run_path(str(HERE / "read.py"))
OPT = WORK["OPT"]
U, V, OTHER = 32674307, 32676871, 32674328
N, H, D, Z = (OPT[key] for key in ("N", "W", "D", "Z"))


def receipts():
    data = WORK["load"](HERE / "books.json.gz")
    old = WORK["load"](HERE.parent / "books.json.gz")
    assert set(data) == {
        f"{sense}/{source}" for sense in (-1, 1) for source in ("flight", "last")
    }
    for key, row in data.items():
        # Reconstruct the path to the catch, stocks, winning and losing bids,
        # and all bilateral payments of the subsequent work purchase.
        _, prices = WORK["check_panel"](key, row, old[key])
        roster = {int(u): ports for u, ports in row["roster"].items()}
        for arm in ("capture", "direct", "vacant", "sourceOff"):
            winning = row["atN"][arm][str(prices[arm] - 5)]
            reports = [
                [WORK["incoming"](roster, payee, stage) for stage in winning]
                for payee in (U, V)
            ]
            assert reports == [[[H], [], [], [], [OTHER]], [[], [], [], [], [H]]]


def calibration():
    rows = WORK["load"](OPT["HERE"] / "opened_x.json.gz")["settings"]
    dose = OPT["DOSE"]
    assert dose == 822 and set(OPT["peers"](H)) == {N, U, V}
    assert set(OPT["peers"](N)) == {D, Z, H}
    terminals = sorted(OPT["OUT"])
    nominal = dict.fromkeys(terminals, 0)
    for group, gain in zip(OPT["GROUPS"], (3, 3, -3, -4), strict=True):
        nominal.update(dict.fromkeys(group, gain))
    six = {OPT["T"]: 1, Z: 1, OPT["C"]: 0, D: -1, OPT["X"]: -3, OPT["M"]: -2}
    assert nominal[U] == nominal[V] == 0
    for case in ("blank", "flight", "last"):
        counts = {}
        for u in OPT["CORE"]:
            panel = rows[f"{case}/{u}"]
            assert panel["opening"] == panel["final"]
            counts[u], _ = OPT["batch"](panel, [u] * dose)
        for v in terminals:
            assert 3 * counts[N][v] == counts[D][v] + counts[Z][v] + counts[H][v]
            assert 3 * counts[H][v] == counts[N][v] + dose * (v in (U, V))
            assert 8 * counts[N][v] == 3 * (counts[D][v] + counts[Z][v]) + dose * (
                v in (U, V)
            )
        # Moving four units onto each of the two private H outlets changes
        # N by one; three times this change preserves all nominal residues.
        delta = {U: 4, V: 4, OPT["P"]: -1, OPT["B"]: -1, OPT["A"]: 1}
        values = {}
        for amount in (0, -3, 3):
            gains = {v: nominal[v] + amount * delta.get(v, 0) for v in terminals}
            readings = {
                u: Fraction(sum(gains[v] * c[v] for v in terminals), dose)
                for u, c in counts.items()
            }
            assert all(readings[u] == x for u, x in six.items())
            assert readings[N] == amount and readings[H] == 3 * amount
            assert gains[U] == gains[V] == 4 * amount
            if amount:
                assert max(map(abs, gains.values())) == 12
                assert all((v - nominal[u]) % 3 == 0 for u, v in gains.items())
                assert all((v - values[u]) % 3 == 0 for u, v in readings.items())
            else:
                values = readings


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    receipts()
    calibration()
    print(
        "Two H tickets verified in each paid job; 24 restored batches fix the eightfold sum."
    )
    print("The terminal gain bound 12 is sharp for both signs on the six standards.")
