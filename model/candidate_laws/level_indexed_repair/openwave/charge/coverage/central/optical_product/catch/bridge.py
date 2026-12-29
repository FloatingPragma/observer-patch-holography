"""Compute the common integer using only L and T. Challenge it on other sources."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAR = run_path(str(HERE / "parity.py"))
load, local, replay, priced, L, T, X, B, K, J, N, D, ALL = (
    PAR[k]
    for k in (
        "load",
        "local",
        "replay",
        "priced",
        "L",
        "T",
        "X",
        "B",
        "K",
        "J",
        "N",
        "D",
        "ALL",
    )
)


def pair(row, held):
    n = 7 if held else 5
    left, *left_hits = local(row, L, X, K, n=n)
    top, *t = local(row, T, B, J, n=n)
    return left, top, tuple(zip(left_hits, t, strict=True))


def train(references, held):
    refs = {}
    for k in range(8 if held else 21):
        left_hits, t, pattern = pair(references["X" * k], held)
        assert pattern not in refs and (not held or t == 0)
        refs[pattern] = (k, left_hits, t)

    def read(row):
        left_hits, t, pattern = pair(row, held)
        k, ell, tau = refs[pattern]
        if held:
            assert t == 0
        return 3 * k + 8 * (left_hits - ell) - (t - tau)

    return read


def verify():
    data = load(HERE / "bridge.json.gz")
    previous, stops = PAR["verify"]()
    assert set(data) == {"held", "released", "stops"}
    assert (
        data["held"]["opening"]
        == data["released"]["opening"]
        == stops["direct"]["opening"]
    )
    assert data["held"]["records"].keys() == data["released"]["records"].keys()
    for held in (True, False):
        arm = data["held" if held else "released"]
        rows = arm["records"]
        assert len(rows) == 20
        refs = rows if held else previous
        measure = train(refs, held)
        for dose, row in rows.items():
            replay(arm["opening"], row, dose, held=held)
            assert measure(row) == 3 * dose.count("X") + dose.count("D")
            if not held and dose in previous:
                assert row == previous[dose]
        for dose, row in refs.items():
            assert measure(row) == 3 * dose.count("X") + dose.count("D")
        for a, b in [("", "B"), ("X", "DDD"), ("X", "XB")] if held else [("DDD", "XB")]:
            assert pair(rows[a], held) == pair(rows[b], held)

        def n(row):
            return len(bytes.fromhex(row["words"][str(N)]))

        assert n(rows["DDD"]) == n(rows["X" if held else "XB"]) + 1
        assert (pair(rows["X"], held) == pair(rows["DDD"], held)) == held
        for case, ctrl in (data["stops"] if held else stops).items():
            assert ctrl["opening"] == stops[case]["opening"]
            for dose, row in ctrl["records"].items():
                replay(ctrl["opening"], row, dose, held=held)
                if case != "unmatched":
                    equiv = dose[int(case == "matched") :]
                    assert measure(row) == 3 * len(equiv)
                    assert row == rows[equiv]
                else:
                    assert priced(ctrl["opening"], ALL)[D] != (1, 0)
        print(
            "B held" if held else "B working",
            "integer at X,D,B and three D:",
            *[measure(rows[key]) for key in ("X", "D", "B", "DDD")],
        )
    return data


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify()
