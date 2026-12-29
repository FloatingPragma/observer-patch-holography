"""Check charge standards, alternative emission sites and the calibrated phase bound."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "phase_read.py"))
DRIVE, PATH, K, P, Y, Z, peak, load = (
    R[k] for k in ("DRIVE", "PATH", "K", "P", "Y", "Z", "peak", "load")
)


def quarter_test(db):
    q = DRIVE["Q"]
    assert db["standards"][f"{Y}/55"] == db["standards"][f"{Z}/1"]
    assert (55 * q[Y]) % 3 != q[Z] % 3
    quarter = [k for k in range(144) if 2 * k % 144 == 36 and 110 * k % 144 == 108]
    assert quarter == [18, 90]
    for k in quarter:
        for shift in (2, 110):
            assert 4 * k * shift % 144 == 0 and 6 * k * shift % 144 == 72
        assert {6 * k % 144, 6 * k * 55 % 144} == {36, 108}

    # Even a separately chosen character at the smaller exposure has this error.
    def distance(n):
        return abs((n + 72) % 144 - 72)

    for dose, error in ((1, 4), (2, 9)):
        assert (
            min(
                max(distance(k * dose - 9), distance(55 * k * dose + 9))
                for k in range(144)
            )
            == error
        )


def verify(db):
    controls = load(HERE / "phase_controls.json.gz")
    run_path(str(HERE / "cross_phase.py"))["verify"](controls["crossed"])
    quarter_test(db)
    guide = DRIVE["GUIDE"]
    decode = DRIVE["R"]["BASE"]["decode_prefix"]
    settings = controls["origins"]
    for turn, expected_count in ((1, 5160), (-1, 5162)):
        key = f"{turn}/flight"
        path = decode(db["flights"][key], 1940)
        pair = (f"{Z}/2", "final")
        zero = peak(db["baselines"][key])
        final = db["trials"][f"{key}/3/5"]["final"]["books"]
        for case, expected in (
            ("flight", (112, 112)),
            ("last", (112, 133)),
            ("blank", (111, 112)),
        ):
            cuts = db["trials"][f"{turn}/{case}/3/5"]
            assert (
                tuple((zero - peak(cuts[c]["receiver"])) % 144 for c in pair)
                == expected
            )

        # All three pump programmes. A skipped prefix can change a ready door,
        # but the drive and phase probe never issue from any skipped worker.
        touched = set(PATH) | {K, P}
        for a, n in ((3, 0), (0, 5), (3, 5)):
            books = db["trials"][f"{key}/{a}/{n}"]["final"]["books"]
            touched.update(
                int(u)
                for u, raw in books.items()
                if any(w < 3 for w in bytes.fromhex(raw))
            )
        first = next(i for i, u in enumerate(path) if u in touched)
        assert path[first] == guide[-5] and first + 1 == expected_count
        assert len(set(path[: first + 1])) == expected_count
        assert set(path[:first]).isdisjoint(path[first:])
        assert set(path[: first + 1]).isdisjoint(DRIVE["Q"])
        assert len(guide[: guide.index(path[first]) + 1]) == 5144
        for u in (guide[0], *guide[-6:]):
            raw, books, cuts = settings[f"{turn}/{u}"]
            assert decode(raw, u) == path[path.index(u) :]
            assert (books == final) == (path.index(u) <= first)
            observed = tuple((zero - peak(cuts[c])) % 144 for c in ("second", "final"))
            expected_end = 133 if u in (guide[-4], guide[-1]) else 112
            assert observed == (112, expected_end)
    assert len(settings) == 14
    print(
        "Charge crossovers and harmonics verified. Equal optical responses at 5160 and 5162 possible origins."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(load(HERE / "phase.json.gz"))
