"""Repeat the witness pairs on opposite-lane registrations."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PULSES = HERE
RADAR = PULSES.parents[3] / "radar"
OUT = HERE / "arrival_marks.json.gz"


def acquire():
    lab = run_path(str(RADAR / "dispatch_acquire.py"))
    rows = {}
    four = {
        s: ((46, 14, 1), *((None, int(v), 1) for v in s.split("-")))
        for s in ("0-29-31-46", "0-29-46-50")
    }
    for name, extra in (
        ("A", ["move-12-44", "move-5-44", "move-71-12", "cross-71-29"]),
        ("B", ["move-71-12", "cross-71-14"]),
    ):
        menu = {} if name == "A" else dict(four)
        for tag in extra:
            move, u, v = tag.split("-")
            menu[tag] = lab["BASE"] + ((int(u), int(v), 1),)
        lab["take"](
            rows,
            name,
            lab["SET"]["SOURCE"][name],
            menu,
            None,
            ((100, 131), (12, 131), (106, 131), (174, 131), (264, 131)),
        )
        print("Acquired", name, flush=True)
    rows.update(extra_pair(lab))
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    print(sha256(raw).hexdigest(), len(raw))
    assert sha256(raw).hexdigest() == DIGEST
    assert raw == decompress(OUT.read_bytes())


def extra_pair(lab):
    plans = {
        f"further7-{u}": (
            (46, 14, 1),
            *((None, t, 7) for t in lab["BUYERS"]),
            (None, u, 1),
            (None, 135, 2),
        )
        for u in (12, 44, 27, 31)
    }
    for row in lab["SET"]["NATIVE"]["SOURCE"].values():
        assert row["collar"]["grants"].setdefault("135", 0) == 0
    records = {}
    lab["take"](
        records,
        "B",
        lab["SET"]["SOURCE"]["B"],
        plans,
        None,
        ((100, 131), (12, 131), (106, 131)),
    )
    return records


DIGEST = "59e726f08a536ad56eb984142531617e20935490e21755d774e344aeb0012f71"


def check():
    local = run_path(str(HERE / "arrival.py"))
    D, R = local["D"], local["R"]
    rows = D["archive"]("dispatch", D["DIGESTS"]["dispatch"][0])
    watches = D["archive"]("watches", D["DIGESTS"]["watches"][0])
    four = R["D"]["F"]["archive"](R["D"]["HERE"], *R["D"]["REG"][4])
    raw = decompress(OUT.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    native = json.loads(raw)
    N = D["N"]
    source = json.loads(decompress((N["R"]["LOOPS"] / "source.json.gz").read_bytes()))
    reports = {}
    for a, b, i in local["WITNESSES"]:
        for group, key in (a, b):
            if group == "4":
                original = dict(four[key])
                original.pop("front")
            else:
                original = (rows if group == "dispatch" else watches)[key]["panel"]
            fresh = native[key]
            assert fresh["panel"] == original
            _, r = N["F"]["disclosed"]("plain/" + key, dict(original, words={}), source)
            ports = {int(u): v for u, v in r["roster"].items()}
            words = {
                int(u): N["S"]["answer"](int(u), bytes.fromhex(v), ports)
                for u, v in original["words"].items()
            }
            predicted = local["receipt_marks"](words, r)
            ns = local["P"]["lengths"](words, r)[0]
            reports[group, key] = (*local["prior"](words, r, key, i), ns)
            expected = {
                12: 153 if key[0] == "B" else 152,
                106: 25,
                100: 39,
                174: 12,
                264: 4,
            }
            assert set(map(int, fresh["marks"])) == set(expected)
            for u, base in expected.items():
                actual = fresh["marks"][str(u)]["131"]
                j = local["SOURCES"].index(u)
                assert [max(0, m - base) for m in actual] == [
                    row[j] for row in predicted
                ]
    local["check_witnesses"](reports)
    for case, mark, second, interval in zip(
        local["WITNESSES"][0][:2], (54, 55), (16, 17), (166, 186), strict=True
    ):
        raw = native[case[1]]["marks"]["100"]["131"]
        assert raw[:9] == [42, 45, 50, 50, 50, 51, mark, mark, mark]
        ns = reports[case][-1]
        assert ns[:3] == [10, second, 22]
        assert 46 + 20 * (ns[1] - ns[0]) == interval
        word = reports[case][0]
        assert len(reports[case][1]) == 32
        assert sum(f for f, v in word[-15:]) == 9
        assert sum(f for f, v in word[-15:-8]) == 5
        assert word[-9] == word[-1] == (1, 170)
    first, second, _ = local["WITNESSES"][0]
    a, b = (
        bytes.fromhex(native[key]["panel"]["words"]["131"])
        for _, key in (first, second)
    )
    assert a[:22] == b[:22]
    assert [
        (k + 1, 23 + sum(v >= 3 for v in a[: k + 1]))
        for k, t in enumerate(a[:22])
        if t == 5
    ] == [(7, 28), (15, 32), (22, 35)]
    assert len(native) == 12
    further = D["archive"]("further", run_path(str(HERE / "further.py"))["FURTHER"])
    left, right = [native[f"B/further7-{u}"]["marks"]["100"]["131"] for u in (27, 31)]
    assert left[:83] == right[:83] and (left[83], right[83]) == (160, 161)
    pair = []
    for u in (12, 44, 27, 31):
        key = f"further7-{u}"
        key = "B/" + key
        panel = native[key]["panel"]
        assert panel == further[key]["panel"]
        _, r = N["F"]["disclosed"]("plain/" + key, dict(panel, words={}), source)
        ports = {int(x): v for x, v in r["roster"].items()}
        w = {
            int(x): N["S"]["answer"](int(x), bytes.fromhex(v), ports)
            for x, v in panel["words"].items()
        }
        ns = local["P"]["lengths"](w, r)[0]
        record = local["project"](w, r, ns)
        for j, h in enumerate((100, 12, 106)):
            actual = native[key]["marks"][str(h)]["131"]
            start = r["start"][str(h)][0]
            assert [max(0, t - start) for t in actual] == [z[j] for z in record[1]]
        if u in (27, 31):
            continue
        z = list(local["pulse_rows"]([("further", key, *record)]))[15]
        assert len(z[2]) + 23 == 79
        pair.append(z)
    a, b = pair
    assert (a[0], b[0]) == (110, 112)
    assert local["sparse"](a) == local["sparse"](b)
    x, y = local["native"](a)[1], local["native"](b)[1]
    assert [
        (j, k, p, q)
        for k, (s, t) in enumerate(zip(x[::-1], y[::-1], strict=True))
        for j, (p, q) in enumerate(zip(s, t, strict=True))
        if p != q
    ] == [(0, 2, 78, 79)]
    print(
        "Eight initial purchases with five registrations each. Four further purchases with three each."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. --acquire runs the native purchases.")
    if sys.argv[1:]:
        acquire()
    check()
