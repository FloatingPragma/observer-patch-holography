"""Score the paid second incidence at C, the original page and its first reader."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[3] / "source_cone_geometry/free_release/recoil_target"
GEOM = run_path(
    str(HERE.parents[2] / "photon/charged_target/converted_pair/opened_x_read.py")
)
LEGACY = run_path(str(OLD / "read.py"))


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def ticket(t):
    u, v, w, r = t
    assert w & 7 == GEOM["peers"](u).index(v) and r & 7 == GEOM["SLOT"](u, v)
    assert w >> 3 == r >> 3
    return u, v, w >> 3


def as_local(cut, u):
    return [cut["books"][str(u)], cut["reports"][str(u)]["copies"]]


def verify_incidence(test, z, c):
    words = {k: bytearray.fromhex(v[0]) for k, v in test["before"].items()}
    for t in [test["incident"], test["returned"]]:
        if t is not None:
            u, v, _ = ticket(t)
            words[str(u)].append(t[2])
            words[str(v)].append(t[3])
    assert all(words[u].hex() == v[0] for u, v in test["after"].items())
    assert test["incident"][:2] == [z, c]
    if test["returned"] is not None:
        assert test["returned"][:2] == [c, z]


def verify():
    data, prior = load(HERE / "books.json.gz"), load(OLD / "books.json.gz")
    well = Counter()
    assert set(data) == set(prior) == {"3", "4"}
    for width, rows in data.items():
        survey = prior[width]
        j, a, b, c, d, f, z = survey["sites"]
        roster = survey["rosters"]
        for key, r in rows.items():
            sense, at_a, target = map(int, key.split("/"))
            e = d if target == a else f
            which = (at_a if target == a else 3 - at_a) - 1
            original = [target, 1]
            source = survey["rows"][key]
            before = source["before"]
            true, copy = r["struck"], r["copied"]
            assert true["cut"] == source["after"]
            assert all(x["sameMechanics"] for x in (true, copy))
            assert as_local(true["cut"], c) == as_local(copy["cut"], c)
            assert true["cut"]["reports"][str(c)]["credit"] == 1
            assert true["cut"]["reports"][str(c)]["copies"][which] == original
            assert true["prices"][str(c)] == copy["prices"][str(c)]
            assert true["prices"][str(c)][0] == 1
            assert true["Ctest"] == copy["Ctest"]
            assert true["Ctest"]["after"][str(c)] == as_local(
                source["end"]["catcher"], c
            )
            assert true["Ctest"]["after"][str(z)] == as_local(
                source["end"]["catcher"], z
            )
            assert r["old-door"]["cut"]["books"][str(c)] != true["cut"]["books"][str(c)]
            assert not r["old-door"]["sameMechanics"]
            # G's donor emits before any J strike on the alternative arm, using
            # the original site/credit page already present at preparation.
            e_true = LEGACY["events"](true["cut"], target, roster, before)
            e_copy = LEGACY["events"](copy["cut"], target, roster, before)
            assert e_true[0] == ("in", j, 4) and e_copy == [
                ("out", j, 8 | (1 << which))
            ]
            assert len(e_true) == 2 and e_true[-1] == ("out", j, e_copy[0][2] | 4)
            assert true["second"] == copy["second"]
            vac = r["vacant"]
            for arm in (true["second"], vac):
                verify_incidence(arm, z, c)
            assert (
                vac["incident"] == true["second"]["incident"]
                and vac["returned"] is None
            )
            assert true["second"]["returned"] is not None
            assert true["second"]["before"][str(c)] == as_local(true["cut"], c)
            assert true["second"]["after"][str(z)][1][which] == original
            for mode, arm in (("struck", true), ("copied", copy)):
                gt = arm["Gtest"]
                assert ticket(gt["ticket"]) == (
                    target,
                    e,
                    (8 | (1 << which)) | (4 if mode == "struck" else 0),
                )
                cut = arm["cut"]
                assert cut["reports"][str(e)]["copies"][which] is None
                expected = (
                    [e, cut["reports"][str(e)]["credit"] + 1]
                    if mode == "copied"
                    else original
                )
                assert gt["after"][str(e)][1][which] == expected
                assert (
                    gt["after"][str(e)][0]
                    == cut["books"][str(e)] + bytes([gt["ticket"][3]]).hex()
                )
                outputs = gt["outputs"]
                assert outputs["closed"] is None and outputs["open"] is not None
                assert ticket(outputs["open"]) == (
                    e,
                    32676891 if target == a else 32670725,
                    (8 | (1 << which)) | (4 if mode == "struck" else 0),
                )
                assert outputs["conditional"] == (
                    outputs["open"] if mode == "copied" else None
                )
            well["equal echoes"] += 1
            well["vacant stops"] += 1
            well["new listener decision"] += 1
        assert len(rows) == 8
    assert well == dict.fromkeys(well, 16)
    print(
        "16 matched C echoes, 16 vacant stops; 16 independent page-gated responses at the target's downstream listener."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
