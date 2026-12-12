"""Independent cut sums and vacancy controls. Run as a script to check My Passport."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import file_digest
from itertools import combinations, product
import json
from pathlib import Path
from struct import Struct

HERE = Path(__file__).resolve().parent
RUN = "level202-r7904"
RELEASE = "20261203-electric-seams-v1"
PIN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
DATA = json.loads((HERE / "route.json").read_text())
ARGS = (
    "park_at_source",
    "first_gate_ordinary",
    "both_withheld",
    "park_at_first_receiver",
    "second_gate_ordinary",
    "two_exchanges",
)


def test_discriminator():
    # A double and a lower carry the same charge. The blank sees contrast
    # two only for the double. This calculation uses no Collider code.
    assert DATA["support"] == {"repair": 49 - 2 + 2 * 4, "exchange": 49, "withhold": 49}
    for i, (load, charge) in enumerate(
        zip([0, 1, 1, 1, 1, 1, 2], [0, 1, 1, 1, 0, -3, -3])
    ):
        assert DATA["calibration"][i] == dict(
            stock=i, bypass=-charge, guarded=None if load == 2 else -charge
        )


def test_continuity():
    assert len(DATA["settings"]) == 24
    for start, lower, arm in product([0, 6], [0, 1], ARGS):
        row = DATA["settings"][f"{start}/{lower}/{arm}"]
        # Find the charge entering each suffix of A,B,C by conservation.
        pos = int(arm in ARGS[3:]) + int(arm == "two_exchanges")
        result = [3 * lower * int(pos == j) for j in (1, 2)]
        flux = [sum(result), result[1]]
        assert row["receivers"] == result and row["tagCount"] == lower * int(pos > 0)
        assert row["after"] == flux and row["before"] == [0, 0]
        assert row["birthThirds"] == 3 * (int(start == 6) - lower)
        assert row["work36"] == 9 * lower * pos and row["restEnergy"] is None


def test_two_ways_to_double():
    selected = DATA["selected"]
    assert (DATA["release"], DATA["run"], DATA["manifest"]) == (RELEASE, RUN, PIN)
    assert len({r for s in selected for r in s["rows"]}) == 84
    assert len(selected) * 4 * 2 * len(ARGS) == DATA["replays"] == 672
    assert Counter((x["sharpThirds"], x["birthThirds"]) for x in selected) == {
        (-3, 0): 2,
        (-3, -3): 3,
        (0, 3): 4,
        (0, 0): 5,
    }
    assert all(
        x["firstOut"] == x["replayFarProbe"] == -x["sharpThirds"] for x in selected
    )
    pairs = list(combinations(sorted(x["id"] for x in selected if x["sharpThirds"]), 2))
    assert len(pairs) == len(DATA["pairs"]) == 10
    ctl = DATA["leadControls"]
    one, two, rev = [ctl[k] for k in ("one", "two", "reversed")]
    assert one["work36"] == -ctl["openingMinusThree"]["work36"] == 9
    assert ctl["openingMinusThree"]["receivers"] == one["receivers"] == [3, 0]
    assert two["receivers"] == [0, 3] and rev["receivers"] == [3, 3]
    assert two["after"] == rev["after"] == [3, 3]
    for ids, row in zip(pairs, DATA["pairs"], strict=True):
        assert tuple(row["ids"]) == ids and row["readings"] == [3, 0, 3, 0]
        assert row["tagCount"] == 2
        assert row["jointWork36"] == two["work36"] == rev["work36"] == 2 * one["work36"]


def audit(archive, collider):
    folder = archive / RUN
    path = folder / "manifest.json"

    def check_hash(file, expected):
        with file.open("rb") as stream:
            if file_digest(stream, "sha256").hexdigest() != expected:
                raise ValueError(f"Digest mismatch for {file}")

    check_hash(path, PIN)
    manifest = json.loads(path.read_text())
    assert manifest["run"] == RUN and manifest["release"] == RELEASE
    source = collider / "docs/LSS/data/excitations/level202-r7904-weak-two-hop.json"
    check_hash(source, DATA["files"]["data/excitations/" + source.name])
    inputs = json.loads(source.read_text())
    assert inputs["native_manifest_sha256"] == PIN
    formats = {
        "rows.u8": "48B",
        "electric.i8": "8b",
        "neighbors.u32": "<3I",
        "reverse.u8": "3B",
        "ports.u8": "3B",
        "keys.u64": "<Q",
        "core-mask.u8": "B",
    }
    rows = {i: {} for group in DATA["selected"] for i in group["rows"]}
    for key, fmt in formats.items():
        raw = folder / "material" / key
        h = manifest["files"][f"{RUN}/material/{key}"]["sha256"]
        assert inputs["native_input_sha256"][key] == h
        check_hash(raw, h)
        record = Struct(fmt)
        with raw.open("rb") as f:
            for i in sorted(rows):
                f.seek(i * record.size)
                rows[i][key] = record.unpack(f.read(record.size))
    for group, specimen in zip(DATA["selected"], inputs["sources"], strict=True):
        assert group["id"] == specimen["component_id"]
        for index, offset in zip(group["rows"], group["offsets"], strict=True):
            assert rows[index]["keys.u64"] == (offset,)
            assert (
                rows[index]["core-mask.u8"] == (1,) and rows[index]["rows.u8"][47] == 1
            )
        a, h, b, c, u, v = group["rows"]
        for name, (i, j) in zip(
            (
                "archived_booked_gate",
                "commissioned_second_gate",
                "commissioned_first_probe",
                "commissioned_second_probe",
            ),
            ((a, b), (b, c), (b, u), (c, v)),
            strict=True,
        ):
            gate = specimen[name]
            for first, second, left, right in (
                ("first", "second", i, j),
                ("second", "first", j, i),
            ):
                s = gate[first + "_slot"]
                assert (
                    gate[first + "_row"] == left
                    and rows[left]["neighbors.u32"][s] == right
                )
                assert rows[left]["reverse.u8"][s] == gate[second + "_slot"]
                assert rows[left]["ports.u8"][s] == gate[first + "_port"]
                assert rows[left]["rows.u8"][4 + s] >> 4 == 0
        sa, sh = rows[a]["rows.u8"][3], rows[h]["rows.u8"][3]
        assert rows[a]["neighbors.u32"][sa] == h and rows[h]["neighbors.u32"][sh] == a
        assert rows[a]["rows.u8"][4 + sa] >> 4 == rows[h]["rows.u8"][4 + sh] >> 4 == 1
        assert rows[b]["rows.u8"][1] == rows[c]["rows.u8"][1] == 0
        ea, eh, eb = (rows[i]["electric.i8"] for i in (a, h, b))
        assert ea[sa] == -eh[sh] == group["birthThirds"] == ea[6] - ea[5]
        assert ea[6] == group["sharpThirds"] and ea[6] + eh[6] == -3
        assert ea[7] == specimen["archived_booked_gate"]["first_slot"]
        assert eb[7] == specimen["archived_booked_gate"]["second_slot"]
        assert ea[3] == -eb[3] == group["firstOut"] == eb[6] - ea[6]
        assert ea[4] == eb[4] == ea[ea[7]] == eb[eb[7]] == 0
    print(
        "Checked seven file digests, 84 native rows, 14 birth and idle records, and all probe routes."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser()
    parser.add_argument("collider", type=Path)
    parser.add_argument(
        "--archive",
        type=Path,
        default=Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
        / RELEASE
        / "observations",
    )
    args = parser.parse_args()
    test_discriminator()
    test_continuity()
    test_two_ways_to_double()
    audit(args.archive, args.collider)
