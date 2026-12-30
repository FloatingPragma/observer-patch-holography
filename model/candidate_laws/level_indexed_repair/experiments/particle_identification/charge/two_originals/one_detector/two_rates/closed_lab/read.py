"""Verify the native boundary, its two old acquisitions and the two writer classes."""

from copy import deepcopy
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAB = (0, 11, 14, 18)
DONORS = (6, 4, 12, 34)
FIELDS = {
    "near",
    "priority",
    "stock",
    "hand",
    "sent",
    "credit",
    "debit",
    "mask",
    "page",
    "known",
    "offer",
    "ack",
    "first",
    "direct",
    "tape",
    "front",
    "opening",
    "funding",
}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def erase_writer(value):
    """Rename only page payloads, keeping copy equality and every clock mark."""
    out = deepcopy(value)
    for stage in ("cut", "direct", "stress"):
        state = out[stage]
        state["page"] = [[int(bool(p)) for p in pages] for pages in state["page"]]
        state["offer"] = [int(bool(p)) for p in state["offer"]]
    for entry in out["witnesses"]:
        entry["writer"] = ["source", 0]
    for journal in out["directBooks"]:
        for entry in journal:
            for ack in entry.get("acknowledged", []):
                ack["writer"] = ["source", 0]
    return out


def check():
    data = load(HERE / "cuts.json.gz")
    panels = {
        (p["reverse"], p["uniform"], p["donor"]): p
        for p in load(HERE.parent / "books.json.gz")
    }
    prior = {
        (p["reverse"], p["uniform"]): p
        for p in load(HERE.parents[1] / "books.json.gz")
        if p["guide"] is None and not p["late"]
    }
    assert len(panels) == 16 and len(prior) == 4
    assert {(s["reverse"], s["uniform"]) for s in data} == set(prior) and len(data) == 4
    for group in data:
        rev, uniform, rows = group["reverse"], group["uniform"], group["rows"]
        assert set(rows) == set(map(str, DONORS))
        for donor in DONORS:
            row = rows[str(donor)]
            origin = panels[rev, uniform, donor]
            checked = prior[rev, uniform]["trials"][str(donor)]
            cut = row["cut"]
            assert all(set(row[k]) == FIELDS for k in ("cut", "direct", "stress"))
            assert cut["near"] == [origin["chart"][u] for u in LAB]
            assert cut["priority"] == [origin["priority"][u] for u in LAB]
            assert origin["chart"][5][origin["cut"]["hand"][5]] == 0
            assert all(str(u) not in origin["book"] for u in LAB)
            assert (
                cut["stock"] == [1, 0, 0, 0]
                and [origin["cut"]["stock"][u] for u in LAB] == [0] * 4
            )
            assert cut["hand"] == [origin["cut"]["hand"][u] for u in LAB]
            assert cut["mask"] == [7, 7, 7 * int(uniform), 7 * int(uniform)]
            assert cut["mask"] == [origin["cut"]["mask"][u] for u in LAB]
            assert cut["funding"] == [] and cut["sent"] == [[0, 0, 0]] * 4
            assert cut["credit"] == [1, 0, 0, 0] and cut["debit"] == [0] * 4
            incoming = 3 + origin["priority"][0].index(5) + 8 * origin["cut"]["mask"][5]
            assert cut["tape"] == [bytes([incoming]).hex(), "", "", ""]
            assert cut["known"] == [[1, 0], [0, 0], [0, 0], [0, 0]] and cut[
                "front"
            ] == [[0], []]
            assert cut["first"] == [0] * 4 and cut["direct"] == [0] * 6
            assert cut["offer"] == cut["ack"] == [0] * 10
            writer = 9 if donor in (6, 4) else 23
            assert origin["book"]["5"]["page"] == (None if uniform else [writer, 1])
            label = (1 << 32) + writer + 1 if not uniform else 0
            assert cut["page"] == [[label] + [0] * 9] + [[0] * 10] * 3
            assert row["witnesses"] == checked["witnesses"]
            assert len(row["witnesses"]) == int(not uniform)
            assert row["direct"]["credit"] == [2, 1, 0, 0]
            assert row["directBooks"][:2] == [
                checked["returned"][str(u)]["journal"] for u in LAB[:2]
            ]
            if not uniform:
                assert row["witnesses"][0] == dict(
                    sources=[0, 1],
                    writer=[str(writer // 2), 1],
                    writerCredit=1,
                    AdaAcknowledgementCredit=2,
                )
            stress = row["stress"]
            assert stress["credit"] == [206, 273, 204, 204] and stress["debit"] == [
                613,
                613,
                102,
                102,
            ]
            assert stress["direct"] == [206, 272, 205, 272, 199, 263]
            assert all(p in (0, label) for page in stress["page"] for p in page)
            assert all(
                len(bytes.fromhex(t)) == c + d
                for t, c, d in zip(
                    stress["tape"], stress["credit"], stress["debit"], strict=True
                )
            )
            assert [len(f) for f in stress["front"]] == stress["credit"][:2]
        assert rows["6"] == rows["4"] and rows["12"] == rows["34"]
        assert (rows["6"] == rows["12"]) == uniform
        assert erase_writer(rows["6"]) == erase_writer(rows["12"])
    print(
        "16 actual cuts, refreshed reciprocal confirmations and all four local books checked."
    )
    print(
        "Prejoined: one class. Marked: two writer classes; identical up to the original’s name."
    )
    print(
        "Ada 206, Bea 273; direct snapshot at credit 200 and repeated external exports agree."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
