"""Check the complete late notebook and compare it with the source notebooks."""

import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
Q = runpy.run_path(str(HERE.parent / "read.py"))
A, B, WRITER, PASSAGE, PAYER, LISTENER = 1679, 1689, 1666, 1671, 1281, 7296
VARIANTS = ("near", "mixer", "primed")


def archive(path):
    data = json.loads(gzip.decompress(path.read_bytes()))
    return data["cases"], {int(site): d for site, d in data["doors"].items()}


def analyze(row, doors, marks):
    science, query = row["science"], row["query"]
    local, drains, _ = Q["decode"](science, doors, 653)
    assert LISTENER not in local and len(drains) == 2
    offered, spent, _ = Q["decode"](query, doors, 653)
    assert not spent and len(offered[PAYER]) == 3
    assert {t[1] for t in offered[PAYER] if not t[0]} == set(doors[PAYER])
    assert len(offered[LISTENER]) == 1 and offered[LISTENER][0][:2] == (True, PAYER)
    whole = {
        u: science.get(u, "") + query.get(u, "") for u in science.keys() | query.keys()
    }
    history, _, _ = Q["decode"](whole, doors, 653)
    pages, masks = Q["reconstruct"](history, marks)
    listener = pages[LISTENER]
    all_pages = sorted(
        [Q["PAIR_MASKS"].index(p), *path[0]] for p, path in listener.items()
    )
    assert all_pages == row["originals"] and marks.get(LISTENER, 0) == 0
    return {
        "report": (query[str(LISTENER)], masks[LISTENER], all_pages),
        "path": listener.get(3),
        "firstSourceEntries": tuple(local[u][0] for u in (A, B)),
        "drains": drains,
    }


def check():
    originals, source_doors = archive(HERE.parent / "books.json.gz")
    subs, doors = archive(HERE / "books.json.gz")
    assert len(subs) == 12
    for u in source_doors.keys() & doors.keys():
        assert source_doors[u] == doors[u]
    for date, (variant, timing) in enumerate(zip(VARIANTS, Q["THREE"]), 1):
        original = originals["held/2/distinct/" + timing]
        row = subs[variant + "/live"]
        real = analyze(original, source_doors, Q["MASKS"]["distinct"])
        marks = {int(u): m for u, m in row["initialMarks"].items()}
        assert marks == {
            WRITER: 1,
            (1285 if variant == "near" else 1676): 2,
            PASSAGE: 4,
        }
        substitute = analyze(row, doors, marks)
        assert real["report"] == substitute["report"] == ("3b", 7, [[0, WRITER, date]])
        assert (
            real["path"]
            == substitute["path"]
            == ((WRITER, date), (PASSAGE, 1), (1664, 1), (PAYER, 1), (LISTENER, 1))
        )
        assert real["firstSourceEntries"] == (
            (False, 1676, 1, 0, 1),
            (False, 1676, 2, 0, 1),
        )
        assert substitute["firstSourceEntries"] == (
            (True, 1676, 7, 1, 1),
            (True, WRITER, 3 if date == 1 else 1, 1, 1),
        )
        for result, first_mask in (
            (real, 3 if date < 3 else 2),
            (substitute, 3 if date == 1 else 1),
        ):
            assert {e["gate"]: (e["credit"], e["tag"]) for e in result["drains"]} == {
                1311: (1, first_mask),
                1301: (3, 7),
            }
        assert (real["drains"] == substitute["drains"]) == (date == 1)
        for flag, report in {
            "live": ("3b", 7, [[0, WRITER, date]]),
            "no-first": ("33", 6, [[4, LISTENER, 1]]),
            "no-second": ("2b", 5, [[1, LISTENER, 1]]),
            "no-passage": ("1b", 3, [[0, LISTENER, 1]]),
        }.items():
            arm = subs[variant + "/" + flag]
            flags = {int(k): v for k, v in arm["initialMarks"].items()}
            assert analyze(arm, doors, flags)["report"] == report
            for stage in ("science", "query"):
                assert {
                    k: [x % 8 for x in bytes.fromhex(t)] for k, t in arm[stage].items()
                } == {
                    k: [x % 8 for x in bytes.fromhex(t)] for k, t in row[stage].items()
                }
            if variant != "primed":
                assert not arm["primer"]
                continue
            pre = arm["primer"]
            primer, exits, _ = Q["decode"](pre, doors, 653)
            assert not exits and set(primer) == {1285, 1286, 1308, WRITER}
            assert {(x[1], x[2]) for x in primer[1285] if not x[0]} == {
                (u, 0) for u in (1286, 1308, WRITER)
            }
            other = subs["mixer/" + flag]["science"]
            assert arm["science"] == {
                u: pre.get(u, "") + other.get(u, "") for u in pre.keys() | other.keys()
            }
    return {
        "label": "Compare a source’s first entry",
        "substrate": "Switch off the funding and marks at both original sources. Fund 1285 and 1666 together. Move a local mark or deliver one unmarked payment to the writer before launch.",
        "observer": "7296 receives every original date and page again. Observer 1679 distinguishes the families with the direction of its first ticket.",
        "clock": "The listener receives on credit 1. The real source first pays on credit 0. In all three replacements it first receives on credit 1.",
        "reading": "The late copy plus one source notebook identifies all six preparations in this comparison. With one starting resident, an ordinary payment before any receipt independently witnesses external funding there.",
        "values": [
            {"label": "Matching writer credits", "value": "1, 2, 3"},
            {"label": "First word at 1679, original / replacement", "value": "09 / 3d"},
            {"label": "First word at 7296 in all six cases", "value": "3b"},
        ],
        "evidence": "substitute/README.md",
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-card", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions.")
    card = check()
    dest = HERE / "card.json"
    if args.write_card:
        dest.write_text(json.dumps(card, ensure_ascii=False, indent=2) + "\n")
    assert card == json.loads(dest.read_text())
    print(
        "All three listener doubles, all six source witnesses, and nine deletion controls verified."
    )
