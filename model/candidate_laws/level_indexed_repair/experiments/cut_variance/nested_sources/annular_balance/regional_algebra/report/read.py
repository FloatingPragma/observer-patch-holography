"""Read the donor indication from each end of the same paid door."""

from argparse import ArgumentParser
from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
HOMES = (0, 3)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def trace(home, peer, start, raw, topo):
    directions = set()
    shared = []
    ordinal = start["ordinalCounts"].copy()
    credit = start["credit"]
    for page, w in enumerate(bytes.fromhex(raw), start["page"] + 1):
        op = w & 7
        assert op < 6
        ordinal[op] += 1
        if op < 3:
            payer, payee, port = home, topo[str(home)]["near"][op], op
        else:
            credit += 1
            payer, payee = topo[str(home)]["priority"][op - 3], home
            port = topo[str(payer)]["near"].index(payee)
        if {payer, payee} == {home, peer}:
            directions.add(payer)
            shared.append(
                {
                    "ticket": [payer, port, ordinal[op], w >> 3],
                    "page": page,
                    "credit": credit,
                }
            )
    label = next(iter(directions)) if len(directions) == 1 else None
    return label, shared


def check(ann):
    topo = load(ann.parents[1] / "books-202-1500.json.gz")["sites"]
    archive = load(HERE / "books.json.gz")
    reports = {}
    counts = Counter()
    baseline_summary = {}
    for seed, arms in archive.items():
        assert set(arms) == {f"{m}/{d}" for m in range(8) for d in HOMES} | {
            "blank",
            "6/5",
        }
        baseline = {}
        for name, arm in arms.items():
            funded = None if name == "blank" else int(name.split("/")[1])
            reports[f"{seed}/{name}"] = {}
            # Verify the local decision separately from the new door decoding.
            evidence = {}
            for h in HOMES:
                moves = [
                    1 if w & 7 < 3 else -1 for w in bytes.fromhex(arm["prior"][str(h)])
                ]
                excess = 0
                evidence[h] = None
                for i, x in enumerate(moves, 1):
                    excess += x
                    if excess > 0 and evidence[h] is None:
                        evidence[h] = i
                assert evidence[h] == (1 if funded == h else None)
            if funded in HOMES:
                at = {}
                for h in HOMES:
                    start = arm["starts"][str(h)]
                    raw = arm["prior"][str(h)]
                    op = Counter(w & 7 for w in bytes.fromhex(raw))
                    before = dict(
                        page=start["page"] - op.total(),
                        credit=start["credit"] - sum(op[k] for k in (3, 4, 5)),
                        ordinalCounts=[
                            x - op[k] for k, x in enumerate(start["ordinalCounts"])
                        ],
                    )
                    _, matched = trace(h, 3 - h, before, raw, topo)
                    at[h] = tuple(tuple(item["ticket"]) for item in matched)
                assert at[0] == at[3]
                # The baseline comparison uses only the direction and payload sequence.
                baseline[name] = tuple((sender, mask) for sender, _, _, mask in at[0])
            for mode, data in arm["tests"].items():
                results = {}
                expected_active = (
                    set(HOMES)
                    if mode == "unconditional"
                    else (
                        {funded} if mode == "conditional" and funded in HOMES else set()
                    )
                )
                sends = Counter()
                for rawhome, words in data["words"].items():
                    h = int(rawhome)
                    for w in bytes.fromhex(words):
                        op = w & 7
                        if op < 3:
                            sends[h, topo[rawhome]["near"][op], w >> 3] += 1
                        else:
                            sender = topo[rawhome]["priority"][op - 3]
                            sends[sender, h, w >> 3] -= 1
                assert not any(sends.values())
                for h in HOMES:
                    hwords = data["words"].get(str(h), "")
                    out = [w & 7 for w in bytes.fromhex(hwords) if w & 7 < 3]
                    assert sorted(out) == (
                        list(range(3)) if h in expected_active else []
                    )
                    # For a reporter starting with its grant, each unused credit remains local.
                    balance = 3 + len(bytes.fromhex(hwords)) - 2 * len(out)
                    assert balance == data["surplus"][str(h)]
                    label, tickets = trace(
                        h, 3 - h, arm["starts"][str(h)], hwords, topo
                    )
                    results[h] = (label, tickets)
                assert all(
                    h in {str(v) for v in HOMES}
                    or all((w & 7) >= 3 for w in bytes.fromhex(raw))
                    for h, raw in data["words"].items()
                )
                assert [r["ticket"] for r in results[0][1]] == [
                    r["ticket"] for r in results[3][1]
                ]
                assert len(results[0][1]) == len(expected_active)
                obs = results[0][0]
                assert (
                    obs
                    == results[3][0]
                    == (funded if mode == "conditional" and funded in HOMES else None)
                )
                counts[mode, "unique" if obs is not None else "noUnique"] += 1
                reports[f"{seed}/{name}"][mode] = {
                    "donorReadByBoth": obs,
                    "at0": results[0][1],
                    "at3": results[3][1],
                }
        empty = sum(not v for v in baseline.values())
        answers = [{baseline[f"{m}/{d}"] for m in range(8)} for d in HOMES]
        shared = len(answers[0] & answers[1])
        assert (empty, shared) == {
            "1500": (1, 0),
            "1502": (16, 1),
            "1507": (6, 0),
            "1508": (0, 0),
        }[seed]
        baseline_summary[seed] = {
            "emptyOf16": empty,
            "signaturesCompatibleWithEitherDonor": shared,
        }
    assert counts == {
        ("conditional", "unique"): 64,
        ("conditional", "noUnique"): 8,
        ("disabled", "noUnique"): 72,
        ("unconditional", "noUnique"): 72,
    }
    return {"originalDoor": baseline_summary, "windows": reports}


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--area", type=Path)
    cli.add_argument("--record", action="store_true")
    o = cli.parse_args()
    if not __debug__:
        cli.error("Assertions required.")
    ann = o.area or next(p for p in HERE.parents if p.name == "annular_balance")
    raw = json.dumps(
        check(ann.resolve()), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "readings.json.gz"
    if o.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both observers identified all 64 enrolled donors from their own new door entries; all controls passed."
    )
