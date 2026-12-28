"""Read paid tasks and source originals, and compare the full source menu."""

import argparse
from collections import Counter
import gzip
from itertools import combinations_with_replacement
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
ORIGINAL = (
    HERE.parents[2] / "experiments/particle_identification/outlets/three_captures"
)
EARLIER = runpy.run_path(str(ORIGINAL / "read.py"))
join, read, origins = (EARLIER[k] for k in ("append_books", "read", "check_originals"))


def verify_detector(flight, detector, sites, roster, marked):
    purchase = {}
    bits = []
    for (status, words), trap, witness in zip(
        detector["trials"], sites["traps"], sites["tasks"], strict=True
    ):
        legs, _ = read(words, roster, join(flight, purchase))
        assert status in (0, 8)
        assert sum(legs.values()) == int(status == 0)
        assert all(u == trap for u, _ in legs)
        assert status == 0 or words == {}
        purchase = join(purchase, words)
        bits.append(int(legs == Counter({(trap, witness): 1})))
    entire = join(flight, purchase)
    _, views = read(entire, roster)
    if marked:
        # The entire history is available, so no earlier checkpoint is needed.
        origins(
            sites,
            roster,
            dict(query=entire, flightPages={}, witnessPages=detector["original"]),
            {},
            True,
        )
    else:
        assert not detector["original"]
        assert all(byte < 8 for raw in entire.values() for byte in bytes.fromhex(raw))
    terminals = sites["traps"] + sites["tasks"]
    local = [entire.get(str(z), "") for z in terminals]
    author = [sites["relays"][0], 1]
    stamps = [detector["original"].get(str(w)) == author for w in sites["tasks"]]
    credits = [sum(row[0] for row in views.get(w, [])) for w in sites["tasks"]]
    return dict(bits=bits, local=local, stamps=stamps, credits=credits)


def free_panel(panel, marked, priority):
    sites = panel["sites"]
    expected = {
        tuple(ds)
        for n in range(4)
        for ds in combinations_with_replacement(
            [*sites["inputs"], *sites["relays"], sites["hub"]], n
        )
    }
    actual = {}
    for row in panel["free"]:
        key = tuple(row["donors"])
        assert key in expected and key not in actual
        obs = verify_detector(
            row["flight"], row["detector"], sites, panel["roster"], marked
        )
        assert sum(obs["bits"]) <= len(key)
        actual[key] = obs
    assert set(actual) == expected and len(actual) == 120
    reference = actual[tuple(sites["inputs"])]
    assert reference["bits"] == reference["credits"] == [1, 1, 1]
    paid, matched = Counter(), Counter()
    for key, obs in actual.items():
        if obs["bits"] == [1, 1, 1]:
            paid[len(set(key))] += 1
        if obs == reference:
            matched[len(set(key))] += 1
    assert paid == {1: 1, 2: 10, 3: 15}
    assert matched == ({3: (3 if priority else 1)} if marked else paid)
    if not marked:
        assert actual[(sites["hub"],) * 3] == reference
        return dict(work=dict(paid), full=dict(matched))
    witnesses = sites["tasks"][1:]

    def sees(x):
        return x["stamps"][1:]

    def matching(indices):
        return [k for k, row in actual.items() if all(sees(row)[i] for i in indices)]

    both = matching([0, 1])
    assert tuple(sites["inputs"]) in both and all(len(set(k)) == 3 for k in both)
    assert len(both) == (3 if priority else 1)
    assert min(len(set(k)) for k in matching([0])) < 3
    assert min(len(set(k)) for k in matching([1])) < 3
    high = []
    for n, row in enumerate(panel["held"], 4):
        assert row["donors"] == [sites["inputs"][0]] * n
        obs = verify_detector(
            row["flight"], row["detector"], sites, panel["roster"], True
        )
        high.append((n, sees(obs), obs["credits"]))
    assert len(high) == 9 and [n for n, yes, _ in high if all(yes)] == [12]
    assert high[-1][2] == [1, 9, 1]
    return dict(
        work=dict(paid),
        full=dict(matched),
        pair=witnesses,
        individual=[len(matching([j])) for j in (0, 1)],
        both=len(matching([0, 1])),
        higherDose=high[-1][0],
        higherCredits=high[-1][2],
    )


def gated_panel(panel, marked):
    sites, roster = panel["sites"], panel["roster"]
    hub = sites["hub"]
    inlets, relays, traps = (sites[k] for k in ("inputs", "relays", "traps"))
    base = None
    same_captures = []
    for k, arm in enumerate(panel["gated"]):
        assert arm["grants"] == [hub] * k + inlets[k:]
        prefix = arm["priming"]
        paid, _ = read(prefix, roster)
        assert paid == Counter(zip([hub] * k + inlets[k:], relays, strict=True))
        started, views = read(arm["capture"], roster, prefix)
        assert started == Counter((r, hub) for r in relays)
        assert [row[1] for row in views[hub]] == relays
        assert [row[3] for row in views[hub]] == [1, 2, 3]
        assert all(row[0] for row in views[hub])
        before = join(prefix, arm["capture"])
        outgoing, views = read(arm["payout"], roster, before)
        assert outgoing == Counter((hub, r) for r in relays) and arm["refusal"] == 8
        assert [row[1] for row in views[hub]] == relays[k:] + relays[:k]
        before = join(before, arm["payout"])
        signatures = []
        for mask, branch in enumerate(arm["branches"]):
            chosen = [bool(mask & (1 << j)) for j in range(3)]
            picked, _ = read(branch["gated"], roster, before)
            assert picked == Counter(
                (r, t) for r, t, on in zip(relays, traps, chosen, strict=True) if on
            )
            cut = join(before, branch["gated"])
            early = verify_detector(cut, branch["early"], sites, roster, marked)
            rest, _ = read(branch["resumed"], roster, cut)
            assert rest == Counter(
                (r, t) for r, t, on in zip(relays, traps, chosen, strict=True) if not on
            )
            late = verify_detector(
                join(cut, branch["resumed"]), branch["late"], sites, roster, marked
            )
            assert early["bits"] == early["credits"] == chosen
            assert late["bits"] == late["credits"] == [1, 1, 1]
            expected_mark = marked and k == 0
            assert early["stamps"] == [expected_mark and on for on in chosen]
            assert late["stamps"] == [expected_mark] * 3
            signatures.append((early["local"], late["local"]))
        for probe, payer, receiver in zip(
            arm["probes"],
            (hub, inlets[0]),
            (relays[k % 3], 330 if k == 0 else relays[0]),
            strict=True,
        ):
            assert probe["payer"] == payer and probe["sham"] == 8
            first, _ = read(
                probe["payment"], roster, join(before, arm["branches"][7]["gated"])
            )
            assert first == Counter({(payer, receiver): 1})
        if not marked:
            if base is None:
                base = signatures
            assert base == signatures
            same_captures.append(arm["capture"][str(hub)])
    assert marked or len(set(same_captures)) == 1


def analyze():
    panels = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    original = json.loads(gzip.decompress((ORIGINAL / "books.json.gz").read_bytes()))
    results = {}
    for key, panel in panels.items():
        pr, m = map(int, key.split("/"))
        assert set(panels) == {"0/0", "0/1", "1/0", "1/1"}
        if m:
            # Under the original mounting the unimpeded joint shot reproduces
            # the published capture and purchase books, including their marks.
            reference = next(
                row
                for row in panel["free"]
                if row["donors"] == panel["sites"]["inputs"]
            )
            old = original[f"1841/0/{pr}"]["trials"]["1/7"]
            assert reference["flight"] == old["flight"][0]
            assert (
                join(*(w for _, w in reference["detector"]["trials"])) == old["query"]
            )
            assert reference["detector"]["original"] == old["witnessPages"]
        result = free_panel(panel, bool(m), pr)
        gated_panel(panel, bool(m))
        results[key] = result
    return dict(
        freePerPanel=120, postcapturePerPanel=32, heldPerMarkedPanel=9, panel=results
    )


def replay(result):
    budget = runpy.run_path(str(HERE / "budget.py"))["verify"]()
    assert (
        json.dumps(budget, indent=2) + "\n"
        == (HERE / "budget-readings.json").read_text()
    )
    normal, other = (result["panel"][key] for key in ("0/1", "1/1"))
    plain = result["panel"]["0/0"]["full"]

    def frame(label, substrate, observer, clock, reading, values):
        return dict(
            label=label,
            substrate=substrate,
            observer=observer,
            clock=clock,
            reading=reading,
            values=[dict(label=k, value=str(v)) for k, v in values],
        )

    return dict(
        id="constituent-sources",
        title="How many sources do three deposits establish?",
        rows=["OW-13"],
        preparation="A Level 202 opening at 1841. Free releases, postcapture shutters and a higher-dose source with independent work witnesses.",
        scope="Source-site identification and separately releasable work. Physical valence flavour and persistence in a proton or neutron require their own calibration.",
        frames=[
            frame(
                "Keep the total funding fixed",
                "Try every multiset of at most three grants on seven sites; let ordinary repair clear.",
                "Traps 369, 1843 and 1895 and witnesses 272, 332 and 1890",
                "A filled trap can buy a task; each witness records which trap paid it.",
                "Three grants at 1841 alone reproduce the entire six unmarked terminal payment books of three distinct funded outer inlets.",
                [
                    ("Funding programs", result["freePerPanel"]),
                    (
                        "Matching one / two / three funded sites",
                        " / ".join(str(plain[n]) for n in (1, 2, 3)),
                    ),
                ],
            ),
            frame(
                "Hold the deposits after capture",
                "Arrange three incoming payments at 1841. Once it pays all three neighbours, permit any subset to pay its traps.",
                "Observer 1841, the three relays and their task witnesses",
                "1841 can spend three tasks at its third receipt. The three terminal witnesses can each record their task at credit one.",
                "The same subsets are independently releasable on the one-site history. Reopening all gates recovers every delayed payment without new funding.",
                [
                    (
                        "Acquired postcapture settings per opening",
                        result["postcapturePerPanel"],
                    ),
                    ("Masks on each capture", 8),
                    (
                        "Fresh grant at 335, one-site / three-inlet",
                        "pays 328 / pays 330",
                    ),
                ],
            ),
            frame(
                "Ask who wrote the shared record",
                "Restore the original source markings. Ask 332 and 1890 whether they hold 328's record on its first receipt.",
                "Witnesses 332 and 1890",
                "Read both source originals, then compare how many payments 332 actually received.",
                "At the three-unit limit the reports establish three funded sites. A larger single source reproduces both reports and changes 332's own clock.",
                [
                    (
                        "Placements matching both reports, ordinary / other priority",
                        f"{normal['both']} / {other['both']}",
                    ),
                    ("Admissions at 335 for held rival", normal["higherDose"]),
                    (
                        "332 receipts, reference / held rival",
                        f"1 / {normal['higherCredits'][1]}",
                    ),
                ],
            ),
            frame(
                "Let an outside observer price the first task",
                "Keep the six terminal books. At 330 attempt its ordinary first task, then add one grant at a time until it pays.",
                "Observer 330, the three traps and their three task witnesses",
                "The witnesses exclude a third payment by any outer inlet. At most six admissions can match those books after clearance.",
                "On the other intake priority the terminal books permit two, three or four funded sites. Adding 330's two-grant price leaves exactly three on both priorities even without an assumed dose.",
                [
                    ("Programs covered per priority", budget["0"]["covered"]),
                    (
                        "Matching six books, ordinary / other",
                        f"{budget['0']['matching']} / {budget['1']['matching']}",
                    ),
                    (
                        "Still matching 330, ordinary / other",
                        f"{budget['0']['quiet330']} / {budget['1']['quiet330']}",
                    ),
                    ("Distinct funded sites in every survivor", "3"),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Enable assertions")
    result = analyze()
    record = parser.parse_args().record
    for name, data in (("readings.json", result), ("replay.json", replay(result))):
        path = HERE / name
        raw = json.dumps(data, indent=2) + "\n"
        if record and not path.exists():
            with path.open("x") as stream:
                stream.write(raw)
        assert path.read_text() == raw
    print(result)
