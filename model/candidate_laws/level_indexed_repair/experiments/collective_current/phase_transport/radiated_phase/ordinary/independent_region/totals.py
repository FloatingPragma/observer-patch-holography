"""Compare complete per-contact traffic and local clock prefixes of the 1490 launch."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCKS = {195229: 195204, 193823: 193820, 193809: 194184}


def closing_counts(word, slot):
    counts = Counter()
    cuts = []
    for entry in word:
        counts[entry] += 1
        if entry == slot:
            cuts.append(counts.copy())
    return counts, cuts


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    histories = 0
    for seed, opening in data["ordinary"].items():
        arms = opening["arms"]
        reference = arms["blank"]["books"]
        for label, arm in arms.items():
            if label == "blank":
                continue
            for site in reference.keys() & arm["books"].keys():
                blank = bytes(w % 8 for w in bytes.fromhex(reference[site]))
                launched = bytes(w % 8 for w in bytes.fromhex(arm["books"][site]))
                assert Counter(launched) == Counter(blank), (seed, label, site)
                histories += 1
    enrolled = run_path(str(HERE / "read.py"))
    arms = data["ordinary"]["1490"]["arms"]
    print(
        "Site, clock payer, cuts with a different accumulated account, maximum per-port difference"
    )
    expected = {
        195229: ([], 0, 938),
        193823: ([894, 898], 1, 919),
        193809: ([], 0, 886),
    }
    for site, clock in CLOCKS.items():
        slot = enrolled["PARENT"]["inlet"](site, clock)
        rows = []
        for arm in ("both", "blank"):
            word = bytes(w % 8 for w in bytes.fromhex(arms[arm]["books"][str(site)]))
            rows.append(closing_counts(word, slot))
        (g_total, genuine), (b_total, blank) = rows
        assert g_total == b_total and len(genuine) == len(blank)
        discrepancies = [
            max(abs(g[k] - b[k]) for k in range(6))
            for g, b in zip(genuine, blank, strict=True)
        ]
        changed = [t for t, d in enumerate(discrepancies, 1) if d]
        assert (changed, max(discrepancies), len(genuine)) == expected[site]
        for tick in changed:
            delta = {
                k: genuine[tick - 1][k] - blank[tick - 1][k]
                for k in range(6)
                if genuine[tick - 1][k] != blank[tick - 1][k]
            }
            assert delta == ({0: -1} if tick == 894 else {4: 1})
            assert enrolled["PARENT"]["side"](site, 193818) == 0
            assert enrolled["PARENT"]["inlet"](site, 193818) == 4

            def balance(c):
                return 4 + sum(c[k] for k in (3, 4, 5)) - sum(c[k] for k in (0, 1, 2))

            assert (balance(genuine[tick - 1]), balance(blank[tick - 1])) == (3, 2)
            print(
                "Clock receipt",
                tick,
                "directed port differences",
                delta,
                "holdings 3 and 2",
            )
        print(
            site, clock, changed, max(discrepancies), "of", len(genuine), "clock cuts"
        )
    print(
        "Checked per-door terminal counts on",
        histories,
        "matched archived station books.",
    )


if __name__ == "__main__":
    assert __debug__
    main()
