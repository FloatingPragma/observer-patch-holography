"""Read the crossed-probe outcomes and live-cut substitution without the simulator."""

from collections import Counter
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent


def inspect(book):
    pay, hear, stock, issues = Counter(), Counter(), Counter(), Counter()
    for home, entries in book.items():
        home = int(home)
        for peer in entries:
            if peer < 0:
                hear[-peer, home] += 1
                stock[home] += 1
            else:
                pay[home, peer] += 1
                stock[home] -= 1
                issues[home] += 1
    assert pay == hear
    return stock, issues


def check():
    data = json.loads(gzip.decompress((HERE / "live.json.gz").read_bytes()))
    records, ring, rim = data["records"], data["ring"], data["rim"]
    assert len(records) == 40
    first, changes, altered = Counter(), Counter(), Counter()
    count = 0
    for key, row in records.items():
        opening, axis, priority = map(int, key.split("/"))
        witness_site, cases = row["witness"], row["data"]
        assert witness_site == (32674305 if opening == 512 else 33360896)
        joint, replacement = cases["joint"], cases["fresh inlets"]
        witness = joint["opening"][str(witness_site)]
        assert replacement["opening"][str(witness_site)] == witness
        assert len(witness) == len(set(witness)) == 2 and max(witness) < 0
        assert joint["opening"] != replacement["opening"] and all(
            str(h) not in joint["opening"] for h in rim
        )
        donors = [-h for h in witness]
        original_balance, original_issues = inspect(joint["opening"])
        fresh_balance, fresh_issues = inspect(replacement["opening"])
        original_balance.update((ring[axis], ring[axis + 3]))
        fresh_balance.update(donors)
        assert original_balance == fresh_balance == Counter(
            {witness_site: 2}
        ) and fresh_issues == Counter(donors)
        different = {
            h
            for h in set(original_issues) | set(fresh_issues)
            if (original_issues[h] - fresh_issues[h]) % 3
        }
        assert different == set(row["replacement_door_changes"])
        changes[len(different)] += 1
        assert joint["reports"] == replacement["reports"]
        assert row["unchanged_witness"] == (opening != 512)
        if row["unchanged_witness"]:
            assert cases["fresh unchanged"]["opening"] == row["unchanged_cut"]
            assert row["unchanged_cut"][str(witness_site)] == witness
        for mode, case in cases.items():
            inspect(case["opening"])
            for drive, suffix in case["reports"].items():
                inspect(suffix)
                if drive == "quiet":
                    if mode == "joint":
                        assert all(suffix[str(rim[j])] == [-ring[j]] for j in (2, 3))
                    continue
                j, flank, length = map(int, drive.split("/"))
                c = rim[j]
                peer = data["flanks"][str(c)][flank]
                rail = data["rails"][f"{j}/{flank}"]
                for payer, payee in zip(
                    rail[:length], [c, *rail[: length - 1]], strict=True
                ):
                    assert payee in suffix[str(payer)] and -payer in suffix[str(payee)]
                local = case["opening"].get(str(c), []) + suffix.get(str(c), [])
                if mode == "empty":
                    assert local == [-peer]
                    continue
                if mode != "fresh unchanged":
                    assert set(local[:2]) == {-peer, -ring[j]}
                    first[j, flank, length, mode, priority] += local[0] == -ring[j]
                if mode == "joint":
                    count += 1
                    if j == 3 and length == 2:
                        assert (local[0] == -ring[j]) == (opening != 512)
                if mode == "fresh unchanged":
                    differs = suffix != joint["reports"][drive]
                    altered[j, flank, length] += differs
                    assert differs == any(
                        suffix.get(str(v)) != joint["reports"][drive].get(str(v))
                        for v in different
                    )
        if key == "15/1/0":
            trial = "2/0/1"
            assert joint["reports"][trial]["33358336"][:2] == [-33363969, 33358343]
            assert cases["fresh unchanged"]["reports"][trial]["33358336"][:2] == [
                -33363969,
                33363969,
            ]
    assert changes == {1: 38, 3: 2} and count == 480
    for priority in (0, 1):
        for flank in (0, 1):
            for j, target in ((2, (0, 0, 18)), (3, (0, 19, 20))):
                for length, expected in enumerate(target, 1):
                    assert (
                        first[j, flank, length, "joint", priority]
                        == first[j, flank, length, "fresh inlets", priority]
                        == expected
                    )
            assert (
                first[3, flank, 1, "L first", priority] == 18
                and first[3, flank, 1, "R first", priority] == 19
            )
    assert altered[2, 0, 1] == 30 and altered[3, 1, 1] == 22
    print(
        "480 genuine crossed releases per collar. Every later signed ticket matches the calibrated fresh-inlet control."
    )
    print(
        "Two-contact probe, either flank: source first at 33360903 on 19/20 exposures; at 33363974 on 0/20."
    )
    print(
        "Keeping every original door reproduces the live witness on 19/20 settings. Returning probes can read the earlier door turn."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check()
