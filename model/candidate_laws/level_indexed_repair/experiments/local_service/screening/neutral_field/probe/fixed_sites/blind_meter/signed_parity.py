"""Read an oriented modulo-six inventory and ten separate parities from probe tickets."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[6]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(LAW / "openwave/charge"))
from check_halves import parity_basis, signature  # noqa: E402
from meter import inventory, measure, reports  # noqa: E402


def compare_calibrations(doors):
    """Which odd source readings do the four reference grants actually select?"""
    basis = parity_basis(doors)
    sites = basis["siteSignatures"]
    masks = range(1 << len(basis["basisSupports"]))

    def odd(mask, site):
        return (mask & sites[site]).bit_count() % 2

    matches = [mask for mask in masks if all(odd(mask, u) for u in (22, 28, 26, 30))]
    odd_counts = [sum(odd(mask, u) for mask in matches) for u in range(len(doors))]
    coverage = [sum(odd(mask, u) for u in range(len(doors))) for mask in masks]
    standards = list(range(6))
    standards_by_mask = {
        mask: tuple(odd(mask, site) for site in standards) for mask in matches
    }
    assert len(set(standards_by_mask.values())) == len(matches)
    selected = (1 << 2) ^ (1 << 4)
    assert standards_by_mask[selected] == (0, 0, 1, 1, 1, 1)
    assert len(matches) == 64 and odd_counts[0] == 32
    assert odd_counts[35] == odd_counts[37] == 0
    assert max(coverage) == 28 and coverage.count(28) == 6
    return dict(
        sixStandardDonors=standards,
        selectedStandardPredictions=standards_by_mask[selected],
        distinctStandardPatterns=len(set(standards_by_mask.values())),
        possibleCalibrations=len(coverage),
        compatibleWithFourReferences=len(matches),
        compatibleOddBySite=odd_counts,
        maximumOddSites=max(coverage),
        calibrationsAtMaximum=coverage.count(max(coverage)),
    )


def decode(doors, trials):
    n = len(doors)
    basis = parity_basis(doors)["basisSupports"]
    assert len(basis) == 10
    # These two earlier, independent basis readings give odd parity to
    # both oriented sources and to both oriented probe calibration sites.
    selected = set(basis[2]) ^ set(basis[4])
    assert {22, 28, 26, 30} <= selected
    for u, sides in enumerate(doors):
        assert (3 * int(u in selected) - sum(v in selected for v in sides)) % 2 == 0
    _, q, offsets = inventory(doors)
    assert [q[u] for u in (22, 28, 26, 30)] == [2, 1, 2, 1]
    values = []
    for trial in trials:
        stations = set(range(n))
        last = reports(trial["before"], stations, first=False)
        first = reports(trial["after"], stations, first=True)
        assert set(first) == set(last) == stations
        early_hands = [(last[u] + 1) % 3 for u in range(n)]
        late_hands = [first[u] for u in range(n)]
        parity = signature(doors, basis, early_hands) ^ signature(
            doors, basis, late_hands
        )
        bit = ((parity >> 2) ^ (parity >> 4)) & 1
        trit = measure(last, first, offsets)["sign"]
        residue = (3 * bit + 4 * trit) % 6
        values.append(
            dict(
                parityWord=parity,
                selectedParity=bit,
                signedTernary=trit,
                residueModSix=residue,
            )
        )
    return values


def score():
    books = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    decoded = {key: decode(row["doors"], row["trials"]) for key, row in books.items()}
    # The sealed source records enter only after all answers have been decoded.
    sealed = json.loads(gzip.decompress((HERE / "sealed.json.gz").read_bytes()))
    assert set(sealed) == set(books)
    witnesses = {}
    for key, rows in decoded.items():
        doors = books[key]["doors"]
        calibration = parity_basis(doors)
        sites = calibration["siteSignatures"]
        _, q, _ = inventory(doors)
        controls = {}
        for r, trial in zip(rows, sealed[key]["trials"], strict=True):
            grants = {int(u): n for u, n in trial["grants"].items() if n}
            word = 0
            for u, n in grants.items():
                if n % 2:
                    word ^= sites[u]
            expected = sum(q[u] * n for u, n in grants.items()) % 3
            assert word == r["parityWord"] and r["signedTernary"] % 3 == expected
            assert r["residueModSix"] % 2 == r["selectedParity"]
            assert r["residueModSix"] % 3 == expected
            controls[tuple(sorted(grants.items()))] = r
        names = {
            "blank": (),
            "oneAt22": ((22, 1),),
            "oneAt28": ((28, 1),),
            "twoAt28": ((28, 2),),
            "oneAtBoth": ((22, 1), (28, 1)),
        }
        witnesses[key] = {name: controls[k] for name, k in names.items()}
        a, b, c, d, e = (witnesses[key][name] for name in names)
        assert [v["residueModSix"] for v in (a, b, c, d, e)] == [0, 5, 1, 2, 0]
        assert b["signedTernary"] == d["signedTernary"] == -1
        assert b["selectedParity"] == 1 and d["selectedParity"] == 0
        assert a["parityWord"] == 0 and e["parityWord"] == 128
    return dict(
        sourceBlindComparisons=sum(map(len, decoded.values())),
        calibrations=compare_calibrations(next(iter(books.values()))["doors"]),
        readings=decoded,
        controls=witnesses,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    result = score()
    output = json.dumps(result, indent=2) + "\n"
    path = HERE / "signed-parity.json"
    if args.record:
        path.write_text(output)
    assert path.read_text() == output
    print(
        f"Checked {result['sourceBlindComparisons']} signed and parity readings, including equal-trit and cancellation controls."
    )
