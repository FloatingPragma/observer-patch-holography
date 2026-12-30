"""Match each pair of observer books and grade the independent source calibration."""
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "forecast.py"))


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    expected = json.loads((HERE / "forecast.json").read_text())
    observed = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert expected.keys() == observed.keys() == {"95", "97"}
    data, roster, _, _, _, depths = P["inputs"]()
    read_route = P["F"]["P"]["FREE_READ"]["recorded_route"]
    named = Counter()
    for q, prediction in expected.items():
        assert prediction["orders"].keys() == observed[q].keys()
        for label, travelers in observed[q].items():
            combined = Counter()
            cuts = Counter()
            through = Counter()
            assert set(travelers) == {"12","14"}
            for donor,tape in travelers.items():
                walk, charges = read_route(int(donor), tape, roster, data["sink"])
                want = prediction["orders"][label][donor]
                assert walk == want["walk"]
                assert P["readings"](walk,depths) == {k:v for k,v in want.items() if k != "walk"}
                combined.update(charges)
                for u, v in zip(walk,walk[1:]):
                    ru,rv = depths[u],depths[v]
                    if ru != rv:
                        cuts[max(ru, rv), int(rv<ru)] += 1
                for a, b, c in zip(walk,walk[1:],walk[2:]):
                    through[donor, depths[b]] += (depths[c]-depths[b]) - (depths[b]-depths[a])
                relay = (7,18,35,52)
                seen = sum(tuple(walk[i:i+4]) == relay for i in range(len(walk)-3))
                # All matching transfers occur in this order on one ordinary free flight.
                assert seen == int(q=="97" and donor=="12")
                named[q,label] += seen
            assert [[u,v,n] for (u,v),n in sorted(combined.items())] == prediction["directed"]
            r3,r5 = ([cuts[r,0],cuts[r,1]] for r in (3,5))
            assert (r3,r5) == (([2,0],[4,2]) if q=="95" else ([8,6],[7,5]))
            assert through["12",3] == (0 if label=="14-12" else (2 if q=="95" else -4))
            print(q, label, "contact cuts outward/inward", r3, r5, "signed change at depth 3 from donor 12", through["12",3])
    assert all(named["97",k] == 1 and named["95",k] == 0 for k in ("12-14","14-12"))


if __name__ == "__main__":
    main()
