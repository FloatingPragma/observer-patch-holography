"""Run two serial native terminal challenges through one gateway on a common retained tag pair."""

import argparse
import json
import numpy as np
from scipy.stats import binom
from native import HERE, entropy, protocol

N = 2**23


def collect():
    spec = protocol("paired-protocol", "PAIRED_CONTROL")
    rng = np.random.default_rng(spec["seed"])
    cal = json.loads((HERE.parent / "regional_capacity/capacity.json").read_bytes())
    assert [cal["routes"]["paths"][i] for i in (4, 7)] == [[4, 2, 10], [7, 10]]
    errors = {}
    for i in (4, 7):
        for x in range(2):
            g = np.mean(cal["routes"]["effective"][i][3 * x : 3 * x + 3])
            for z in range(2):
                errors[i, x, z] = float(
                    binom.sf(853, 2**22, g * 2 / 3)
                    if z == x
                    else binom.cdf(853, 2**22, g)
                )
    out = []
    for r in (0.5, 0.625, 0.75, 0.875):
        rows = []
        shuffled = []
        audits = []
        p = [r / 2, (1 - r) / 2, (1 - r) / 2, r / 2]
        for x in range(4):
            amounts = rng.multinomial(N, p)
            audit = []
            for z, n in enumerate(amounts):
                prob = np.ones(4)
                for site, bit in ((4, 1), (7, 0)):
                    xx = (x >> bit) & 1
                    zz = (z >> bit) & 1
                    e = errors[site, xx, zz]
                    for y in range(4):
                        prob[y] *= 1 - e if ((y >> bit) & 1) == int(xx == zz) else e
                audit.append(rng.multinomial(n, prob).tolist())
            row = np.sum(audit, axis=0).tolist()
            rows.append(row)
            audits.append(audit)
            a, b = row[2] + row[3], row[1] + row[3]
            joint = int(rng.hypergeometric(a, N - a, b))
            shuffled.append([N - a - b + joint, b - joint, a - joint, joint])

        def info(tab):
            return (
                entropy(np.sum(tab, axis=0) / (4 * N))
                - sum(entropy(np.array(q) / N) for q in tab) / 4
            )

        out.append(
            dict(
                r=r,
                table=rows,
                shuffled=shuffled,
                truth_audit=audits,
                information=info(rows),
                permuted_information=info(shuffled),
                prediction=np.log(4) - entropy(p),
            )
        )
    return dict(
        protocol=spec["sha256"],
        seed=spec["seed"],
        blocks_per_input=N,
        terminal_offers_per_pair=2 * 2**22,
        native_service_slots_per_pair=5 * 2**22,
        panels=out,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    d = collect()
    text = json.dumps(d, separators=(",", ":"), allow_nan=False) + "\n"
    dst = HERE / "paired.json"
    if cli.parse_args().write:
        dst.write_text(text)
    else:
        assert json.loads(dst.read_bytes()) == json.loads(text)
    for p in d["panels"]:
        print(p["r"], p["information"], p["permuted_information"], p["prediction"])
