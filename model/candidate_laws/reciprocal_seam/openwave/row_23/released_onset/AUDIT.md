# Independent review of the released pair comparison

**The six sign reversals are real readings of this detector. The calibrated phase gain stays constant.** The [active work comparison](../charge_radius/README.md) still supports local Partial on OW-23 with expected 🚧. This free-wait result establishes a response to a second charge and excludes one way to activate an exchange. It does not establish a running coupling or a physical onset. No grade change.

Reviewed 12 December 2026 against the [criterion](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127), [maintainer reply](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690), [law](../../../SPEC.md), [original plan](DESIGN.md), [follow-up](CROSS_DESIGN.md), [proof](PROOF.md) and [receipts](comparison.json). The [terminal readings](records.json) have SHA-256 `82b5a7fa61678a1aeb1699ff5e298abc8513364dae501f0fdc5f0262a960dfb7`. I reran the [Python replay](README.md#replay), including the mounted Level 1 acquisition and independent real-coordinate calculation. The comparison reproduced the JSON, the latter calculation differed from the record by at most 1.49 × 10⁻¹² and all seven tests passed. Release `20261203-electric-seams-v1` has Level 1 manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.

## What the observers record

Owners 1–3, 10–11 and 25–66 can read either location of their negative charge. Each subsequent ordinary material service returns the same occupied word. The field can change the relative phase of the two alternatives while preserving their separate probabilities. The terminal inverse mixes them. A charge read after this operation can depend on the other birth even while no lower has moved during the free wait. An early copy of the receiving location destroys this interference. A booked swap moves the charge and writes the corresponding current. Those controls distinguish a coherent comparison from displacement.

The sender's two labels occur with equal weights. Conditioning on one or the other is a comparison of recorded alternatives of the same birth. It does not measure the result of removing a whole birth. Keeping the third pair unread requires averaging its two probabilities **before** finding a zero. The receiver's blank remains in the denominator. There is no hidden restriction to a successful return.

For each delay I directly subtracted the recorded moved probabilities at the +i port and averaged over the third pair, independently of the computed blank contrasts. For each ordered pair I evaluated the finite polynomial in exp(−s) by backward recursion and bisected the sign change between .045 and .095. Each fine bracket passed. The smallest absolute fine-probe signal exceeded 0.0004715. The two directions of the same link need not share a zero.

| Sender → receiver | Zero per record | Reverse | Reverse zero per record |
| --- | ---: | --- | ---: |
| 10 → 1 | .079409631 | 1 → 10 | .063690783 |
| 25 → 1 | .084478644 | 1 → 25 | .062808592 |
| 25 → 10 | .065376567 | 10 → 25 | .062244729 |

These are the bracketed crossings. No global uniqueness is implied. The isolated half points from the two moved ports are .07309928, .06557818 and .06439116. Making the third-party charges unread gives .07878194, .06568102 and .06310447. Changing the reference from 1/64 to 1/32 alone moves the third isolated half point to .07496900. Changing s changes the weights on different waits. It does not by itself change the incident charge, distance or momentum transfer.

## An independent timing control

I compared the **same weighted records** before and after calibrating the incident field. For fixed receiver, sender and third word, let z₁ and z₀ be the two receiver coherences. The blank ports give Re z = 2P₀−1 and Im z = P₋ᵢ−P₊ᵢ. Accumulate the signed phase differences of adjacent ratios z₁/z₀, beginning at zero. The largest observed phase step is below .026504 radians, and the smallest coherence magnitude exceeds .9415. The branch is calibrated by the bounded increments of the field model. Accumulate each signed sender pulse at the receiving seam through the **preceding** field update. Call these two accumulations Φ and F.

The ratio Σ exp(−sn) Φₙ / Σ exp(−sn) Fₙ measures the conversion after propagation, internal phase and common visibility have been accounted for. On all 48 comparisons (six directions, two third-word settings and four probes per direction), every absolute denominator exceeded 9.01. **The maximum discrepancy from 1/18 was 2.88 × 10⁻¹³.** The corresponding single-delay division at |F| ≥ .01 gives 12,264 comparisons with discrepancy below 5.28 × 10⁻¹¹. The other 36 comparisons were retained in the weighted sums. These are checks on the displayed probable outcomes, without a finite-count uncertainty guarantee.

As a control I shifted only the calibrated field by one record. This creates an apparent increase from .05811266 at .045 to .06109216 at .095 without altering any detector counts. A one-record lag multiplies the ratio by exp(s), up to the last omitted term. This deliberately mismatched timing is excluded by the registered record convention. The producer's planted 5% phase control instead changes the conversion itself and is recovered near .0583333. Neither is evidence for running on the unmodified law.

This additional control uses only the standard library. Run it from the directory containing this review. It reads both files without changing them.

~~~python
import cmath, json, math
from pathlib import Path

bank = json.loads(Path("records.json").read_bytes())
rows = json.loads(Path("comparison.json").read_bytes())["transfers"]
homes, q = [1, 10, 25], bank["divisions"]
normal, late = [], []

def coherence(row):
    return complex(2*row[0]-q, row[2]-row[1])/q

def weighted(series, rate):
    return math.fsum(x*math.exp(-rate*n) for n, x in enumerate(series))

for row in rows:
    sender, receiver = row["homes"]
    slot = [x for x in homes if x != receiver].index(sender)
    arms = sorted((a for a in bank["arms"] if a["owners"][0] == receiver),
                  key=lambda a: (a["other_words"][1-slot], a["other_words"][slot]))
    flux, total = [], 0
    for field in bank["fields"]:
        flux.append(total/q)
        total += field[homes.index(receiver)][homes.index(sender)]
    for start in (0, 2):
        pair = arms[start:start+2]
        ratio = [coherence(y)/coherence(x)
                 for x, y in zip(pair[0]["counts"], pair[1]["counts"], strict=True)]
        phase = [0]
        for x, y in zip(ratio, ratio[1:]):
            phase.append(phase[-1] + cmath.phase(x/y))
        for rate in row["rates"]:
            value = weighted(phase, rate)
            normal.append(value/weighted(flux, rate))
            late.append(value/weighted([0]+flux[:-1], rate))

print(len(normal), max(abs(x-1/18) for x in normal), min(late), max(late))
~~~

## Scope of the conclusion

A fixed microscopic coefficient can in principle yield a varying effective interaction. Here the independently calibrated propagation and one conversion already predict the phase histories and the sign reversals. The six comparisons therefore do not require a change of strength. The 755 late delays test the extrapolation of the original optical calibration. The cross-pair brackets were designed after examining responses. They test numerical prediction and detector sensitivity on that same construction.

The lightest **observed transfer between placements** on these three contacts supplies no lower bound on all charged excitations. The free comparison supplies no density susceptibility half point. The [active contact](../charge_radius/README.md) supplies one with a separate exchange exposure. To close the row, compare the same effective interaction on independently calibrated scales after removing known changes of incident signal, propagation, timing and detector response. Predict a held change and its onset from a separately identified charged excitation. The alternative route allowed by the maintainers leaves both observable demands in force.
