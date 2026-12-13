# Recovering the price difference by switching one bridge

The two mixtures of [the local joining test](local_join.md) have identical joined line frequencies. A **coherent** comparison of opening the middle contact against waiting distinguishes them. It recovers the difference between joined and isolated mean prices for every input on those two triples, once the two phase conventions are fixed. The correction needs information from both arms and from the whole guide.

[Calculation](bridge_response.py) · [Port frequencies](bridge_response.json) · [Controls](test_bridge_response.py) · [Source lift](joined_action.md)

## What to compare

Use the same six holders, inventories, writes and visit order as [the bridge mixing test](resonant_bridge.md). The holder addresses are from Level 202, radius 7,904, release `20261203-electric-seams-v1`. The [receipt](bridge_response.json) gives the manifest and [input record](local_join.json) digests. This is a simulated preparation. The left and right observers compare a complete cycle of three common visits. During the third, holders 1557806147 and 1557806144 either exchange under the registered rule or spend that count with the same electric term and no exchange. The comparison requires supplied coherent control of this choice, including relative phases, a calibrated parked reference and joint processing of the records.

Write V for the embedding of the two isolated triples (36 inputs) into the 90-word guide, U for a joined sweep and W for the isolated sweep on the 36. In particular a full bypass maps V to V W. Define prices K and H in radians per sweep, with U = exp(−iK), W = exp(−iH). Here K uses the joined angles in [0,2π). H adds the two separate short triple prices, retaining the top sum 6.8698864 even though it exceeds a turn. This is a branch control for the [duration continuation](joined_action.md), which uses its own joined prices.

| Mixture | Joined mean | Constructive frequency | Inferred joined minus isolated | Isolated mean from independent labels |
|---|---:|---:|---:|---:|
| Plus | 3.437206 | .49915621 | −.32739 | 3.764598 |
| Minus | 3.437206 | .49935758 | −.24926 | 3.686465 |

Use all attempts. Recording which interferometer arm was used gives 1/2 in either case. The summed isolated means can be recovered to within .000006 from the rounded tables. No launch-dependent calibration enters.

## Why a single output port works

Let qₐ and Eᵦ be the assigned joined and isolated prices with projectors Pₐ and Qᵦ. Put zₐ = exp(−iqₐ), wᵦ = exp(−iEᵦ), D = UV − VW. Only the third visit differs in D. The smallest cross chord exceeds .000702. Hence

    Pₐ D Qᵦ = (zₐ − wᵦ) Pₐ V Qᵦ
    Cₐᵦ = (qₐ − Eᵦ)/(zₐ − wᵦ)
    Σₐᵦ Cₐᵦ Pₐ D Qᵦ = K V − V H.

The scalar table uses the two line lists only. It uses no launch, relative eigenbasis, transfer matrix elements or price differences measured on test mixtures. For this table choose s = 97, rounding the largest row norm upward.

* On the signal arm store the isolated label β coherently. Embed with V. Combine the two third-visit settings into a minus flag with amplitude D Qᵦ/2 and the corresponding plus flag with the sum.
* On the parked reference arm embed with V. In joined line α prepare the register with components conjugate(Cₐᵦ)/s on the minus flag. Pad with an orthogonal component to unit length and erase the α record.
* Split and recombine these two arms equally. The constructive frequency p is half plus half their real overlap. Thus **4s(p−1/2) = ⟨V† K V − H⟩**. Both arms are isometries. Taking the trace extends the identity to any mixture.

The test propagates both flags with their actual electric and exchange operations. It also checks a coherent superposition directly in the product basis. Equal product sums can share a single label. Use their common coefficient in one representative slot on the reference and leave the other duplicate slots unmatched. The row norm convention can stay the same.

### Longer comparisons for nearly equal phases

With M chosen positive sweep counts n, the signal can instead label each n with amplitude 1/√M and use Dₙ = UⁿV − VWⁿ. Each Dₙ is the sum over j from 0 to n−1 of Uⁿ⁻¹⁻ʲ D Wʲ. It compares histories with the same switch, repeated. Put hₙ = (zₐⁿ−wᵦⁿ)/√M for each pair and use coefficients

    Cₐᵦₙ = (qₐ − Eᵦ) conjugate(hₙ) / Σₘ |hₘ|².

The same proof applies because summing Cₐᵦₙ hₙ gives qₐ − Eᵦ. Compute the row norm over β and n together. Counts 1, 64 and 2,048 reduce s here from 97 to 32. A count set that aliases a pair is rejected. No number of delays resolves an exact whole-turn ambiguity.

## Calibration cost and resolution

One sufficient implementation of a coherent line label uses only forward controlled sweeps, calibrated from the scalar lines. For each pair with shortest phase distance d in (0,π], set r = ceil(π/(2d)). Superpose delays 0,r,2r with probabilities proportional to 1, −2 cos(rd), 1. Their overlap on this pair vanishes by the quadratic identity 1−2 cos(rd) exp(ird)+exp(2ird) = 0. Sum independent such delays coherently over pairs. The resulting phase records are orthogonal, since every two differ by a vanishing factor. A supplied unitary can map them to distinct labels. The computation checks each factor. Maximum total delays are 46,796 sweeps on the joined arm and 1,372 on the 19 distinct isolated sums. To erase a joined label, invert its circuit with each controlled delay m replaced by its complement L−m for maximum delay L. The extra common sweep power contributes zₐᴸ, canceled by programming zₐ⁻ᴸ into that row while the label is available. This is a sufficient construction and makes no claim of minimal cost.

Suppose the two calibrated phase lists are correct within e per line with all multiplicities, turn assignments and orthogonal sectors fixed. Use the exact selector for the nominal lists. Comparing with nominal sweeps on the same eigenspaces, a delay of m incurs at most m e in operator norm. Thus the two arm errors sum to at most (2·46796 + 1372 + max n)e. Half that bounds the error in p by the overlap formula. The target mean difference changes by at most 2e. For one sweep, e = 10⁻¹⁰ gives an allowance below .00185 radians per sweep, in addition to 388 times the remaining absolute frequency error. Even 10⁻⁵ per frequency then resolves the two corrections. These are required tolerances. The rounded lists in the receipt are for reporting. The simulation uses the unrounded source. No experimental precision or capacity for that many coherent delays is assumed to have been demonstrated.

Adding 2π to K leaves every bare sweep unchanged and shifts the inferred correction by 2π when the apparatus is reprogrammed accordingly. The scale, phase origin and lift require separate justification. This experiment recovers a particular difference of means with those inputs. It supplies neither a local switch energy from sharp records nor a separate measurement of an absolute mass.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.bridge_response"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_bridge_response"
~~~
