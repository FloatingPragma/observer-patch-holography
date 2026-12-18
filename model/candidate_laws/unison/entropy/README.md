# 1, 2a and 2b · The fair gate counted on Arc journals

**1 · Substrate.** At each comparison of two neighbouring homes the Unison Arc law balances their loads. Where the incoming total is odd, one unit is spare and goes to the home with the higher of two noisy split readings. Write R = 1 for an odd incoming total and J = 1 for a repair that reversed the order of the two loads. The rule gives J = 0 where R = 0 and a fair coin where R = 1. The test covers every comparison of every active version of 20 spheres that the law's own repair settled. On every pass the law checks that its two legal dispatch orders write the same journal. Two copies of the law with a biased coin are the control that can break the rule.

**2a · Observer measurements.** Home 0 receives every home's journal through the law's delivery and counts the four cells N(R, J) from the journal bytes in its inbox. Of 39,903,840 comparisons, 782,258 have an odd total and 391,294 of those reversed. The share is 0.50021 with 95% Wilson interval 0.49910 to 0.50132, z = 0.37. No even total reversed. The balance q₀m₀ = q₁m₁ of the proposition "The fair gate sits at its bound" in the [dark matter paper](../../../../cosmology/oph_dark_matter_paper.pdf) holds within these errors. At the recorded weights the two sides of its identity differ by 0.0004 nats, with a 95% band from −0.0018 to +0.0026 nats.

**2b · Emergent consensus.** Home 0 and the last home of each sphere reconstruct the same active digest of the journals, so every receiver holding that digest computes the same counts. The count reads no area, volume or 3+1 dimensional geometry. Its surface term becomes a proper area only through a calibration that no Arc record supplies. The plan at the end names it.

The records are those of the Unison Arc law, the reference law of the search. The final law has not been found.

[Reader](gate.py) · [Counts, controls and digests](gate.json) · [Tests](test_gate.py) · [Finite proof](../proofs/common/loggate/Gate.lean)

## The identity and the pooled count

Write q_j for the share of comparisons with J = j and m_j for the share of odd totals among them. Fairness on R = 1 means Pr(J = 0, R = 1) = Pr(J = 1, R = 1), that is q₀m₀ = q₁m₁ = c. Then for every reweighting p of the two outcomes that keeps m_j

    H(p) + Σⱼ pⱼ(−ln mⱼ) = −ln c − D(p‖q).

At p = q the left side reaches its ceiling ln(1/m₀ + 1/m₁) and its first change vanishes. For unequal counts the first change at q, per unit of weight moved to J = 1, is the defect ln(c₀/c₁). This is the exact residual of `Proofs.LogGate.defect` in [Gate.lean](../proofs/common/loggate/Gate.lean). The journals record the four counts. Every other entry of the table is a calculation on them.

| Pooled over the 20 spheres | Value |
| --- | --- |
| N(R=0, J=0) and N(R=0, J=1) | 39,121,582 and 0 |
| N(R=1, J=0) and N(R=1, J=1) | 390,964 and 391,294 |
| q₀ and q₁ | 0.990194 and 0.009806 |
| m₀ and m₁ | 0.009895 and 1 |
| c₀ = q₀m₀, 95% Wilson interval | 0.0097977 (0.0097671 to 0.0098283) |
| c₁ = q₁m₁, 95% Wilson interval | 0.0098059 (0.0097754 to 0.0098365) |
| Share of J = 1 among R = 1 | 0.500211, Wilson 0.499103 to 0.501319, exact 0.499102 to 0.501320 |
| Binomial test of one half | z = 0.37, two-sided p = 0.71 |
| Left side H(q) + Σⱼ qⱼ(−ln mⱼ) | 4.625604 nats |
| −ln c₀ and −ln c₁ | 4.625612 and 4.624769 nats |
| −ln c with the fair value c = N(R=1)/2N | 4.625190 nats |
| Left side minus that right side | +0.00041 nats, 95% from −0.00176 to +0.00259 |
| Defect ln(c₀/c₁) | −0.00084 nats, 95% from −0.00528 to +0.00359 |
| Ceiling minus left side | 3.5 × 10⁻⁹ nats, 95% from 0 to 1.4 × 10⁻⁷ |

The bands move the reversed count across the Wilson interval of the share at fixed N and N(R = 1). Each odd total meets a fresh coin. The number of odd totals depends on earlier coins through the stopping rule, so the reversed count minus half the odd count is a martingale with steps of ±1/2. Its mean is zero and its variance is a quarter of the mean odd count, the variance the z values use. The pooled share excludes a reversal bias outside −0.0009 to +0.0013 at 95%.

| Sphere | Homes | Active versions | Comparisons | N(1,0) | N(1,1) | Share | 95% Wilson | z |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| L0-1801 | 20 | 6 | 180 | 30 | 19 | 0.388 | 0.264 to 0.528 | −1.57 |
| L0-2801 | 20 | 2 | 60 | 9 | 14 | 0.609 | 0.408 to 0.778 | +1.04 |
| L0-3801 | 20 | 5 | 150 | 31 | 31 | 0.500 | 0.379 to 0.621 | 0.00 |
| L0-41001 | 20 | 3 | 90 | 13 | 18 | 0.581 | 0.408 to 0.736 | +0.90 |
| L1-1802 | 80 | 61 | 7,320 | 382 | 400 | 0.512 | 0.477 to 0.546 | +0.64 |
| L1-2802 | 80 | 3 | 360 | 51 | 59 | 0.536 | 0.444 to 0.627 | +0.76 |
| L1-3802 | 80 | 5 | 600 | 91 | 82 | 0.474 | 0.401 to 0.548 | −0.68 |
| L1-41002 | 80 | 7 | 840 | 115 | 109 | 0.487 | 0.422 to 0.552 | −0.40 |
| L2-1803 | 320 | 65 | 31,200 | 1,364 | 1,298 | 0.488 | 0.469 to 0.507 | −1.28 |
| L2-2803 | 320 | 65 | 31,200 | 1,477 | 1,482 | 0.501 | 0.483 to 0.519 | +0.09 |
| L2-3803 | 320 | 134 | 64,320 | 2,231 | 2,222 | 0.499 | 0.484 to 0.514 | −0.13 |
| L2-41003 | 320 | 93 | 44,640 | 1,310 | 1,379 | 0.513 | 0.494 to 0.532 | +1.33 |
| L3-1804 | 1,280 | 220 | 422,400 | 12,716 | 12,846 | 0.503 | 0.496 to 0.509 | +0.81 |
| L3-2804 | 1,280 | 98 | 188,160 | 6,525 | 6,617 | 0.504 | 0.495 to 0.512 | +0.80 |
| L3-3804 | 1,280 | 167 | 320,640 | 7,877 | 8,054 | 0.506 | 0.498 to 0.513 | +1.40 |
| L3-41004 | 1,280 | 388 | 744,960 | 15,521 | 15,318 | 0.497 | 0.491 to 0.502 | −1.16 |
| L4-1805 | 5,120 | 638 | 4,899,840 | 71,807 | 71,596 | 0.499 | 0.497 to 0.502 | −0.56 |
| L4-2805 | 5,120 | 1,073 | 8,240,640 | 116,029 | 115,661 | 0.499 | 0.497 to 0.501 | −0.76 |
| L4-3805 | 5,120 | 2,025 | 15,552,000 | 75,920 | 76,205 | 0.501 | 0.498 to 0.503 | +0.73 |
| L4-41005 | 5,120 | 1,218 | 9,354,240 | 77,465 | 77,884 | 0.501 | 0.499 to 0.504 | +1.06 |

N(1,0) and N(1,1) count odd totals that kept and reversed the order. No sphere has a reversal on an even total. The 20 values of z give Σz² = 16.59 on 20 degrees of freedom, p = 0.68. The share of odd totals falls from 34% of the comparisons on Level 0 to 1.8% on Level 4. So m₀ and the surface term −ln m₀ depend on the population of comparisons counted: 1.57 nats on Level 0 and 4.71 nats on Level 4.

## Which records carry the gate

Every home's journal holds one byte per comparison, three per active version, in the `records` field of home.json (zlib, then base64):

    27 × own load before + 9 × other load before + 3 × own load after + other load after.

The `partners` list gives the order of a home's three contacts in each version. Both homes of a seam write the same comparison with own and other exchanged. The first two digits are the incoming loads and the last two the outcome, so each journal alone carries R and J for its own comparisons.

Home 0 (observer 0) pools them. `observer.delivered` forms one packet per origin from that origin's own records: the journal bytes, the partner order, the split readings `lo` and `hi` and closing readings `close` of its three seams, its corner rates, hand readings and active root. The packets travel by previous-version references. Home 0 holds every origin's packet at its last receipt, five versions after the last repair on Level 0 and 95 on Level 4, and seals one version later. The reader rebuilds the journals from that inbox alone. Delivery checks the two copies, the split against the recorded readings, the commitment chain and the seal. The count then reads each seam once from the lower-numbered home's copy, after checking the other home's copy byte for byte. On all 20 spheres home 0's active digest equals the digest the release records for home 0 and for the last home, so the last home holds the same journals and reaches the same count. No seed, oscillator variable or other simulator state enters. The strata below also use the previous version's `lo`, `hi` and `close` on the same seam, which travel in the same packets.

## Controls

**A copy of the law.** `settle` in [gate.py](gate.py) copies `candidate.simulate` with the Arc meter and the opening impulse of the release. Without an offset it reproduces home.json byte for byte and every array of pass.npz and versions.npz on all twelve Level 0 to 2 spheres of the release. The two biased gates change one step. Where the incoming total is odd, one home's split reading is raised by an offset δ before the comparison, and the journal and the packets carry the raised reading. The two split readings carry independent noise of variance 2/s with s = 1/3, so the offset moves the split probability from one half to Φ(δ√s/2). Both biased gates run on the same twelve preparations through the same delivery and reader. They are prepared follow-ups and belong to no release.

**(a) A gate that favours reversal.** The lighter home's reading is raised by δ = 0.1737, so the spare passes with probability 0.52, a stated bias of 0.02. Home 0 counts 12,296 odd totals and 6,413 reversals, a share of 0.5216 with Wilson interval 0.5127 to 0.5304, z = 4.78 and p = 1.8 × 10⁻⁶. The defect is −0.086 nats, 95% from −0.122 to −0.051. The twelve real spheres of Levels 0 to 2 have 14,217 odd totals, where the expected z for this bias is 4.8, so the count resolves it at the sample size of the real small spheres. At the size of all twenty real spheres the expected z is 35. Both expected values are calculations. A single sphere below Level 2 does not resolve the bias, and the four Level 2 spheres give z from 1.7 to 3.1.

**(b) A gate that favours one endpoint, and the stratified count.** The lower-numbered home's reading is raised by δ = 0.4353, so that home takes the spare with probability 0.55, a stated bias of 0.05. The pooled count misses it: share 0.4914, Wilson interval 0.4824 to 0.5003, z = −1.89. The count within strata of the home that brings the spare finds it. The share is 0.444 (z = −9.1) when the lower-numbered home brings the spare and 0.549 (z = +7.2) when the higher-numbered home brings it, χ² = 133.8 on two degrees of freedom, p = 9 × 10⁻³⁰.

**Strata on the real records.** Each family uses only records written before the comparison: the home that brings the spare, the odd total (one unit or three), the slot among the lower home's three contacts, whether the previous version's split readings on the same seam favoured the home that is lighter or heavier at this comparison, whether the sign of the previous version's closing reading on the seam points to the lighter home in the split convention, the number of non-single loads among the four other neighbours as committed in their previous versions, and the active version. The comparison's own split readings decide the outcome and are never used. Every stratum is compatible with one half.

| Family | Share of J = 1 per stratum | χ² | Degrees of freedom | p |
| --- | --- | ---: | ---: | ---: |
| Home that brings the spare | lower-numbered 0.4995, higher-numbered 0.5010 | 1.92 | 2 | 0.38 |
| Odd total | one unit 0.5008, three units 0.4997 | 1.04 | 2 | 0.59 |
| Slot of the lower home | first 0.4996, second 0.5006, third 0.5005 | 0.76 | 3 | 0.86 |
| Previous split readings | first version 0.5041, favoured the lighter 0.5000, favoured the heavier 0.5002 | 1.14 | 3 | 0.77 |
| Previous closing reading | first version 0.5041, agrees 0.4996, disagrees 0.5007 | 2.10 | 3 | 0.55 |
| Other neighbours with a non-single load | none 0.4996, one 0.5017, two or more 0.4988 | 3.14 | 3 | 0.37 |
| Active version | 1: 0.5041, 2 to 10: 0.4982, 11 to 100: 0.5006, 101 or more: 0.5002 | 2.34 | 4 | 0.67 |

The gate that favours reversal fails every family with p below 10⁻⁴. The gate that favours one endpoint fails only the first.

## Data and digests

Release `20261218-spectra-v1` holds 20 spheres of the Unison Arc law, Levels 0 to 4 with four seeds each, settled by the law's repair, with one momentum impulse of 2¹⁸ at the first corner of home 0 in the first active version. The impulse does not reach the gate, since the split contrast is pure noise. The stored Arc records at seeds 1801 to 1803 in [round_screen/records](../round_screen/records/), made without the impulse, have the same journals and the same counts. The top manifest has SHA-256 `a16924a79d171568b4d6d84876bbc6272068f22a7ab90d16cfe354e6851d75c8`. The copy fetched from the [CDN](https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-arc/20261218-spectra-v1/manifest.json) is identical to the local copy. Each run manifest matches its entry in the top manifest, and home.json, pass.npz, versions.npz and result.json each match their run manifest. [gate.json](gate.json) lists every file digest and both recorded receipts.

| Run | Run manifest SHA-256 |
| --- | --- |
| L0-1801 | `15412794badb02da28de2bd0d6b5e2af05a59d0b59424d4bd4894cf6b2260f0f` |
| L0-2801 | `a0020644d121d63e70b0ab54f216618909625688747458dfefde544640e91ed6` |
| L0-3801 | `775f1eed7952dba385289e1799713a386b2d4e2eff561d1aa65749aaea62d690` |
| L0-41001 | `f0afd8e29dde3b3809039581416167ba750b6a530883d1e96963854720e7ae5f` |
| L1-1802 | `6f7f3d8ba10b294d488f429c713215baeafb2ae21bd8ecf5ba74e0077393f029` |
| L1-2802 | `898bd7a4f7808dd93e55c92ffd9e79d43ed157ebef291cd903b0083b52f346f4` |
| L1-3802 | `c464594e134ab56ac78a7a014b10ef00bcae78bfe8fc26b12cd1fc4053c56e25` |
| L1-41002 | `bfec0214e89d8bedc144075983a422d35f4531db4f0941caa03f35768928c861` |
| L2-1803 | `11ac73d26578231d1a354f6d6d3728fb4366938a1e545fe30c89a0bae6b5d4d5` |
| L2-2803 | `f4c03a02e21df75b2e9efd5c7bede4c520205bc68cf270a5e7f414ef00747ae0` |
| L2-3803 | `11683e63054bdc206293ba2cfc5fd03213cd5046c43487a9993177a18a0f1bde` |
| L2-41003 | `cd7df29bd5bab74beadc37a74f00b2679bfa3d3fe008d8566879cca990d1c919` |
| L3-1804 | `6ab1bb7427de80cc02afb685a51916252eeb505e809931b1df8eaef32314a904` |
| L3-2804 | `65346dd0042db9a2febe284f44158f143359b0a45436953c18113ca72ef23bd5` |
| L3-3804 | `291e2af6255aa3e7a275165791ceb5ceaa28a65182a318a1361953bea025af25` |
| L3-41004 | `6f99a790f2876d3a8f85d8427d2c4399da38e40ea416a3797a7498abb8c8cad7` |
| L4-1805 | `a696f6b0efea5c0a99ade388c8c172d15cb16cd4ca12ad6f486cb4678a568b7c` |
| L4-2805 | `d9bc0c26a18893bd323df14ad76b1c9d3cb321bfcee4e95ce0d1f67e8ab99b75` |
| L4-3805 | `686317fd7d27e725dbd87038c724f4d9edb50d7b87d6158ed307305bda36dbc7` |
| L4-41005 | `7cf01c1d06f2c94338fa7b06cccd2e67a812e8b623d3cba4db2c4e695b0d5995` |

Put the four files of each run in `TAPES/L{level}-{seed}` and the manifests in `MANIFESTS`, as in the [replay guide](../round_screen/spectra/README.md). From the repository root:

```sh
python -B -I model/candidate_laws/unison/entropy/gate.py TAPES MANIFESTS
python -B -m pytest -q model/candidate_laws/unison/entropy
```

The first command reads all twenty inboxes and reruns the controls in about one minute. The tests use only files in the repository.

## Plan for the area side

**The surface term.** On Arc every reversal has an odd total, so m₁ = 1 and the surface contrast is ln(m₁/m₀) = −ln m₀ = 4.616 nats on the pooled count. The step to geometry is `Proofs.LogGate.calibration`: η(A₀ − A₁) = ln(m₁/m₀) for an area A_j read at fixed volume after outcome j, with calibration errors carried by `Proofs.LogGate.interval`. Since m₀ depends on which comparisons are counted, A_j has to belong to the same population, the comparisons of one ball.

**The four readers of an earlier law**, kept at commit `51beaa6b2` ([archive](https://github.com/FloatingPragma/observer-patch-holography/tree/archive-reciprocal-seam-final-2026-12-18/model/candidate_laws/reciprocal_seam_v5/research/holography/common)). None runs on Arc as written. Each imports that law's native module, charge fields, tag gates or Level 202 archive.

* `loggate/balance.py` counts eligibility and transfer of electric charge at each comparison. With R the load parity and J the reversal it becomes the reader of this folder, and `Gate.lean` applies unchanged.
* `stationarity/ceiling.py` enumerates equally weighted completions of four field words and inverts return counts. Its `Proofs.Ceiling.ceiling` applies to the gate with weights 1/m_j and gives the ceiling above. On Arc a complete journal with given opening and ballots has weight 2^−N(R=1), so journals with equal odd counts are equally weighted completions. The field words and return counts have no Arc counterpart.
* `contraction/survey.py` reads exit surveys V_n = N − 1ᵀKⁿ1 of a released tag. Arc has no tag. Its carried unit is the spare: at each odd total the spare stays or passes with probability one half, so for one spare the contacts of a version in ballot order compose to a doubly stochastic matrix. A journal ball is the set of homes within r links of a receiver, and the receiver holds their versions r versions after they are written. On it the record is the J byte of every interior and rim comparison, and `Proofs.Volume` applies to the interior block K.
* `area/aperture.py` reads the entrance flux A and the mean residence D at a rim, with A·D = N for a doubly stochastic one-step matrix (`Proofs.Aperture.residence`). On Arc A and D are the inward passes of spares at rim seams per version and the versions a spare spends inside, both in the rim journals. For one spare the identity is exact. The recorded hops test it where spares are rare. The charge-contrast probe of that reader has no Arc counterpart.

**The smallest experiment.** Take L3-1804 (1,280 homes, 220 active versions) and two journal balls of equal counted volume N. The first is the ball around home 0, which touches a five-fold corner. The second holds the same number of homes around a home far from the twelve five-fold corners, so its rim is longer. On the rim journals, split the comparisons with R = 1 by their coin J and read two area candidates in the following version: the entrance flux of spares and the number of rim seams. J is a fresh fair coin, so the difference between the readings after J = 0 and after J = 1 is the effect of the outcome. Calibrate η on the first ball and predict ln(m₁/m₀) on the second within the binomial errors. Three controls can fail. The rim-seam count cannot respond to J and fails the calibration at every gain, as `Proofs.Aperture.equal_flux` states for the old cell. The same readings taken in the version before the comparison must show no contrast. The endpoint-biased copy makes the one-spare matrix fail to be doubly stochastic, so A·D = N must fail there and hold for the law.

**The ten frames.** The theorem "A full surface obeys Einstein's equation" of the paper needs the three bounds at one event for ten observer velocities: (1,0,0,0), (5/3, ±4/3 e_i) and 3e₀ + 2e_i + 2e_j with i < j. Each frame needs the entropy contrast of a small ball at rest for that observer, its area contrast at the same proper volume and the energy density that observer assigns. Arc's homes rest on a two-dimensional screen, each with its own hand clock. A 3+1 dimensional ball and a moving observer exist only in the conditional continuation ([bulk extension](../round_screen/BULK.md), [two-channel limit](../channels/LIMIT.md)), which assumes isotropic response, the Wick prescription and regular latitude profiles. Each of the ten frames therefore needs a boost of the continued field, a proper-volume ruler and an area reader in that frame, and the stress of the continued field. The continuation supplies all of them. The gate count enters each frame only through its surface term.

**The undischarged premise.** On a journal ball of fixed counted volume, an area reader independent of the gate must give η(A₀ − A₁) = ln(m₁/m₀) with one positive η for every ball, so that the surface term −ln m_j is η times a proper area. No record of Arc supplies such a reader.
