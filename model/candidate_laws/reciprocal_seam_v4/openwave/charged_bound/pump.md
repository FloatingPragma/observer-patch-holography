# Why does the measured price rise before anything escapes?

**Most of the first increase comes from exchange signs at neighbouring contacts.** On the first count the mean price rises by .03844427. No stock can have left the thirteen launch holders. A separate reach bound uses just the launch price to guarantee some compact weight through three counts, even though the price changes.

[Local calculation](pump.py) · [Every edge](pump.json) · [Full-word and reach checks](test_pump.py) · [Separation threshold](split.md) · [Registered comparison](../../SPEC.md#switching-contacts)

Use the [same thirteen-holder release](README.md#a-measurement-on-the-guide) on the Level 202 guide from `20261203-electric-seams-v1`, radius 13,952, seed 2026120202. The manifest SHA-256 is `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The guide SHA-256 is `03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3`. Centre the supplied symmetric π/8 launch at index 1025, holder 1375516533. All links remain enrolled. The observers compare terminal readings on fresh copies at aligned continuing counts including waits. These are simulated follow-ups.

## Two different price changes

On edge e write Vₑ for the mean squared link reading divided by 108, Xₑ for 2g times the odd probability under the full exchange, g = π/4. For matching M its generator price is H_M = Σ Vₑ + Σ_{e in M} Xₑ. The mean across the seven choices is H̄ = Σ(Vₑ + Xₑ/7). All prices use phase units per matched count.

During M each active Vₑ+Xₑ is conserved separately since the exchange changes only its own link and all active endpoints are disjoint. Idle Vₑ is constant. Writing Δ for end minus start on copies with the same M,

    ΔH̄ = (6/7) Σ_active ΔVₑ + (1/7) Σ_idle ΔXₑ.

At the end of that interval changing the comparison from M to N gives a different quantity, H_N−H_M = Σ_{e in N} Xₑ − Σ_{e in M} Xₑ on the very same output. It is +.24116985 at the first switch. It can have either sign. The next switch gives −.08732611 even as H̄ rises again. These differences between generator readings do not establish an external power source.

## How local is an idle sign?

Isolate the effect of electric phases on the idle link by comparing its initial sign to the sign after just its diagonal phase. Call the resulting change Dₑ. In a two-word alternative with initial amplitudes u,v, the exchange cross term 2 Re(conj(u)v) becomes 2 Re(conj(u)v exp(−iδ)), where δ is the second electric price minus the first. Thus calibrated real and imaginary exchange quadratures on each unordered alternative and its two possible link readings suffice to infer this term. This decomposition assumes those coherent settings. A sharp intervening reading of the actual orientation could erase the cross term.

Every other link phase commutes with this sign, and the only active exchanges that can affect it share an endpoint. Therefore ΔXₑ−Dₑ vanishes on all idle edges except those adjacent to M. Retain just the active contacts touching e to reproduce its terminal sign, a comparison involving at most four holders and their link readings. The code checks this reduction separately at each affected edge. The calculation splits the idle term into the electric phase first and the remaining neighbouring effect. These contributions use this specified order.

| Count | Active field term | Idle phase term | Neighbour term | ΔH̄ | Probability outside launch |
|---|---:|---:|---:|---:|---:|
| 1 | .00206813 | −.00011502 | .03649116 | .03844427 | 0 |
| 2 | .00320517 | −.00048501 | .04156666 | .04428682 | .04141750 |
| 4 | .00155011 | −.00116954 | .01603296 | .01641353 | .04141750 |
| 7 | 0 | −.00100906 | 0 | −.00100906 | .04141750 |

For instance at the first stop the idle link 1024–1025 has ΔX = .0943764. Its own phase accounts for .0012685. Only its neighbour 1023–1024 acted. At count seven no exchange touches the occupied region, yet the electric phases still change the signs. The [receipt](pump.json) indexes links by their left endpoint and records unscaled contributions before applying the 1/7 weight.

At count one the active edges inside the launch start at 1019, 1023 and 1030. Neither exit can fire. Omitting both outward link contributions from the price difference still leaves +.03250319. This subtraction is a check on attribution only. At count two both exits become active. The calculation retains all outside amplitudes and compares one and three extra vacant holders beyond the entire first-sweep cone. Results agree within 2 × 10⁻¹¹ and reproduce the [longer replay](split.json). The initial compression used to choose the amplitudes has no role as a projection during flight.

## A consequence for the first three stops

Use any preparation on indices 1019–1031 with the same four tags, charge convention, zero exterior and actual order. For each initial set of occupied positions, advance the left extreme outward whenever its outward edge is active and do likewise on the right. These two limits bound all possible descendants. Let Bₜ identify the initial sets whose largest possible diameter at count t stays below seven. The [independent enumeration](test_pump.py) checks the extremal distances by expanding every allowed exchange on all 715 initial sets through count four.

Write Pₜ for the probability of finding all four within some seven holders at count t. Every vector supported in Bₜ evolves entirely into the compact subspace. Unitarity keeps its image orthogonal to the image of its initial complement. Projecting that complement onto the compact subspace preserves this orthogonality. Consequently Pₜ ≥ Pr(Bₜ) even for coherent launches, with no initial measurement of position.

On the launch take the [same graph comparison](split.md#an-independent-bracket-on-the-price), keeping positions explicit and summing positive names in squared norm. Its 2,860 rows are four choices of lower rank per set of positions. Include one diagonal exit for each occupied launch endpoint. Each internal edge moves one stock into a vacancy or exchanges the lower with an adjacent colour. The reverse triangle inequality bounds H̄₀ below by the diagonal electric term plus π/28 times this graph Laplacian with exits. Add .30 on Bₜ and use the integer positivity check below.

| Count t | Protected rows | Strict lower bound on H̄₀ + .30 Pₜ | Implied Pₜ at H̄₀ = .17804933 | Direct Pₜ |
|---|---:|---:|---:|---:|
| 1 | 540 | .2080 | > .09983 | .828789 |
| 2 | 256 | .1813 | > .01083 | .808809 |
| 3 | 180 | .1810 | > .00983 | .790537 |

The stated input rounds the measured launch price upward. An additional .001 of error weakens each lower bound on Pₜ by .001/.30. A wholly separated output at count three requires zero initial support in B₃. On that restricted matrix H̄₀ alone exceeds .1831. The first three comparisons therefore follow from the launch reading and finite dynamics even if the subsequent signs are unavailable.

Multiply by 270000, using 30280 as a lower integer coefficient for the Laplacian. Subtract the claimed bound and verify strict positivity after diagonal scaling with a positive integer vector, as in the [split proof](split.md#a-test-that-works-through-the-switches). Numerical solves only propose the scaling. The absolute row sums stay below 10⁷ and the vector entries below 10¹⁰. At count four the complement of B₄ already admits a symmetric trial of price .17339905, certified below .174 with integer amplitudes and π/28 < 11/98. This limits the reach argument. That trial can still have compact outcomes. The [independent signed score](split.md#a-test-that-works-through-the-switches) continues to certify positive compact weight from new records at later counts.

The result concerns a screened quartet on a prescribed aperture. It supplies neither a conserved energy through all switches nor the probability of remaining together in a continuously observed trajectory. No identification or rest energy of a baryon follows.

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.charged_bound
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m "$m.pump"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pump"
~~~
