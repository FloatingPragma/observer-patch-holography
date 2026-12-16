# Through a weighed pulse in both directions

**A colour-3 transmission measures the conserved quadrature of the signed source.** A finite correction uses only end-of-flight readings on the part of each path the pilot has yet to pass. This supplies an alternative to the coherent bypass in [the response action](mark_limit.md). The first reception still takes exactly one write per link.

[Means](mark_crossing.json) · [Calculation](mark_crossing.py) · [Checks](test_mark_crossing.py) · [Earlier single packet](../row_27/probe_change.md)

## 2a · A pulse and a separate pilot

Use the [signed E,D launches](signed_marks.py) at unit load. The supporting preparations, clocks and phase references are supplied. Each path has 3,088 holders, background 1 and at most one 2. Colours 1,2,3 have equal charges, with the fixed compensating exterior and zero internal electric readings. At the centre sweep, just before A, the two indicated senders are blank and bracket the entire packet. For the wide N=160 control they are 1538 and 1549 on each path. Use fresh trials for each direction and setting. The same holder counts continuing writes including waits. All cones fit before the walls.

On a probed path a sender applies exp(−iσπX/4), σ=±1, where X exchanges 1 and 3 and annihilates 2. After d writes, d links towards the packet, read X or Y with Y|1⟩=i|3⟩, Y|3⟩=−i|1⟩, retaining zeros. Use the signed half-difference Δ. The reported complex comparison is iΔ(X+iY). For E and D together measure products using independent choices and a difference on each side. A sign or product in this prescription always denotes an ensemble mean.

Write a=(1−i)/2, c=(1+i)/2. Divide each probed leg by the blank transmission cᵈ and call the resulting comparisons R₊ and R₋. For D1538 to D1550 the **raw** comparison changes from −.015625 to −.01515874+.00022303i. A real efficiency alone cannot give the imaginary part. Absolute error below .00011 per imaginary reading separates the two here. Reversing just the sign of the 2,3 joint-turn matrix in a changed-law control gives −.01347214−.00022303i with the same blank and unprobed weight. This control changes the corrected quadrature from +12.45007 to −27.22124.

## What is transmitted?

Set the rightward sender at 0. On the one-2 sector let Uⱼ denote j ordinary writes. A 3 can reach d in d writes only by taking every forward exchange. Factoring out cᵈ leaves the same turns on the 2 except for a **full swap** at each traversed contact. Call this map V. The 3 has probability 2⁻ᵈ⁻¹ there, zero earlier, and the complex comparison after blank division reads U_d†V on the allowed inputs. This follows by interference with the branch that launched no 3.

For any column x supported strictly to the right of the sender put u=U_d x. The amplitudes of Vx are

    i<d      (U_{d−1} x)ᵢ₊₁
    i=d      0
    i>d      uᵢ .

Indeed the traversed contact sends the next free amplitude one site back. Behind it, shifting a site switches the matching. Induction gives the first line, starting with the vacant half-line. Ahead of it nothing has changed.

Use a separate end reading L₊ on an unprobed path, with quadratic form

    Σᵢ≥d conjugate(uᵢ) (U_{d−1} x)ᵢ₊₁ − Σᵢ>d |uᵢ|².

Obtain the earlier amplitude in this formula by the adjoint of the last matching on the final readings. Explicitly, for j=i+1 it is c uⱼ + a u_partner(j). Thus L needs only populations and complex coherences of 2 at separation at most two. Measure them by colour counts and products of the real and imaginary 1,2 exchange signs, since conjugate(uᵢ)uⱼ is the expectation of |2⟩⟨1| at i times |1⟩⟨2| at j for i≠j. No intermediate measurement or physical reversal is needed. Reflect for L₋.

Let S₊x have entries xᵢ₊₁, S₋ its inverse, and A,B be the matching turns, F=BA. Each corrected R±+L± reads S±B† because U_d S± B†=S± U_{d−1}. This is an identity of forms compressed to the launch window. On the one-mark sector S₊+S₋ is the sum of the two matching permutations. Expanding A and B gives

    S₊ + S₋ = (1−i) B + (1+i) A†,
    Q = i I + (R₊+R₋+L₊+L₋)/(1+i) = F†.

The second equality also holds on the blank, where R=1 and L=0. All operations in the comparison preserve the number of 2s up to terminal readout. Linearity extends it to entangled E,D launches. Expand Q_E Q_D and measure each product on the same launch, including mixed R,L choices. The [receipt](mark_crossing.json) keeps complex pairs before dividing each pilot by cᵈ. The tests reconstruct the result from these means. Multiplying separate marginal means would lose the joint information.

## 2b · Which source weight and which flight?

With measured blank probability p₀ at unit load, the comparison N Im⟨Q_E Q_D⟩/p₀ equals the conserved sweep price M_N of [the signed preparation](mark_limit.md). The identity involving the ordered sweep uses the registered phase convention. The separate sign estimate uses agreement probabilities on fresh copies.

| N | Width | d | Pilots alone, omit L | Corrected | Signs |
|---:|---:|---:|---:|---:|---:|
| 160 | 1/80 | 12 | 3.72624 | 12.45007 | 12.45007 |
| 160 | 1/80 | 40 | 12.44980 | 12.45007 | 12.45007 |
| 960 | 1/80 | 60 | 25.38883 | 27.62439 | 27.62439 |
| 960 | 1/80 | 160 | 27.62439 | 27.62439 | 27.62439 |
| 960 | 1/160 | 60 | 50.86668 | 51.12568 | 51.12568 |

Long flights are costly. A joint pilot divides the complex mean by a factor of magnitude 2⁻ᵈ, already below 10⁻⁴⁸ at d=160. These are simulated expectations without a counting-precision claim. The finite correction matters for short flights.

For these symmetric preparations the [static weight](sky_clock.md) is the centre label times M_N. Shifting the launch and both appointments together by ±1/32 leaves every transmission unchanged by translation of the relative sweep powers. Thus their raw ratio is one. The calibrated labels 15/32 and 17/32 restore the measured energy ratio 17/15. This is a check of source and exchange action. It supplies no independent change of elapsed time, no surveyed areal radii and no conversion to the [crossed-tag gravity comparison](crossed_tags.md). A physical retiming or bearing response on the weighed release remains to be established.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.mark_crossing` from the research repository root.
