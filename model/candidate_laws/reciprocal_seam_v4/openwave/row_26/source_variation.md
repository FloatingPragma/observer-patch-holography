# Which local change of action sees the colour entropy?

**The second visit gives the missing entropy derivative if the two outer holders first tag the same colour with opposite phases.** Either tag alone gives zero *change* on these drives. There is also an exact obstruction to using any smooth untagged sequence of pair exposures confined to the triple as its source.

[Predictions](source_variation.json) · [Calculation](source_variation.py) · [Checks](test_source_variation.py) · [Independent source settings](matched_sources.md)

## 2a · One price at G or B

Use the [nine continuing observers](nested_screen.md), Level 202 radius 3000, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Use fresh copies of the same two-parameter singlet preparation, electric exterior and aligned continuing records including waits. These are simulated follow-ups.

Order each group from sender through middle to receiver, H–G–I or F–B–A. Before DG tag the singleton name of the [two-class register](class_screen.md) with +i at the first site and −i at the last. Three and nine [phase bookings](../row_27/singlet_phase.md) suffice. They commute through the preceding visits because these sites wait. The apparatus supplies the launches, aligned axis, phase control and odd detector. The tags can leave the singlet. Use them on diagnostic copies only.

On record 3 at GI, or 5 at AB, ask whether the active pair is odd. Call its probability p₊. The visit preserves this answer. Include every outcome. Equivalently on separate copies use one minus twice the match rate in [four equally likely common bases](one_visit.md), with that fuller detector supplied. Reverse both phases for p₋ and let R=(p₊−p₋)/2. On the matched plane p₊=1/3+R. For the four pairs of settings in [the earlier test](matched_sources.json), high minus low gives

| Preparation | GI change in p₊ | AB change in p₊ |
|---|---:|---:|
| Same | +.00060181 | +.00060181 |
| Opposite | +.00027772 | −.00027772 |
| Only GHI | +.00038005 | 0 |
| Only BFA | 0 | +.00103140 |

Reversal negates the changes. Equal +i tags or just the first +i tag give zero change. Absolute errors below .00013 per probability resolve the nonzero signs. No archive precision is assumed. On separate copies the [one-ray flip](../row_27/singlet_tag.md) at the first site alone predicts a pass at the last with probability 1/3−R, a different readout.

## The identity applies beyond the matched plane

Let X and Y be the first and second swaps, P and Q their odd projectors, C the sum of all three odd probabilities and w the [switch frequency](price_noise.md). Use the untagged triple immediately before its first internal visit. For **every** common-colour-invariant input,
\[
 R=-1/30-C/10+3w/10,\qquad 1/3+R=p_+ +(\langle Y\rangle-1/3)/8.
\]
Here Y on the right is measured on the untagged input before either turn. To check, let T=(I+iX)/(1+i) and L implement the phase pair. The effect for p₊ is L†T†QTL. Its traces on I,X,Y,XYX,XY,YX are 9,3,0,3,−1,−1. Reversal changes only the final two to +1,+1. These permutations span the invariant inputs, including complex cycle coherences. Substitute the effect (2I−XY−YX)/4 for w.

For the unresolved colour entropy of the class register this gives
\[
 \boxed{Z_{\rm class}=\ln2\,(1-C/3)+\ln3\,(1/3+R).}
\]
Indeed the two coefficients take values (1,3/10), (0,0), (1/2,3/8) on the symmetric, alternating and mixed sectors. The test checks both against the separate three-name count rule. In particular on the matched drives the untagged pair marginals are fixed. The trit coefficient is the **actual tagged odd frequency**. For the original triple at its uniform reference,
\[
 -dS_{\rm class}=dZ_{\rm class}=\ln3\,dp_+
       =\frac{2\ln3}{\pi}\,d\langle H_{\rm second}\rangle_+ .
\]
The last equality uses the registered exchange price in radians. It is the local exposure derivative since \(iU^\dagger\partial_a U=H\) for \(U=\exp(-iaH)\). The sign measurement uses the ordinary full exposure. The common electric contribution and the first tagged price have zero preparation derivative. Thus the price change across the selected switch gives the same derivative on unmeasured copies. Reading the first parity on that same trial would remove the interfering term. No measured work of preparing tags or running the switch controller is included.

## Why adjusting only the local clocks fails

On the unchanged matched family the input is scalar within each of the three sectors. Their probability changes are −2dw/3, −2dw/3, 4dw/3. For any product U of local pair turns with arbitrary exposures on these three holders, write s and a for its symmetric and alternating phases and M for its two-dimensional mixed block. Then det M=sa. Each odd projector has eigenvalues 0,1 and (0,1) in those blocks. The relation therefore holds for each factor, for scalars and for their products. Differentiating gives tr H_mixed=H_sym+H_alt for the action derivative \(H=iU^\dagger dU\). The measured changes above annihilate its expectation **at any depth**, including noncommuting turns. A separately supplied phase on the mixed block alone evades this restriction. In the actual nine-holder schedule even arbitrary exposure changes to first order at the native settings miss the source, since the derivative sums untagged pair prices at their own visits and all these means stay fixed.

## 2b · A sign and a lower bound on the physical scale

There is a sharper test of interpreting this price as stress. For arbitrary phases α,β on the same singleton axis and the matched drives,
\[
 J=\frac{dp}{dw}=\frac3{20}[\sin\alpha-\sin\beta+\sin(\beta-\alpha)],
 \qquad |J|\le 9\sqrt3/40.
\]
The test evaluates all nine Laurent coefficients exactly by tracing the second effect against the density derivative. At an extremum on the angle torus all three cosines agree. The nonzero extrema occur at opposite thirds of a turn, realizable by four and eight bookings. The bound also covers any preparation-independent lottery over these angles.

In the [leading flat ball comparison](regional_scale.md), assume c=ℏ=1 and test the hypothesis that the total energy derivative is exactly the second tagged price derivative divided by the fixed proper exposure T. Assume a nonnegative normalized spatial profile for that derivative, with no extra rim term. The modular weight π(ℓ²−r²)/ℓ inside radius ℓ is nonnegative. Since the logical entropy derivative is −(3 ln3/10)dw, the + setting has the **wrong sign**. For uniform density the mean kernel is 2πℓ/5, so the reverse setting requires ℓ/T=5 ln3/π²≈.55656. Even selecting the most favourable tags requires ℓ/T≥20 ln3/(3√3 π²)≈.42844 for a uniform profile, or ≥.17137 for arbitrary such profiles by the maximum kernel πℓ. A free gain, changing proper duration, signed distributions, curvature corrections or other stress terms need their own tests. No measured physical principle here selects the reversed probe.

**What the action has yet to predict.** The tagged probe and the entropy comparison agree with one fixed conversion on both independent changes. They measure a material susceptibility. If the same volumes are independently held fixed and the class register is physical, stationarity requires \(\eta\,dA=\ln3\,dp_+\) on each whole boundary. A survey giving zero on either nonzero row would exclude that identification at every finite positive η. Neither tags nor untagged duration derivatives supply proper areas or the strength of gravity. A [common rim survey](rim_balance.md) would compare the required areas and volumes independently.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.source_variation` to regenerate the exact table.
