# Two boundary comparisons predict a fourfold change in mean pull

**The observers can dispense with a separate map of radial lengths.** Compare whole boundaries at fixed proper volume in two frames. One signed average per band tests the required entropy balance. If both tests pass, the vacuum-subtracted inward acceleration averaged over the nearer releases is four times the average over the farther ones. No velocity derivative, trajectory fit or assumption of a stationary exterior enters the calculation.

[Calculation](paired_surveys.py) · [Values](paired_surveys.json) · [Checks and rational bounds](test_paired_surveys.py) · [Moving shell identity](moving_shell.md) · [Same pulse](moving_pulse.md)

## What C, M and D compare

D independently weighs one of the two compact pulses. C uses the resting frame. M passes C at τ=−.10 with b=sinh(rapidity)=3/8, or speed 3/√73. All values use the unit de Sitter reference. C and M survey copies of the same preparation. At each specified frame and central event compare the weighted reading at the selected aperture to that at radius .40 **in the same frame at that event**. The subtraction removes even a time-dependent offset in the weighted reading. It does not remove changes in its gain.

Use the notation of the [moving comparison](moving_shell.md). The pulse predicts W=r δS/(2q). The survey measures V=−r δArea|fixed volume/(2q), independently. Call the signed average below L. Each band gets one test

    L[W−ηV] = 0.

The material and geometry enter through separate observations. A theorem proving the required balance on this same family also suffices. Matching the overall source twice or choosing η to make an average vanish would fail the independent calibration requirement.

| M's apertures | Effective squared radius J/k | Predicted η L[V], wide | Predicted η times mean inward change, wide | Narrow |
|---|---:|---:|---:|---:|
| .20 to .24 | .04989658 | .01017584 | 71.15801 | 142.31602 |
| .40 to .48 | .19958633 | .05245806 | 17.78950 | 35.57901 |

The table gives **conditional first derivatives** in the proposed geometry. The two means refer to the release distribution below. A positive change can reduce an outward vacuum acceleration. Two matching averages leave other force profiles possible. The [pointwise argument](moving_shell.md#what-would-close-the-implication) uses a family of apertures and velocities.

## How to choose the trials before changing the source

In each band [u,v] put z=(2r−u−v)/(v−u), f=(1−z²)²(1+αz). With the positive kernel K of the moving comparison let k=K[f] and J=K[f x²]. Here x=rs is the release radius. Use α=0 nearby. Choose the outer α by the linear equation J_far k_near=4 J_near k_far. Only the reference geometry enters. The solution is about −.059223. Existence inside (−1,1) follows by bounding both endpoint choices with rational arithmetic. The test integrates f and 1−w² exactly on 64×64 tiles, enclosing the other factors by monotone bounds and integer square roots. The signs differ. The two release bands are disjoint.

A release comparison samples with probability measure proportional to the kernel of K times f x². It reports the inward change −δa. Under this release distribution J/k is the harmonic mean of x². The mean inward change is K[f Dᵣ]/J since Dᵣ=−x²δa. We show below that

    L[V] = K[f Dᵣ],        L[W] = k E/4.

Thus the predicted mean is E k/(4ηJ) and the ratio is four. An acceleration independent of radius and epoch would instead give equal means. The [alternative clock](moving_shell.md#the-shortest-test) with unchanged resting volumes gives scaled means 2J/k−1 instead of 1 for the unit-amplitude test. These distinctions concern observer records on a specified metric. They give no preference to a metric until an actual premise is measured.

## Why only boundary readings appear

For any regional reading A let A_b(r) use M's centre and A₀(t,x) use the resting centre at time t. Subtract the reference at .40 as above. Use q²=1−r², B=b², s²=1+Bw², Q=1−r²s² and t=τ+atanh(brw/q). Define

    j = w/(r q²),       h = B²w²(1−w²)/s²,
    m = [s²−(1+B)r²+h] f + r h f′/2,       d = −q/(2s Q^(3/2)),
    β = ∂ᵣ(dm) − ∂_w(jdm).

All the weights are computed on the reference. The measured combination is

    L[A] = −∫ f′ A_b dr − ∫∫ β A₀ dw dr − ∫ [jdm A₀]_{w=−1}^{1} dr.

In the last term sample both axial directions. Omitting them fails the controls. This formula can be evaluated as one randomized comparison, selecting settings with probability proportional to absolute weight and multiplying the answer by the sign and total absolute weight.

**Derivation.** Weight the radial derivative in (2) of the [moving shell proof](moving_shell.md#a-finite-velocity-supplies-the-other-measurement) by f. Integrate the moving derivative and the rim derivative in P by parts. The full radial contribution, including K[2x³p f], becomes

    C_f = −∫∫ 2πr² m p/(qQ) dw dr
        = −∫∫ dm (∂ᵣ−j∂_w) V₀ dw dr.

The second equality uses p=−√Q ∂ₓV₀/(4πx²) at fixed t and ∂ₓ=(q²s/Q)(∂ᵣ−j∂_w). Integrate by parts once more. Both f and f′ vanish at the two radial ends. The polar terms survive. Subtracting C_f gives exactly L[V]. The fixed-epoch reference subtractions have zero derivative in the relevant direction. For W the [pulse calculation](moving_pulse.md) gives the same radial differences as the unit response times E/4, so L[W]=k E/4. This is an evaluation of the predicted source term. It does not impose that geometry on the surveyed areas.

## Domain and precision

The moving and resting comparisons fit inside the same prepared region. At each tilted mark the two tips of the resting comparison are exp(t±atanh x)/2. Their logarithmic derivatives in w are br(q±bw/s)/Q>0. The polar limits agree with the moving tip bounds. Over the full interval [.20,.48] the past tips lie in (.208,.394) and future tips in (.5205,.982). Resting central epochs lie in (−.309,.109), so .40 works as a reference throughout. The larger boost has flat normal N⁰+|N¹|<1.55. The margin permits a .0004 enlargement of each flat waist for the [same thermal restriction argument](moving_pulse.md#a-common-domain-with-room-to-move). The tests check the corners by intervals and independently propagate both widths at the four moving endpoints.

For the published 40-node quadrature per variable, an absolute error e in each **paired** balance gives a worst-case error in η L[V]/k of approximately 1454e near and 284e far by summing absolute weights. Errors on each raw reading cost up to twice as much. At b=.2 the analogous gains are about 4916 and 962. The larger velocity lowers this cost. The exact integral requires sampling uncertainty or a separate quadrature bound for the physical responses. The tests compare two orders on the known pulses and integrate an independent changing geometry against its direct release prediction. They give no numerical error allowance for an unknown geometry.

**Open premise.** No v4 area register on these proper volumes or independent physical η is established. Use one common matter calibration and prove that changing the volume-matched cuts preserves the quoted regional entropy slope. An entropy ceiling without attainment on this path cannot settle either comparison.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.paired_surveys"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_paired_surveys"
~~~
