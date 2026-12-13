# Can a writer change a second visitor’s price without changing the line?

**Yes.** A colour crossing 100–103 changes how much another visitor pays, even though the transfer frequency and every sharp-launch transfer probability stay fixed. Recording which way the first charge went removes the induced price. Free v4 motion produces the response after one write. One charged transition accounts for its entire scale dependence in this test.

## Records and controls

Use the [Level 3 bridge](../../../reciprocal_seam/openwave/row_23/stationary_bridge/README.md) from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Only wiring and the original opening are archival. These are calculated follow-ups.

Start a double at 100 opposite a vacancy at 103. Put colours at 101, 152 and 0–3, a lower at 102 and neutral uppers elsewhere. In particular 120 holds an upper, keeping the earlier 100–120 service quiet. Both collar outcomes give the same signed pair on 100–103. Only this bridge runs [free exchange](../../SPEC.md). Hold the exterior fixed apart from the probe operations.

* The writer either leaves 101 untouched or transfers its colour once to 120, returning both bridge stocks to their holders. The link changes from (−2,1) to (−1,2) in thirds, indexed by the lower at 100 or 103.
* At a common deadline of 64 matched holder records the reader stages 102 and 152 for the terminal bridge swap. It costs ((E−4)²−E²)/18. Divide the change in mean price by the immediate change −4/9. Every outcome counts. The supplied booked swaps have no extra dwell. Staging, holding and controller costs are separate.
* The writer acts k records before the deadline. No interventions follow until detection. The writer’s random age has probabilities (1−r)rᵏ, with all ages above 64 assigned to 64. Its scale u=(1−r)/r is the reciprocal uncapped mean age. Use fresh copies.

## Predict the price from address records alone

Removing the common phase gives −gX ± dZ with g=π/4, d=1/72 and Z positive at 100. Put w²=g²+d². Either sign gives sharp transfer pₖ=(g sin(kw)/w)². On separate launches measure p₁,p₂. Infer C=p₂/(2p₁)−1=cos(2w), and η=2p₁/(1−C)=g²/w². Check p₃ independently.

Before starting the 64 records mix strict releases aged 0,1,2 with probabilities h,1−2h,h where h=1/(2−2C). These cancel the oscillatory part. The strict minus sign puts the initial Bloch vector along −X. Projection onto the first rotation axis gives (−η,0,z), with measured location imbalance z=.017678354. Rotation about the second axis (−g,0,−d)/w then reduces the imbalance by 2zη(1−cos(2kw)). Thus the predicted gain is

    G(k) = 1 + 3zη(1−cos(2kw)).

Copying the location at birth gives the equal incoherent mixture and G=1. Reversing the birth sign as a control gives 2−G. Summing the geometric series predicts the retained fraction of the long-window excess 3zη=.053018483,

    (2+u)(1−C) / (u²+2(1−C)(1+u)).

It halves at u=√(2−2C)=1.414387. The tail changes gains by less than 10⁻¹² here. The held expected gains at u=.5, 1.4, 1.44 and 3 are **1.040784, 1.026668, 1.026231 and 1.015596**.

## What would distinguish another mechanism?

One count of exposure gives 1.053032. The same mean from ages 0 and 4 in a 3:1 mix gives 1.000000006. Conversely the three weights above on ages 0–2 and 1–3 give identical gains 1.053018 despite different means. Both cancel the measured line. A nonlinear reader adding the product of two independent excesses at the same age separates those packets by .002810. An absolute gain error below .001 per packet resolves this control.

This is a signed polarization response of the prepared pair. Its calibrated line predicts every activation distribution. There is no independent spatial onset or residual evidence of a running coupling. Every v4 swap and diagonal phase preserves label counts, so this release cannot visit an extra pair sector even virtually. An additional charged transition within fixed inventory could be tested first on three holders. Virtual creation would require a new coherent connection between inventories. No such rule is added here.

From the research root, omit `--mounted` for the deposited chart.

~~~sh
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.research.scale.test_scale --mounted
.venv/bin/python -B -m pytest -p no:cacheprovider -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/research/scale
~~~

## Does a second charged line survive?

**Yes.** The [three-holder test](test_second.py) also releases the upper at 120. Make 152 the writer’s neutral seat and move its former colour to 4 for balance. Keep the signed strict launch with initial bridge reading −3. One cycle now uses 100–120 then 100–103, priorities 13 and 24. At the terminal appointment after 12 cycles, stage an upper from 100 or 120 against the lower from 102. Every address counts. The bridge price is (9−6E)/18 and the immediate change is −1/3.

On sharp copies in each writer setting, start the lower at 103 and measure its return probabilities p₀ through p₆. Three possible locations give at most three phase differences. The second difference 2pₙ−pₙ₋₁−pₙ₊₁ removes the constant, taking p₋₁=p₁. Convert the six cosine moments to ordinary power moments of cos ω. The shifted and unshifted three-by-three moment matrices have the same Vandermonde factors, so their generalized eigenvalues give the three cosines. The written contact gives **.879931, 1.409043 and 2.288974 radians per cycle**.

Cancel a line ω by randomizing the age over 0,m,2m with weights h,1−2h,h, where m=⌈π/(2ω)⌉ and h=1/(2−2cos(mω)). Add independent delays to cancel several lines. First cancel all unwritten lines to prepare a stationary source. Then cancel the lowest and highest written lines in the writer’s activation times. Shifting that distribution by 0, 1 and 2 cycles gives gains **1.061385, 1.064364 and 1.062741**. The middle shift beats an equal mix of the others by .002300 at identical mean age. Independent two-address rotations predict every price before reading it.

Cancelling all three gives 1.061622 at each shift. The nonlinear control above separates the matched means by .000127. This is an exact three-word spectral restriction on a linear terminal mean at fixed cycle phase. A residual would challenge the restriction or its preparation and reader assumptions. No additional interaction is required here.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.research.scale.test_second --mounted
