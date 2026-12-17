# Can two exchange responses measure a light pencil?

**2a · The measured comparison.** Observer 0's central histories predict **3,300 of 3,300** new detector probabilities on the same 33 preparations as the [entropy test](../README.md). Five early exchange choices produce five independent later responses, even if C alone reads them.

**2b · Geometry.** The responses cannot all be carried by the displacement and slope of one transverse light pencil. Independently, two candidate angular determinants fail a common-volume test. Whatever single first-order volume calibration is used, there is a two-sided change preserving both that volume and the measured entropy for which at least one candidate determinant changes fractionally by more than **1.14 per unit variation**. The first law gave a positive source calibration. This instrument supplies no independent proper-area calibration.

[Raw counts](counts.json) · [Results and hashes](receipt.json) · [Exact calculation](pulse.py) · [Sector and geometric controls](test_pulse.py) · [Finite identities](Pulse.lean)

## An active directional test

Use the [Level 202 registration](../../sites.json) of job `20261216-v5-r13952-02`, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. In order the guide is 1597151115, L=1597151113, C=1597151118 (observer 0), R=1597151119, 1597151117. The archive fixes the appointments. Use the [recorded neutral openings](../../phase.py), empty C, fixed zero links and continuing returns in order from left to right. All detector trials here are **simulated follow-ups**. Each uses one early intervention and one terminal measurement on its own copy. Keep the earlier reports. There is no intermediate position measurement.

After an ordinary return, pause the guide for a book of three extra contacts. Use the outer enrolled edge of the indicated arm. The plus copy activates one comparison and parks two. The minus copy activates all three. Other homes wait. These isolated activations and waits are a supplied schedule. On this neutral sector the parked generator vanishes. Resume the same return order. The return number labels the ordinary records. It excludes the marked extra contacts. No equality of proper times is inferred.

For the stock exchange $S$ on the marked pair, write $U(\theta)=e^{-i\theta(I-S)}$. For any fixed later detector and all input records, the terminal probability $p(\theta)$ is affine in $\cos(2\theta)$ and $\sin(2\theta)$ since $S^2=I$. Thus a **signed response** comes from two native comparisons
$$
 p'(0)=p(\pi/4)-p(3\pi/4).
$$
This is a derivative in the specified exchange convention. No continuous pulse dial or phase probe is required.

The five pulse columns are R1, L2, R2, L3, R3. Here R1 means a pulse on the right outer edge after return 1, distinct from an opening at the spare called R1 in the preparation menu. One output bank reads near occupations L4, R4, L5, R5, L6. Another reads C at returns 4, 5, 7, 8, 9. Denote the resulting ten-by-five gain matrix by $K$.

We explored short pulse and stop windows with the model before choosing these minors. This is a sensitivity test of those settings. The new responses use fresh binomial cohorts. Observer 0's [original 48 unpulsed readings](../../primary_train.json) per preparation and new pulse calibration on the 25 training pairs predict both signs of all 50 entries on each of 33 withheld pairs. The [same inverse](../../decoder.py) receives no withheld pulse outcomes. The largest error is 0.00006115, within the corresponding propagated allowances. All 5,800 new probabilities and 2,784 original central probabilities are also checked against exact Gaussian integer propagation. A separate test uses [the sector generators](../../../../../base/release.py), explicit primary spectator traces and the derivative of the exchange instead of two different pulse lengths.

## A test independent of the clock rate

An isolated transverse [Jacobi equation](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex#L10647) conveys two displacement components and two slopes through a cut after all pulses and before all stops. If each pulse couples only through that one pencil, the response matrix factors into a map from the five inputs to four numbers at the cut and a map from those four to the later signals. Any unknown linear coupling, detector gain, change of transverse axes, ordered parameter values or choice of the tidal matrix still gives rank at most four. This argument tests a *single* ray family at fixed preparation, with no additional pulse-dependent medium, clock, source or detector memory.

Every preparation gives **rank five** in both separate banks. A five-by-five minor is minimal for this rank test. The calculation certifies the exact ranks rationally. For a measured block $M$, any entrywise uncertainty $\delta<1/(5\|M^{-1}\|_\infty)$ preserves invertibility by the geometric series. The inverse is computed on the integer count differences. With $2^{36}$ copies per probability, allow $0.000012$ per proportion and twice that per gain. The smallest extra margins over all 33 are 0.00015808 in the arms and 0.00006890 at C. The simultaneous Hoeffding risk is below 0.000102 for up to 20,000 probabilities, conditional on independent copies within each cohort. The control uses free null transport $(b-a)I$ with arbitrary constant mixing and unequal detector gains. It has rank four with both angular minors nonzero. One extra independent response raises the rank to five.

This excludes interpreting the complete gain record directly as the propagation of one transverse perturbation. A ray plus scattered field, separate beams, pulses changing the geometry itself, or extra time and brightness responses can evade the rank limit.

## Can the determinants alone pass the area test?

Take the same fourth-return pair L4,R4. Extract its two-by-two transfers $H_2,H_3$ from the paired L,R pulses at returns 2 and 3. Both determinants are nonzero at the reference. For this test grant that the two pulse pairs and two detected channels provide transverse coordinates. Ask whether each $|\det H_j|$ could track the area of the **same fixed-volume region**, up to its own unknown, nonzero local calibration. These are determinants of mean gains. An average of per-copy areas would require another instrument.

Use the two-sided primary mixtures at the [equal P/R reference](../README.md). In order PP, PR, RP, RR, start with four weights $1/4$ and vary by $x(1,1,-1,-1)/2+y(1,-1,1,-1)/2+z(1,-1,-1,1)$. Both signs of every sufficiently small change are legal. The fine-arm entropy and measured near-contact energy slopes are proportional to $x+y$. The correlated change $z$ preserves the two marginal preparations. On the entropy-preserving plane write $(x,y,z)=(u/\sqrt2,-u/\sqrt2,v)$. The norm is the Euclidean norm of these three variation coefficients.

Form the two rows of $M$ by differentiating $\log|\det H_j|$ there. The means of the four sharp preparations mix linearly. For a two-by-two transfer the derivative of the determinant is $\operatorname{tr}(\operatorname{adj} H_j\,\delta H_j)$. Fixed input and output frame matrices cancel from the logarithmic derivative. The rows are approximately
$$
 M=\begin{pmatrix}
 -7.67 & 10.84\\
 -1.95 & -0.18
 \end{pmatrix}.
$$
Before normalization, in coordinates $(x,-x,z)$ the determinant of the two determinant-gradient rows is exactly $-2622185357067/36028797018963968$. The calculation also propagates the signed count intervals with 160-bit ball arithmetic.

By the [common-volume argument](../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3991), any one common volume differential leaves a unit vector $w$ on that plane with zero volume variation. On this change both the entropy derivative and the volume derivative vanish. Fixed-volume stationarity with nonzero area gain forces both proposed area derivatives to vanish. In fact
$$
 \|Mw\|_\infty \ \ge\ \frac{|\det M|}{\sqrt2\,\|M\|_F}\ >\ 1.14 .
$$
The bound follows from the two singular values. The measured intervals alone suffice. This test permits independent nonzero calibrations of the two determinants. It disallows interpreting **both** as that same stationary area, even if a scalar volume is left free. One such gradient alone can always be absorbed in a freely chosen volume row. A change of lapse or source-dependent detector calibration, a different volume for each window, or different areas on different shells changes the test.

## One extra comparison in a specified extension

There is a concrete ambiguity even after allowing just one extra response. Put $U=K_{:,1}$, the first pulse column. Grant the auxiliary hypothesis that this pulse carries only a scalar disturbance. Normalize its strength to one. With the other four unknown scalar strengths $v_j$, subtract $U v^\top$ where $v_1=1$. Every such subtraction leaves exactly four independent columns. **Rank alone** cannot identify any of the coefficients. No assertion is made that every residual four-dimensional response solves a Jacobi equation.

For an angular pair $H$, let $u$ be the two fourth-return entries of $U$, $b$ the corresponding pair of strengths and $w=H^{-1}u$. Its corrected determinant is
$$
 \det(H-u b^\top)=\det H\,(1-b^\top w).
$$
The reference and all 33 exact panels have invertible $H_2,H_3$ and nonzero $u$. The replay constructs two decompositions of **the same ten-output record** multiplying the two determinants by $(1/2,3/2)$ and by $(3/2,1/2)$, respectively. Choose $b=(1-r)w/(w^\top w)$ for any desired multiplier $r$. These are alternative factorizations on each preparation. A fixed law relating the scalar strengths across preparations is additional evidence.

A minimal external comparison in this one-scalar model is an independently calibrated monitor of the extra disturbance, insensitive to the transverse displacement and slope. Normalize it with the first pulse. Read its signed response to the combination $w_1 L+w_2 R$ on matched copies. This single scalar $b^\top w$ per pair removes the entire determinant ambiguity. At the reference the weights for return 2 are $(1899663,1222366)/187001$. At return 3 they are $(-4891/4086,-18629783/90206622)$. Zero additional readings leave both signs of the correction possible. No such selective monitor has been identified here. Physical transverse angle and length calibrations, common volume and a transfer from this cut to a proper ball are still required even after removing the extra response.

## Replay from RER

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.mirror.entropy.geometry
folder=model/candidate_laws/reciprocal_seam_v5/research/holography/mirror/entropy/geometry
python -B -W error -m "$pkg.pulse"
python -B -W error -m pytest -q -p no:cacheprovider "$folder"
(cd Lean && lake env lean -DwarningAsError=true "../$folder/Pulse.lean")
```
