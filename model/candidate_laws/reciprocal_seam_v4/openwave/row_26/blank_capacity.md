# Can a reference trial predict the area response?

**Yes if the survey is a fixed local measurement on the three holders.** Using the two parity answers already available on the reference, one comparison would test the whole local derivative. Its target is \(\ln(3)/60=.0183102\ldots\) nats, much larger than the change between nearby drives. Locality, the physical region and the independent area calibration are open. In particular an answer depending on the exterior can evade this test.

[Exact branch checks](test_blank_capacity.py) · [Finite bounds](BlankCapacity.lean) · [Entropy proof](ClassArea.lean) · [The physical question](physical_balance.md)

## 2a · One survey with two earlier answers

Use the [repeating reference](nested_screen.md) on Level 202 radius 3000, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Count local writes, including waits, from before DG. On separate sets of copies G asks the [two parity questions](price_noise.md) on GH and GI at counts 2 and 3, or B on BF and AB at 4 and 5. At the final mark make the same independent survey on every trial. Retain failures too.

Write 0 for even, 1 for odd. Weight the survey value by the last column, then divide its mean by 2/3 to form the selected mean. This can also be implemented by independent random selection at the listed probabilities.

| First and last parity | Reference probability | Selection weight |
|---|---:|---:|
| 00 | 12/27 | 3/5 |
| 01 | 6/27 | 1 |
| 10 | 6/27 | 4/5 |
| 11 | 3/27 | 0 |

For a fixed local reading B let \(B_0\) denote the all-trial mean and \(B_+\) the selected mean. The derivative in the unprobed [matched family](matched_sources.md) per unit switch probability w is exactly
\[
 \boxed{\frac{d\langle B\rangle}{dw}=18(B_+-B_0).}
\]
The measurement must ignore the earlier bits, labels, selection and any change of the exterior at fixed local input. Its expectation must be affine in that input. A nonlinear distance estimate obtained by fitting a distribution requires propagating the underlying linear readings through its own derivative. Compare the all-trial reference with copies omitting the two questions. Then predict an independently held-out drive, testing both ends and the single-end nulls. Failure rejects this local transfer.

**Proof.** The blank input is \(I/27\). Write X,Y for the two swaps, \(P_a=(I+(-1)^aX)/2\), and similarly \(Q_b\) for Y. Each turn on a measured parity contributes only a phase. The unnormalized terminal branch is \(Q_bP_aQ_b/27\). The branches sum to \(I/27\). On the symmetric, mixed and alternating subspaces the reference probabilities are 10,16,1 divided by 27. In the mixed block the probability to keep the first parity on the second contact is 1/4. Summing the four branches with the listed weights gives success 2/3. The normalized selected input is
\[
 \rho_+=\Pi_s/30+\Pi_m/24
       =I/27+\frac1{18}(-\Pi_s/15+\Pi_m/12-2\Pi_a/3).
\]
The parentheses are precisely the [measured local direction](flag_history.md) per w. The test checks all matrix entries with integers. This identity does not assert that the selected endpoint belongs to the global preparation family. It provides a local calibration on fresh copies. A sharp route reading on the [charged probe](field_survey.md) is a different intervention and destroys that probe's signal.

## A larger comparison with every trial retained

Randomly split copies using the selection weights, retaining the complementary third as well. Denote the two conditional means by \(B_+, B_-\). Then \(B_0=(2B_++B_-)/3\), hence **the derivative is \(6(B_+-B_-)\)**. Both groups have the same one-holder and two-holder marginals. Any fixed detector on just a pair fails this control.

We [tested this split](test_field_survey.py) with the [separate charged probe](field_survey.md). The diagnostic takes each parity branch as a supplied triple input to a new four-holder trial. It counts the link reading −3 at D5 or C4 on the new release. It does not feed the parity bits to the probe. Both ends predict the following probabilities.

| Earlier parity records | Selected two thirds | Remaining third |
|---|---:|---:|
| Probe return, path left coherent | .1703192891 | .2105758537 |
| Probe return, intermediate path recorded | .3127385975 | .3127385975 |

The first separation is **4.026 percentage points**, about 180 times the return difference across the opposite small drives. Multiplying the signed difference by six gives the independently predicted slope −.2415393874. The first three contact layouts agree between groups. This verifies the comparison on a local matter detector whose response is known. It changes the preparation and uses a new launch with independent clocks. A geometric measurement on another apparatus would have to pass its own locality and transfer checks.

## 2b · What would force the geometric change?

Let \(B=\eta A-\beta V-c\) on the proposed proper survey, with fixed coefficients calibrated independently of the response. At fixed V its slope is \(\eta\,dA/dw\). **First test \(V_+=V_-\)** if the volume survey itself is local and affine. Each triple varies along one local direction here, so \(dV=6(V_+-V_-)\,dw\). For \(dw\ne0\) the equality of means is necessary and sufficient for first-order fixed volume. Individual trials need not have equal volumes. A nonzero difference leaves only \(dw=0\) among local fixed-volume tangents in this family. Then supply an independent volume-changing control with calibrated response or establish a volume correction. Subtracting a chosen β cannot impose physical volume matching. The selected groups need not themselves be admissible global preparations. The [unresolved colour entropy](class_screen.md) Z has slope \(k=3\ln3/10\), so **exact stationarity on this local direction is equivalent to**
\[
 B_+-B_0=k/18=\ln(3)/60 .
\]
Equivalently the **selected minus remaining** target is \(B_+-B_-=\ln(3)/20=.0549306\ldots\) nats. An error ε on each conditional mean costs at most 12ε on that slope, or 36ε using the selected and all-trial means, before calibration or transfer error. With a proved lower bound \(B_+\ge Z_+\), even \(B_0-Z_0<\ln(3)/60\) suffices for a strictly positive area slope per w at fixed volume. This predicts opposite geometric changes on GHI and BFA under the opposite drive.

**A bound using only the blank after a capacity theorem.** Suppose the mean of \(B-Z\) on each of the three normalized sectors is nonnegative. Write \(s_s,s_m,s_a\) for those means multiplied by their blank probabilities, \(\epsilon=s_s+s_m+s_a\). From the same derivative and [finite arithmetic](BlankCapacity.lean),
\[
 \eta\,dA/dw-k=-9 s_s/5+9 s_m/4-18 s_a
 \in[-18\epsilon,9\epsilon/4].
\]
Concentrating the excess on the alternating or mixed sector attains the two endpoints. At zero blank excess the response is exact. In the absence of a structural lower bound the sector means can themselves be checked on local survey data. With \(J_{ab}\) the unnormalized branch mean of a reading, the three normalized means are \(27(J_{00}-J_{10}/3)/10,\ 9(J_{10}+J_{01})/4,\ 27(J_{11}-J_{01}/3)\). This follows from the same branch matrices. The Z means are given by the [class calculation](class_screen.md).

**Two limits of ordinary holographic counting.**

* The 13 logical labels have unresolved dimensions \(1,2,3,4\) with multiplicities \(4,5,3,1\). They account for all 27 possibilities. A fixed cavity with \(\eta A=\ln 27\) satisfies \(S+Z\le\eta A\) and saturates it on the blank, yet its area is constant while \(dS\ne0\). That bound concerns the entire register. A [stationary generalized entropy](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L52) requires the area term paired with S.
* Even matching every one of the 27 sharp colour words is insufficient. Let E project onto words with three different names. The Hermitian excess \((\ln3/12)(6\Pi_a-E)\) has zero diagonal on every word. Its slope is exactly −k and cancels the area response. Some sector means are negative, so the sign check catches it. A constant offset can make the proposed area observable positive without changing its slope.

These are counterexamples to two possible deductions. The physical survey is still required. The [two-tracer volume reconstruction](../../research/paired_ends/paid/VOLUME.md) supplies a separate option on a verified spherical region. For \(b=3V/(4\pi R^3)\) and \(A=4\pi R^2\), fixed proper V gives \(d\log A=-2\,d\log b/3\). The tracer energy, local clocks and same-region transfer are essential. An electric return probability alone supplies none of those calibrations.
