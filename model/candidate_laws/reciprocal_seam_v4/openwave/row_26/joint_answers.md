# Keeping both answers on a continuing relay

**The complete H word still fails the stationary entropy test.** At the calibrated first exchange, including the correlation between both three-name answers leaves a positive slope above .02535 nats per unit s. This holds for every local first instrument attaining the calibrated match rate, with fresh second labels and the fixed second test. Restarting the GH pair gives zero.

[Calculation](joint_answers.py) · [Receipt](joint_answers.json) · [Checks](test_joint_answers.py) · [One-use calibration](relay_entropy.md)

## 2a · What D and H compare

Use the [same guide and preparation](action_flow.md), release `20261203-electric-seams-v1`, Level 202 `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. D, G, H and I are 1549354381, 1549354373, 1549354375 and 1549354418. These are simulated follow-ups. Use three equal-charge colours. GH starts with the invariant lottery of odd probability p. Other holders start independently uniform. Each counts continuing records including waits. Count DG first, GH second, then GI alongside BC, CD alongside BF, DE alongside AB. Repeat DG and GH.

D sends independent uniform names x,y at 0 and 5, within known orthonormal bases. H commits names j,k at 2 and 7, before learning either sent name. At 2 it may return any colour depending on its answer. At 7 read the incoming colour in the second basis. Keep all nine answers conditional on x,y and the bases. Keep the instrument fixed under the source change. G meets I only once between uses. No question is asked of I. A replacement at D before the second DG removes the need to follow D's earlier colour.

With s=(p+1/3)/2, let h be binary entropy and use natural logs. The test quantity is

    L = h(s) + H(j,k | x,y,bases).

The first term is the entropy on independent copies of the GH parity question at 1. The second is the actual joint answer entropy. The first calibration is Pr(j=x)=1/2 at s=1/3. H then receives (I+|x⟩⟨x|)/4. A blind three-answer measurement with effects Mⱼ has success (3+Σₓ⟨x|Mₓ|x⟩)/12 ≤ 1/2. Equality forces the three rank-one projectors. Every local instrument with these effects returns some density σⱼ independent of x on that outcome, since every Kraus operator for j vanishes off |j⟩. This also covers forgetting local randomness. No initially shared memory with the guide, signal from D other than the launch, or later intervention on G is allowed.

| H returns at 2 | L′, four second bases averaged | Second match slope |
|---|---:|---:|
| Measured colour | .353251 | 1/32 |
| Independent uniform | .347821 | 0 |
| Next basis name | .347824 | −1/64 |
| Coherent unbiased name | .348950 | 0 |

The numbers use the [four bases](relay_entropy.md). The bound below permits any second basis fixed before the answers. The two derivatives use s at 1/3. These are calculated probabilities. A slope error below .025 nats per s distinguishes the general bound from zero with exact input calibration. There is no achieved precision claim.

## Why arbitrary returned colours cannot cancel the slope

Fix j. Let Gₓ be the **unnormalized** colour on G after its visit with I, retaining j, and qₓ=tr Gₓ. In the first basis the matrices are diagonal. The [two visits](action_flow.md) followed by tracing D and projecting H give the first G colour. The fresh I turn averages it with qₓ I/3. At s=1/3, in order j,x,remaining when distinct, this gives

| Input | 72 Gₓ | 8 Gₓ′ | qₓ |
|---|---|---|---:|
| x=j | (14,11,11) | (0,2,2) | 1/2 |
| x≠j | (5,8,5) | (−1,−1,0) | 1/4 |

Write σ=σⱼ. For a second input ray Y and any G, put q=tr G. The two actual visits give

    N = (G + qY + i[Y,G])/2,
    Tᵧ(G) = (qσ + N + i[N,σ])/2.

Use the second basis. Then Pₓₖ=Tᵧ(Gₓ)ₖₖ is Pr(j,k|x,y). Let Bₖ=Tᵧ(I/3)ₖₖ = bₖ+[k=y]/4 with bₖ=1/12+σₖₖ/2. Each P is positive at the reference. For each j average over y and sum over x,k. Then average the resulting expression over j. This accounts for the 1/9 from the two uniform inputs. Since H(j|x)′=−ln(2)/2, L′ starts at ln(2)/2 before subtracting the average of Σₓₖ Pₓₖ′ log(Pₓₖ/qₓ).

* **Dependence on x.** Replacing log(Pₓₖ/qₓ) by log Bₖ costs at most ln(7/5)/2 in the lower bound. On a hit P′≥0 and Gₓ/qₓ ≤ (7/6) I/3. On a miss P′≤0 and Gₓ/qₓ ≥ (5/6) I/3. These follow from the table and positivity of T. The positive and negative weights each sum in magnitude to 1/2.
* **Mean change.** Put D=ΣₓGₓ′=(I−3|j⟩⟨j|)/8 in the second basis. It is traceless with squared Frobenius norm 6/64. The remaining average over y of Σₖ Tᵧ(D)ₖₖ log Bₖ is tr(D M)/12. Indeed let gₖ=ln(1+1/(4bₖ)) and fₖ=3 ln bₖ+gₖ. Substitution gives Mₖₖ=fₖ and Mₖₗ=[i(fₗ−fₖ)−gₖ−gₗ]σₖₗ off diagonal. This keeps both commutators, including for coherent σ.
* **Uniform bound.** The f range is at most A=2 ln 7+ln(5/2), and 0≤gₖ≤ln 4. Removing the mean of three numbers in a range A leaves sum of squares at most 2A²/3. Also Σₖ<ₗ |σₖₗ|² ≤ Σₖ<ₗ σₖₖσₗₗ ≤1/3. Applying Cauchy–Schwarz after removing the scalar part of M bounds |tr(D M)|/12 by √(2A²+4 ln²4)/48.

Thus L′ ≥ ln(2)/2 − ln(7/5)/2 − √(2A²+4 ln²4)/48 > .02535.

## A separate check on just the two match bits

Draw each basis independently from the four, with σⱼ fixed before the second draw. Pool the two match bits. Write c=Σⱼ⟨j|σⱼ|j⟩−1 in the first basis, averaged over that basis if necessary. Then −1≤c≤2. Given j and x the second match averaged over the new input is 5/12+(1−tr(Gₓσⱼ)/qₓ)/8 by the common second moment. The table gives first and second match slopes 1/2 and c/64 and joint-hit slope 1/4+c/96. At the reference, both diagonal probabilities are 1/4−c/576, both others 1/4+c/576. Hence the derivative of their joint binary-word entropy is

    (c/192) ln[(144+c)/(144−c)] ≥ 0.

Even if each miss is supplied an independent fair wrong name, adding h(s) leaves slope at least 15 ln(2)/32. The full name test above needs no extra randomness.

**Control and scope.** Restoring a fresh GH lottery before the second DG makes the answers independent and recovers the exact zero derivative in the [two-use test](relay_entropy.md). This supplies a second source. The live comparison excludes this particular proposal for a stationary budget on the stated local records. A different second measurement, a coherent memory read jointly at the end, or another entropy register requires its own test. No identification of the answer entropy with proper area has been made.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.joint_answers"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_joint_answers"
~~~
