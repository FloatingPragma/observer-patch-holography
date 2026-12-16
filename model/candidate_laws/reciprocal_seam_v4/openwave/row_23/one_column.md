# One input identifies the whole sweep under two conservation laws

**A terminal word test on one launch fixes all free two-visit predictions
on this 20-word inventory**, given conservation of the first two moments
of the [exchange score Q](fold_action.md) for all inputs. Omit the
last-pair split and a second unitary passes. A second experiment uses
only **one ordinary bit** on a mixed preparation. A separate single-holder
test at the intermediate visit rejects **every** fixed logarithm of the
inferred sweep as the sole clock generator.

[Integer calculation](one_column.py) · [Rates](one_column.json) ·
[Independent controls](test_one_column.py)

## 2a · One launch, then a held prediction

Use the [six-holder follow-up](neutral_balance.md) at Level 202 r13952,
entry 1235, release `20261203-electric-seams-v1`, seed 2026120202,
manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
Holders 1370901816, 1370901768, 1370899716, 1370899719, 1370899718,
1370899724 count B=(23,45) then A=(12,34,56) from just before B.
Include waits. The exterior is fixed, the three neutral uppers and
vacancies have a common electric phase. These are calculated
follow-ups on fresh copies.

Write a,b,c for 004404, 004440, 040440. From b prepare x with three
isolated native turns on 23. This is a supplied preparation. Let the
free sweep act. After two continuing records compare the terminal letters,
with no earlier interrogation. Count all outcomes.

    x = [(1+i)b + (1−i)c]/2.
    First four letters 0044 with certainty.
    r = Pr(holder 6 has 4) = 1/2.

Holder 5 is redundant here. On the given prefix it reports 0 exactly
when holder 6 reports 4.

These facts will suffice. On the actual law B sends x to b. A sends
b to y = [(1+i)a + (1−i)b]/2. In the inference below neither intermediate
amplitude nor the phase of y needs to be observed.

**Hold out** holder 6's 4 rate at four records, using the same x
and repeating the same memoryless sweep. The prediction is 7/8.
Direct free propagation gives 7/8. The unitary rival below with r=0
gives 8991/58250, about .15435. It is an inference control with the same
conserved moments, without a claim to the native local circuit.

## 1 · Why one column is sufficient

Compare trace-preserving quantum channels on this inventory.
Assume both Q and Q² are preserved in expectation on every input.
The [native identity](neutral_balance.md) F†QF=Q for the unitary
F=AB supplies both. A unital channel preserving the mean on all inputs
also suffices. Indeed, for Kraus operators D,

    Σ [Q,D]†[Q,D] = Σ D† Q² D − Q²

under mean conservation. Unitality gives zero trace, hence zero, and
in either case every D commutes with Q. The premises concern the whole
input domain. The output of the single experiment alone cannot certify
conservation.

In fact it suffices to check the mean on all inputs and the second
moment on the uniform mixture of the twenty words. This also makes the
positive operator above traceless. A second moment means the expectation
of Q². Squaring the mean, or a ticket from an unbiased score estimator,
would require a separate justification.

The 20 columns x,Qx,…,Q¹⁹x span the inventory, checked by exact rank
40 after doubling real coordinates and clearing powers of two.
Consequently every commuting D is a polynomial in Q fixed by Dx.
For instance, expand Dx in these columns and commute through the
remaining powers. This also forces simple spectrum of Q.

The deterministic prefix restricts the output to a,b. Put its diagonal
at r,1−r and its upper off-diagonal at z+it. Projected **after**
taking the powers, Q and Q² have respective diagonals (5,4), (32,22)
and upper entries (−3−i)/2, −13−5i. The launch means are 4,22. Thus

    r−3z−t = 0,    10r−26z−10t = 0.

This gives z=0 and t=r. Positivity requires 0≤r≤1/2. The entire output
is 2r |y⟩⟨y| + (1−2r) |b⟩⟨b|.

For v=x,y,b form the square matrix C(v) with columns (4Q)ʲ(2v).
The calculation checks their Gram matrices equal. Hence

    F = C(y) C(x)⁻¹,      W = C(b) C(x)⁻¹

are unitary and commute with Q by shifting columns and applying the
characteristic polynomial at the last one. The code compares the first
matrix to the native ordered product independently. Since every Dx
lies in the span of y,b, each D is a linear combination of F,W.
The two independent vectors y,b fix the coefficient matrix of the
Kraus sum from the observed output, including zero cross terms.
The **whole channel** must therefore be

    ρ ↦ 2r FρF† + (1−2r) WρW†.

The measured r=1/2 fixes it. With an exact prefix and r within ε of
1/2, any event after n sweeps differs from the F prediction by at most
1−(1−2ε)ⁿ ≤ 2nε for 0≤ε≤1/2. This particular bound requires zero
leakage.

**Finite leakage check.** On separate copies append three isolated
56 turns and test the full word b. This directly projects onto y.
If failure probability is δ, any event after one sweep differs from
the F prediction by at most √(128δ), still requiring the two exact
conservation identities. To see this, the calculation certifies

    ‖D‖²_HS ≤ 128 ‖Dx‖²

for every commuting D by positive leading minors of the matrix with
entries 128⟨x|(4Q)ⁱ⁺ʲ|x⟩ − tr((4Q)ⁱ⁺ʲ), i,j=0,…,19. Subtract
⟨y|D|x⟩F from each Kraus operator. Their new squared norms on x
sum to δ. For any unit input v the probability outside the line Fv
is at most the sum of these squared Hilbert–Schmidt norms. The
pure-state trace distance bound and convexity give the claim.

## 2a · Only holder 3 needs to answer

Keep the same channel assumptions. Prepare 404004. Give holder 3 one
isolated native turn with its left or right neighbour, fairly chosen.
Take the choice out of the detector and keep it inaccessible to the free
channel. At two subsequent free records, holder 1370899716 reads its
ordinary letter. The pooled probability for 4 is **zero**. This alone
forces the same channel. On fresh copies at four records the left and
right choices predict 3/8 and 7/16, or 13/32 pooled. The [test](test_one_column.py)
replays the two cases separately. A channel resetting every input to
404004 with its third and second letters exchanged would also give
zero but would fail both conservation and the later check. Even a
conserving process changing to identity on its second sweep would fail
the four-record check. Repeating the channel is a premise.

Write xⱼ for the two inputs, yⱼ=Fxⱼ, and P for the bit. The free
comparison gives Pyⱼ=0. If the unknown channel also has a zero rate,
then PDxⱼ=0 for every Kraus operator D and both choices, by positivity.
Set L=DF†. It commutes with Q and so is a polynomial in h=4Q of
degree at most 19. The 19 columns stacking Phᵏyⱼ over the two
choices for k=1,…,19 have full complex rank. The constant column
vanishes. Thus L is scalar, as required.

For pooled hit probability at most ε the calculation certifies

    ‖L − tr(L) I/20‖²_HS ≤ 4096 Σⱼ ‖P L yⱼ‖².

It checks all leading minors of the difference of these quadratic
forms on the 19 complex coefficients, after doubling real coordinates.
The stacked columns use 4yⱼ for integer arithmetic, hence the factor
256 in the code. Summing over D bounds the probability outside any
predicted pure output line by 8192ε. Thus **any** single-sweep event
differs from its predicted probability by at most √(8192ε), including
for mixed inputs. This conservative bound assumes exact preparations
and moment conservation. No finite sample is asserted.

**Any one holder with more preparations.** If that holder's bit P
matches on all inputs, then Σ L†PL=P and Σ L†L=I. Expanding
Σ [P,L]†[P,L] gives zero. The test finds rank 19 for the matrices
[hᵏ,P] at k=1,…,19 for each holder. Thus every L commuting with both
P and Q is scalar. This is a direct finite commutant check related to
[scalar_of_complete_returns](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L137-L154).
One terminal bit alone does not span the full observable algebra.

## 2b · A complete sweep still misses an intermediate clock reading

A unitary identified up to overall phase does not select phase branches.
Even allowing **all** Hermitian K with exp(−iK)=F up to phase cannot
supply every intermediate reading by exp(−itK), with any t.

Use the integer [vectors v₃ and v₄](fold_action.md#2a--a-free-clock-test-with-one-holder-and-one-launch)
of Q values 3,4, with squared norms 56,36. The rank check shows these
span the entire −i eigenspace of F. Prepare (v₃±v₄)/√92. At the
chosen stop append one isolated T₁₂ as a fixed terminal analyser.
Holder 1370901768 asks for 4. Every run counts. The appended turn is
outside the clock interval.

| Launch | Release | After B | After B,A |
| --- | ---: | ---: | ---: |
| + | 1/2 | 15/46 | 1/2 |
| − | 1/2 | 31/46 | 1/2 |

In this unnormalized basis the analyser effect has diagonal (28,18)
and zero cross term. Through B the cross term is −8 with unchanged
diagonal. Every K above commutes with F, so it stays within this
eigenspace where the analyser compresses to I/2. No phase mixing,
clock conversion or jitter there gives either intermediate rate.
At error below 2/23 per rate the measured changes from release retain
their signs. This assumes the exact eigenspace and stable analyser.
The ordered native contacts give the observed intermediate rates.
The result leaves time-dependent generators and changing detector
frames open. It gives no conversion to proper time or gravitational
energy.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$m.one_column"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_one_column"
~~~
