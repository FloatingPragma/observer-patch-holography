# One exchange variation selected by moving the probe

**One sharp launch fixes nine relative phase weights.** Moving the entire
weighted probe from one sweep to the next leaves every terminal probability
slope unchanged. On a different launch this predicts a withheld rate of
1/4. The generator is exactly the [conserved Q](neutral_balance.md).
The common active duration derivative fails the same comparison.
On a separate unprobed launch a single holder's rate rises, whereas
exponentiating Q for **any** elapsed duration can only keep it level or
lower it.

[Calculation](fold_action.py) · [Counts and minor](fold_action.json) ·
[Checks](test_fold_action.py) · [Local stress](neutral_stress.md)

## 2a · Which perturbation can observers move?

Use the six holders 1370901816, 1370901768, 1370899716, 1370899719,
1370899718, 1370899724 in this order. These are simulated follow-ups
to Level 202 r13952 entry 1235, release `20261203-electric-seams-v1`,
seed 2026120202, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
Keep the exterior fixed. With three neutral 4s and three vacancies,
electric phases are common. Each holder counts two repeats of B=(23,45)
then A=(12,34,56), including waits from just before B. They compare their
terminal letters as one six-letter word. Take all trials on fresh copies.

Expand one sweep F=AB in the following order. An idle slot is just an
insertion point. The two consecutive slots on 56 at the turn of the walk
have been merged because the insertions coincide.

    slot        0   1   2   3   4   5   6   7   8
    pair       12  23  34  45  56  45  34  23  12
    free        -   T   -   T   T   -   T   -   T
    weights     2   1   2   1   3   2   1   2   2

For the probe, supply one or three extra isolated native turns in **one**
slot on **one** sweep, with the other contacts waiting. The ordering inside
a disjoint layer now matters and is prescribed above. These 36 settings
are additional experiments. No prior answer is taken. For odd projector
P=(I−swap)/2 the [turn](../../SPEC.md#the-local-comparison) is
T=exp(−iπP/2). For each terminal word, half the probability difference
(one extra minus three) is exactly the slope for an inserted phase
exp(−iδP) at zero. This follows from the constant and first harmonics alone.

On launch 040440 form a 20 by 9 table of these slopes on sweep two minus
sweep one. The [receipt](fold_action.json) gives eight rows. Multiplying
by 256 then removing column 0 gives determinant −141972480000. The
displayed weights annihilate all twenty rows. Thus a fixed linear
combination passing this comparison is unique up to scale among these
nine insertions. At error ε per raw probability each entry before scaling
costs at most 2ε. The unscaled eight-column inverse has maximum absolute
row sum below 84, so 16ε < 1/84 suffices to retain its rank.

**Hold out 000444 and use only holder 1's terminal 4.** The two weighted
slopes are both 5/8. On sweep two, slots 0 through 7 together contribute
3/8. At slot 8 three extras give rate zero. Hence one extra must give
1/4, as measured. For given exact weights the residual costs at most
32ε including the held rate. Counting the five active slots alone with
unit weights gives 1/8 and 1/4. Dropping just one unit at the last slot
gives 5/8 and 1/2. Neither survives moving the probe.

## 1 · Derivation from the exchange family

The [five-holder comparison](../row_26/folded_action.md) used odd
frequencies on several inputs. Here the rank check uses terminal
letters on a single input after moving the perturbation. To derive its
weights independently, specialize the [double pass](../row_26/action_probe.md)
to the binary inventory. With S the swap, use
the [rational exchange](three_wave.md) in the convention

    R(u) = (I + i u S)/(1 + i u),    i R† R′ = 2P/(1+u²).

R(1)=T and R(0)=I. The adjacent braid equation with parameters u,u+v,v
follows by expanding the two orders using S²=I and the swap braid.
In this ansatz replacing u by a continuous real function f requires
f(u+v)=f(u)+f(v), from the two single-swap coefficients. With f(1)=1
this fixes the variable. The interpolation is a comparison convention.

For a direct finite check form a polynomial M(z), z=2x. Trace one
auxiliary binary index 0 through the ordered product of

    2 S₀ᵢ + i (z − direction · (−1)ⁱ) I

outward at i=1,…,6 with direction +1 then back at i=6,…,1 with
direction −1. The trace just contracts indices. No seventh holder is
measured. Write s(z) for the common row sum, the value on the symmetric
blank. Every coefficient commutes with every other coefficient in the
20-word inventory. The exact checks give

    M(1) = s(1) F,     s(1) = −16384 − 49152 i,
    U(x) = M(2x)/s(2x),      i F† U′(1/2) = Q.

The code multiplies integer polynomials. Each entry of coefficient k
is bounded in modulus by 2 binom(12,k) 3^(12−k), below 9 million.
Even sums of 20 products fit the exact integer range of binary64.
The generator equality is checked after clearing s(1). Taking the
adjoint reverses the pass and sends z to −z, so these commuting
polynomials also commute with their adjoints.
Near 1/2 the unitary polar factor V of U has the same tangent since
(U†U)′ vanishes there. The action integral of
iψ†∂ₓψ − ψ†(iV†V′)ψ gives this local evolution in x by variation
of ψ†. No positivity claim over a full binary interpolation is needed.

To see the end correction, factor each gate up to a scalar as S R(u)
and move all swaps through the product. They cancel on return. On the six
holders this leaves the outward edges with u=x−(−1)ʲ/2 and the return
edges with u=x+(−1)ʲ/2, numbered j=0,…,4 from the left. Call this walk
C(x). It is between R₀₁(x+1/2) first and R₀₁(x−1/2) last. Tracing gives,
up to a scalar,

    (2+2ix) C(x) − (x²−1/4) I₁ ⊗ tr₁ C(x).

At x=1/2 the last 12 turn is the only nonidentity contact on site 1,
so the partial trace term without its coefficient is (3−i) T₁₂† F/2.
Removing the common row sum, its contribution to U′ is −i P₁₂ F.
Thus idle slots contribute 2, active slots 1, the two 56 slots sum to
3, and the last 12 gets one extra unit. Equivalently use R(2x) there
for the **first derivative only**. This latter unitary walk at x=.4
already fails to commute with F.

For elementary odd effects eⱼ pulled through earlier contacts, the
logarithmic derivative is the displayed weighted sum of eⱼ. Since Q
commutes with F, the response moves through any number of free sweeps
on arbitrary inputs, also for coherent phases. Inserting it once in
two sweeps differentiates the output amplitude as −i F² Q times the
input. This proves the held comparison independently of the rank test.

## 2a · A free clock test with one holder and one launch

Here is an independent check of the distinction between the derivative
and a clock generator. Unlike the [five-site example](../row_26/score_clock.md),
the finite gap below is uniform over unbounded clock conversions.
In ascending six-letter order give vectors U,A,B their following first
ten entries, then append the reverse with the stated sign. In this
paragraph A,B label vectors, independently of the layer names.

    U   1   1      1      1      1    1     1   1     1      1    +
    A   2  −2   −1−i   −1−i   −1−i   2i   1+i   2   1+i   −1−i    +
    B   1  −1     −1      1     −1   −1     1  −3    −1     −1    −

The [integer checks](test_fold_action.py) give Q values (0,3,4),
F multipliers (1,−i,−i) and squared norms (20,56,36). For the question
“does holder 2 have 4?” the matrix of overlaps in this unnormalized
list has diagonal (10,28,18) and upper triangle (0,−6,−8).
Supply (U−12A+15B)/√16184 with phase control. On independent copies,
holder 1370901768 counts **only** free continuing records to the terminal
read. Its hit probabilities at 0,2,4,6,8 are

    (10792,10972,11152,10972,10792)/16184.

Replacing one sweep by exp(−itQ) up to a scalar would give

    16184 [p(2)−p(0)] = 180 [(1−cos(4t))−16(1−cos t)] ≤ 0

by |sin(4x)| ≤ 4|sin x|. This includes arbitrary mixtures of t. The
actual increase 180/16184 is resolved at less than 90/16184 error per
rate. A stable positive detector gain and fixed offset preserve the
sign, with the threshold scaled by the gain. An incoherent mixture
of the three modes gives 1/2 throughout. This test assumes the exact
score gaps. Uncertainty in the generator itself would generally require
a bound on t. See also the [one-marker clock](../row_26/phase_source.md)
on a different guide.

## What the nine local means fix

On separate terminal copies measure the odd effects at these prefixes.
Their means give all six site energies in order,

    2e₀,  e₁+2e₈,  e₁+2e₂,  e₆+2e₇−e₁+e₃,  e₃+2e₄,  e₄+2e₅−e₃.

The [current](neutral_stress.md) follows by subtracting the incident
active price at each site and taking left minus right across each idle
link. It vanishes on active links. Pressure subtracts **both** incident
prices from each q. Here 12 and 56 are half the end energies, 23 and 45
are e₁ and e₃. One further odd rate on 34 at the initial cut completes
the stress. This too is an exchange derivative, available by a terminal
pair analyser on a separate copy.

That one extra mean is necessary if using just the nine means above.
On the supplied launches

    (|000444⟩ ± [(1−i)|004044⟩ − i|040404⟩])/2

they all agree. The initial 34 rates are 1/4 and 3/4, so pressures at
sites 3 and 4 are 3/8 and −1/8 respectively. After one untouched sweep
the 23 odd rates are 19/64 and 11/64. The ambiguity concerns the nine
first moments exclusively. The full terminal distributions contain
additional information.

This fixes relative exchange responses on the stated apparatus. One
native turn calibrates π/2 radians of odd phase. Changing the parameter
x varies even the nominally empty slots. Neither proper clock duration,
a physical energy unit, running of a coupling nor the identification of
this stress with a gravitational source follows from probe transport.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$m.fold_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_fold_action"
~~~
