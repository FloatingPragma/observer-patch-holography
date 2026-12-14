# How much of the guide must a receiver reach?

**Any pulse confined to six consecutive holders that exactly conserves the combined stationary duration price leaves both mobile lines unchanged.** The receiver cannot even record which line arrived. This holds at every offset for both [mobile preparations](../row_14/mobile_charge.md). A pulse on a whole second copy can transfer this price, raise the immediate probability of a vacancy separating two singlets and retain recoverable coherence.

[Exterior comparison](frozen_end.json) · [Calculation](frozen_end.py) · [Exact minors and controls](test_frozen_end.py) · [Local active transfer](matched_receiver.md)

## What is conserved

Use the same simulated ten active holders from 1557806147 to 1557806862 with parked companion 1557806145. The contacts come from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Retain all electric writes, fixed exterior and parked faces. A sweep comprises four matched continuing records including waits. At each visit read the sum of electric cut squares in thirds divided by 108, plus π/2 times the sum of active odd rates. F is the [conserved mean](band_cost.md) of this sum over sweeps, in radians per four counts. Carry F to each stop by conjugating with the preceding visits. The omitted constant on the parked link contributes 1/3 on P and zero on N. It cancels within each comparison, with matching exteriors and equal elapsed counts in both arms.

In either [full inventory](slot_floor.md) there are 12,600 directions. Six positives C form a common colour singlet. N adds two lowers L, an upper U and a vacancy. P adds one L, two U and a vacancy. Use the supplied two cheapest simple lines x₁ and x₂ of F. The inherited numerical price intervals are (3.005, 3.007), (3.068, 3.069) on N and (3.123, 3.125), (3.204, 3.206) on P. The remainder exceeds 3.395 on N and 3.218 on P. These prices and the preparation require the [N](steady_floor.md#counting-the-lines-and-numerical-scope) and [P](../row_14/mobile_charge.md) spectral calibrations.

Let V be a unitary preserving this inventory and singlet sector, with an arbitrary finite receiver of price G. Count any controller, memory or other ancilla in the receiver. Require V to commute exactly with F + G throughout this sector. It acts on at most six consecutive holders and their internal writes. It can read the two boundary cuts. It has no further access to the exterior. This is a hypothesis on the net pulse at one offset. A sequence of separately qualifying pulses interspersed with free visits also works. Conservation only on average for a selected input or a sequence with a larger effective reach requires another test.

## Nine exterior readings per window

Enlarge the interval to six holders. Ask for all six positives inside. Each exterior word then fixes the colourless members outside and the boundary cuts. The internal electric writes follow uniquely. At fixed boundaries every such word sees the **same** local matrix on the [five-dimensional colour singlet](collective.md), since no positive remains outside and the pulse preserves the inventory. Each such block reduces V.

For each window prepare a coherent flag with the two lines, (|1⟩x₁ + |2⟩x₂)/√2. On fresh copies project onto the three alternatives in the receipt and their pairwise normalized sums with bra coefficients (1,1) and (1,i). The alternatives specify the flag, outside word and corresponding writes. Use 1 for C, 5 for L, 4 for U and 0 for vacancy. All three have the same boundary cuts. Collect every internal colour outcome and retain misses in the denominator. This supplied exterior analyser can erase the difference between words coherently. It lies outside the locality restriction on V.

Write vᵢ for the unnormalized internal column including the flag factor and pᵢ for its squared norm. For each pair the two extra probabilities u,v give

    ⟨vᵢ,vⱼ⟩ = u − (pᵢ+pⱼ)/2 + i[(pᵢ+pⱼ)/2 − v].

The settings were selected after scanning eligible triples. All 40 cases (five windows, four offsets, two charges) have Gram minimum eigenvalue above .000004 and at least one different-flag overlap of magnitude above .000004, checked by integer arithmetic. Allow .0000005 total absolute error per probability. Each off-diagonal error is at most 2√2 times this, and the Gram norm error is at most (1+4√2) times this. This budget includes preparation and rounding. For example a column error .000003 up to phase contributes below .00000007 per rate since all probabilities are below .00012. The rank and magnitude tests allow arbitrary common phases of individual columns. The resolution is a requirement on repeated trials.

## Why the receiver learns nothing

Let Rᵢ be the span of the selected internal columns from line i. Their sum has dimension at least three and they are nonorthogonal. Take a receiver matrix element K of V between G eigenvectors, with incoming minus outgoing price ω. Then

    [F,K] = ωK,     K†K xᵢ = λᵢ xᵢ.

The second equality follows from simplicity and commutation of K†K with F. Its local restriction L†L has eigenvalue λᵢ on Rᵢ. Nonorthogonality forces λ₁ = λ₂.

For ω positive, K† kills x₁. It can map x₂ down only to x₁, and only at exact resonance. A nonzero resonant transition forces K x₁ proportional to x₂ by simplicity. Locally this puts R₂ in the range of L while L† kills R₁, impossible. Thus L† kills both spaces. L would have to map at least three dimensions isometrically up to scale into at most two. Hence λ₁ = λ₂ = 0. Taking adjoints covers negative ω. At zero ω, K and K† act by conjugate scalars on each simple line. Again these scalars must agree between lines by the nonorthogonal columns.

Consequently V acts as I ⊗ W on the entire two-line span, with W unitary and commuting with G. Every later free reading, including the [three tags and gap](singlet_cuts.md) and [charge profile](../row_14/mobile_charge.md), is preserved, even for entangled inputs. Seven sites in span are necessary here. Sufficiency at seven is open.

## A measured defect for the actual end pulse

The [whole orientation exchange](matched_receiver.md) at C conserves the **active** sum. How closely can this exact gate conserve F + G for any assignment G to its two-state receiver? Let Pₑ mark CL or LC at the end. The receiver diagonal blocks of V average to I − Pₑ/2. Normalized partial trace over the receiver contracts operator norm and removes the commutator with G. Thus

    ‖V†(F+G)V − (F+G)‖ ≥ ‖[F,Pₑ]‖/2
                          ≥ (f₂−f₁) √(p(1−p))/2,

where fᵢ are the line prices and p is the eligible rate on x₁. Apply the commutator to x₁ and use the gap on the perpendicular component. The immediate LC receiver rate gives the incoming LC rate. Add the blank any-cut split rate for an upper bound on p, since an end CL already qualifies. Allow .00002 error on each frequency. The resulting worst-input defect exceeds **.0108 on N and .0155 on P**. This bound does not imply that particular change on x₁ or cover extra unmeasured payers.

## A reversible transfer that reaches the whole guide

Prepare a second identical guide with determinant triples on positive ranks 123 and 456. At A take the normalized difference of words 1115041115 and 1115401115 on N. On P change the last 5 to 4. Both alternatives give a [gap split](singlet_cuts.md). Their difference is orthogonal to the uniform sum over which neutral slot is vacant, an invariant separation from the two lines.

Supply V = (I + i SWAP)/√2 on both complete guides, including writes. It commutes with the sum of identical F, with each identical active sum and with subsequent parallel free evolution. The initial low guide and donor are independent with orthogonal support. Each marginal becomes their equal mixture. On every two-line input the guide gains the following, with the donor losing the same amounts.

| Immediate change at A | N | P |
|---|---:|---:|
| Gap split probability | > .483 | > .486 |
| Mean F | > .163 | > .384 |
| Active mean | > .843 | > .906 |

For F halve the difference between the [complement floor](slot_floor.md) and the low ceiling. For the gap use initial rates below .033 and .028. The donor active price is 3π/4 plus 28/108 or 37/108. Compare the four [blank settings](split_mark.md#scope-and-errors) with .00002 error per electric mean or odd rate, amplified by at most four in the two-line matrix.

A fair random exchange gives identical one-guide readings. After any aligned free visits undo V or repeat it, then ask on the original guide for the uniform vacancy order. The coherent answers are respectively one and zero, the random control gives one half on both. This uses a supplied collective analyser. The operation imports an already separated alternative. It leaves open the work to tear apart an isolated guide, escape after the pulse, the cost of the apparatus and individual rest masses. None of these comparisons equates F with a sweep phase.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_frozen_end"
.venv/bin/python -B -W error -m "$p.frozen_end"
~~~
