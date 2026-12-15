# One calibration for a contact clock and four regional responses

**A pair measurement predicts the entropy slope on each of four overlapping triples.** On a supplied six-holder reference the same number also calibrates the phase of every free contact. All four tested marker changes work. An additional colour comparison breaks the agreement. No choice of strictly positive common coefficient on all pair and triple variations can restore it for these particular registers and scores.

[Checks including independent entropy differences](test_joint_clock.py) · [Source and clock protocol](../row_27/weak_clock.md) · [Local pressure](work_metric.md) · [Earlier pair clock](pair_clock.md)

## 2a · Choose one reference and freeze it

Use the same calculated Level 4 follow-up at 288–291–290–481–483–480 from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Fixed exterior, equal-charge colours, A on 12,34 and B on 01,23,45. Each holder counts continuing records including waits. The preparation below **changes the reference** in the weak-message experiment. The original uniform colour reference has [no pair modular gap](../row_27/weak_area.md#do-the-existing-colour-clocks-supply-this-reading).

With probability a draw one of the 28 colour counts for six places uniformly. Prepare the normalized equal superposition of its distinct arrangements. Otherwise choose one of the 729 colour words uniformly. Forget the draw. In formulas, with Πᵣ the symmetric projector,

    ρ = (1−a) I/729 + a Π₆/28,       x=a/(1−a).

The reference is stationary on each turn. Its r-place marginal is (1−a)I/3ʳ + a Πᵣ/binom(r+2,2). The symmetric component has symmetric support and is invariant under common colour rotations, hence is uniform there. The checks take partial traces directly. For the [outer, middle, inner and even inner changes](six_radii.md) take ρ+tR, with R the corresponding marker preparation minus the dephased one. Use t=1/256. At the selected a below, the minimum eigenvalue is at least (1−a)/729−t/6 > .0002049. The reference, colour basis, repeated copies and joint terminal instruments are supplied.

1. On all pairs measure p, the probability of odd exchange. One minus twice the equal-colour frequency in a shared random choice of four bases gives p. Check the reference multiplicities by resolving six even and three odd outcomes. Then p=(1−a)/3 and the logarithmic gap is s=ln[(1−p)/(2p)]=ln(1+3x/2). On the fixed reference the modular step of magnitude π/(2s) gives exactly the relative phase −i of the free exchange, after removing a common phase. Its sign on effects follows the [ordered clock calculation](pair_clock.md).
2. For the entropy comparison, resolve **all** outcomes of the pair and triple registers on fresh copies, including those outside the symmetric sectors. On triples use a basis resolving the symmetric, mixed and alternating spaces of ranks 10,16,1. Each complete list has entropy H in nats. Take the derivative at t=0. The slope is −Σ δpⱼ ln pⱼ. It only needs sector sums after the reference equality within sectors is checked. A [product measurement](pair_triple.md#local-terminal-measurements) also recovers these sums. The tests compare the derivatives to two-sided entropy differences.
3. On other copies measure the [local energy score](pair_pressure.md) with either order starting from the identical input. Average the two scores at each holder. These are separate preparations for the two orders. On the stationary marker comparisons the two means already agree.

## 1 · The pair predicts the triple

Let Pᵢⱼ=(I−Swapᵢⱼ)/2. On a triple put C=P₀₁+P₁₂+P₀₂. Starting with left neighbour a and other neighbour b, the operator for the centre score is Pₐ+2Tₐ†P_b Tₐ, Tₐ=(I+i Swapₐ)/(1+i). Reversing the order and averaging cancels the commutator and conjugates each neighbouring sign to the outer one. The result is C on every input. At an end the score is twice the only adjacent odd probability.

The eigenvalues of C are 0, 3/2 and 3 in the three sectors. Thus I−Π₃=2C/3−Π_alt. The two entropy derivatives are

    δH₂ = s δp,
    δH₃ = ln(1+27x/10) [ (2/3) δ⟨C⟩ − δ⟨Π_alt⟩ ].

Every tested marker change uses only two colours, so its alternating response vanishes. Demand the **same coefficient per score unit** on the pair and triple comparisons. This is a testable choice of normalization. It requires

    (1+27x/10)² − (1+3x/2)³ = x(9/10 + 27x/50 − 27x²/8) = 0.

The unique positive solution in the specified family is x=(6+16√6)/75, a=.3759975505. Hence p=.2080008165, **s=.6438711752**, and the step magnitude is 2.4396127476. This fixes a preparation by a consistency condition. The dynamics have yet to select it.

At each interior holder the predicted derivative is s times the measured mean score change. At the ends use twice the pair derivative. The tests check all six comparisons for all four changes. At 290 the outer and inner predictions are s/12 and s/6. The outer change leaves both adjacent pair rates unchanged. Including the comparison between 291 and 481 matters.

The [two rounds of weak messages](../row_27/weak_clock.md) still give the same directed differences. By linearity each pooled source difference is now half the earlier one at t=1/128, for every permitted gap. Subtract the **propagated** blank, which now changes under the apparatus. The stationary entropy and modular identities apply to the unprobed copies. These calculations supply neither a proper rate per count nor a nondisturbing clock.

## 2a · An exclusion with a failing control

At the same initial stop take the variation |123111⟩⟨123111|−|111111⟩⟨111111| on fresh copies about ρ. Use the first triple. The measured changes are δ⟨C⟩=3/2 and δ⟨Π_alt⟩=1/6. This gives **5s/4** for the entropy slope, in place of **3s/2**. This comparison makes no stationarity assumption about either word. Adding an alternating term to the total score also has a [separate conservation problem](pair_triple.md).

**Why changing just the reference cannot extend this equality to all inputs.** Require one s>0 on all three pairs of one triple and the triple itself, each with the complete outcome basis just specified. Assume positive outcome probabilities and all trace-free variations available on that triple. For each register, transferring probability between any two basis outcomes makes the reference probabilities proportional to exp(−s times score). Each pair must have p=1/(1+2 exp s). Put y=exp(−s/2). The three per-outcome triple weights are proportional to 1,y³,y⁶. Since the three pair means sum to the mean of C, consistency requires

    y²/(y²+2) = (8y³+y⁶)/(10+16y³+y⁶).

Clearing denominators gives 2y²(y−1)²(y²−2y−5)=0, impossible for 0<y<1. This sum argument requires no assumption about coherences. A single pair alone would not suffice. The result leaves open restricted variations, different boundary weights, timed registers such as the [earlier three-holder test](patch_charge.md), and geometric weighting of a regional stress.

**2b · Scope.** The selected preparation unifies the contact phase and the regional *first derivatives* for the marker comparison. It does not prove fixed-proper-volume stationarity, identify these three-holder regions as proper balls, or establish the stress under a calibrated strain. The nonzero modular parameter calibrates a registered gate. Its value alone cannot give the [independent time standard](../row_27/weak_area.md#what-a-second-standard-would-fix).

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_joint_clock"
~~~
