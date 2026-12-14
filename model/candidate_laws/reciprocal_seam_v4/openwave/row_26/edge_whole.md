# Does the conserved local sum give the five-holder entropy slope?

**No positive gain works for the whole entropy on the calibrated triple reference family.** At the [supplied gain](edge_calibration.md) there is even a stationary change that preserves every adjacent pair, the conserved score and the three triple slopes, while the entropy of the five-holder register has slope **+.00907944 nats**. One needs a measurement beyond those slopes to describe the whole register.

[Calculation](edge_whole.py) · [Frequencies and integer bounds](edge_whole.json) · [Independent checks](test_edge_whole.py) · [Corrected sum](test_edge_sum.py)

## 2a · A comparison at one visit

Use the [Level 4 path](shared_relays.md) 291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are prepared follow-ups with all three colours, held exterior and no interventions before each chosen reading. Before A, use separate copies.

* Observers 291 and 481 record their own [colour repeats](live_source.md) across the upcoming contacts. Write their rates as rₒ and rᵢ. The corresponding outer and inner odd rates are x = 3−4rₒ and y = 3−4rᵢ.
* The middle three observers 290,481,483 resolve their [four branches](full_branches.md) with the right contact first. Write L,H for the total probabilities of the two mixed branches, eight labels apiece.

Let Q denote the [conserved five-holder sum](source_transport.md), measured independently by five consecutive active settings on fresh copies. For **every** normalized preparation of the form f(Q) with nonincreasing weight per eigenvector,

    0 ≤ L−H ≤ 6(y−x) = 24(rₒ−rᵢ).

Here are the simulated responses. The first preparation is the compatible local reference at g = .15716358…. The second assigns the whole register weights proportional to exp(−gQ).

| Preparation | Outer repeat | Inner repeat | L−H | Mean Q |
|---|---:|---:|---:|---:|
| Local reference | .69076346 | .69076346 | .09780395 | 3.08029985 |
| Whole exponential | .69060435 | .68356816 | .07664086 | 3.20115273 |
| Matched control | .69076346 | .69076346 | 0 | 3.08029985 |

The first row violates the upper bound by over .0975 using the [rational calibration](test_edge_calibration.py). Absolute errors of .001 per rate cost at most .050 on the difference. The control shows why equal repeats alone do not exclude all nonincreasing weights.

## Why the obstruction holds at every positive gain

For any sweep-stationary input the four odd means are x,y,y,x in either visit phase. The [five-visit formulas](source_transport.md#five-visits-suffice-on-every-input) give Q mean 9x+4y. The end and middle triple branch costs h in the [local calibration](edge_calibration.md) have means 4x+3y and x+6y respectively. Thus identical h distributions imply x=y, even without assuming that each triple has lost its coherences. Their required per-label exponential probabilities at any common positive local gain give L>H.

A faithful whole reference ρ satisfying δS₅ = t δ⟨Q⟩ on every traceless variation must obey −log ρ = tQ + constant by the entropy derivative. Even **stationary variations alone** suffice if ρ is stationary. The difference commutes with the sweep, so its traceless part is itself an allowed direction. This uses the full quantum entropy, equivalently its slope in a complete eigenbasis reading of ρ. For t>0 the exponential is a decreasing function of Q. It cannot give the two required local observations. The two gains need not agree.

**Finite proof of the bound.** Q commutes with the sweep. Within each sweep eigenspace it equals the compression of 9 times the outer plus 4 times the inner odd projector by the stationary mean identity on every vector there. The [full-colour calibration](full_branches.json) resolves these compressions, including the double phase −1 where both compressed odds are diagonal in the indicated basis. Its column named Q is a *middle* score, so we use its x,y columns instead. In increasing order of the 21 distinct costs 9x+4y, sum each of

    y−x,    L−H,    6(y−x)−(L−H)

over the first k multiplets, counting multiplicity. At k=1 the fully symmetric space gives zero. At k=21 all three traces vanish by equal ranks. At every intermediate k all three are strictly positive. The [integer check](edge_whole.py) subtracts 26 table units from adjacent cost gaps and 2,2,14 units per included label from the three sums, allowing the full 10⁻⁹ calibration error. Gaps remain above .045 and the first sums above .625. A decreasing weight is a nonnegative combination of these initial segments. This proves the bound and forces x<y for a strictly decreasing weight. Equality of the repeats allows only a uniform mixture plus extra weight on the symmetric space in this class.

## A held entropy difference at fixed score

Let p=.23694614… be the measured reference odd rate. Mix the uniform 243-word trial with probability 3p and the uniform fully symmetric trial with probability 1−3p, forgetting the choice. The latter can be prepared by averaging five copies of a common pure colour over common rotations. Both terms are stationary. Their mixed pair tables agree with the reference by rotation symmetry and equal odd probability. The corrected sum and each triple slope vanish in this direction, although the mixed branch probabilities change.

On independent copies resolve all 243 outcomes in a supplied eigenbasis of the local extension ρ. Weight each change in outcome frequency by minus the natural log of its reference probability. This gives the stated whole slope per unit admixture. The test checks it by differentiating the entropy numerically as well. At fixed weights, total variation error .0005 per distribution costs less than .0072 nats for the contrast since every reference probability exceeds .00079. Preparing that basis and calibrating its probabilities are additional requirements.

**Scope for G2.** The [instantaneous contact test](full_stress.md) used a different source. Here Q is conserved even on moving inputs and includes ordered comparisons. Its corrected local entropy identity survives. Identifying it with the full five-holder entropy on this domain fails. Restricted geometric variations, a different bulk register or an unresolved entropy measurement require their own comparison. No proper area, volume or gravitational coupling is inferred.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.edge_whole"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_edge_whole"
~~~
