# What survives cancelling the companion?

**OW-13/14/15 · 2a.** On two opposed transfers the mean switch cost
on the last link sums to zero. The later measured price rises by
**.11361 radians per sweep**. One earlier phase control reverses that
response while preserving the end readings through the next encounter.

[Replay](balanced_visit.py) · [Rates and prices](balanced_visit.json) ·
[Checks](test_balanced_visit.py)

**2b.** Use the [seven receivers' ten homes](../baryons/GUIDE.md),
v5 job `20261216-v5-r13952-02`, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
These are simulated follow-ups. Supply the [N and P lines](BRIDGE.md),
two singles of each name, coherent prefix fields, zero exterior,
parked faces and shortcut, isolation and matched continuing counts.
The left seats at A,B,C,D are (6,2), (7,1,5), (4,0), (3), including
waits. Eⱼ is the rightward cut at j in thirds.

## Equal numbers of admitted trials

At B, count 2, ask only E₇ = 3 at 1557806851–1557806850. Keep
the refusals in the admission counts. The yes rates are .069642 N
and .083061 P. This **changes** both preparations. On yes, the last
pair, ending at 1557806862, is 54 on N and 45 on P. Compare the two
conditional means with equal weight, one of each per pair. No
interaction or simultaneous clock between copies is needed.

On fresh admitted copies either open link 8 once at C or leave it
parked. Keep its electric price throughout. The two orders have the
same hop probability $h=h_9=.49969808$, where
$h_j=(g\sin w/w)^2$, $w^2=g^2+(j/216)^2$, $g=π/4$, for a squared
cut change of magnitude j. Use the [matched calibration](../row_04/WAIT_CLOCK.md).
Opening shifts the two E₈² means by $+9h,-9h$. Equivalently, on
separate trials the two [odd rates](../row_13/OUTWARD_WORK.md)
move from .5 each to .473490 and .526510. The net switch contribution,
π/2 times the odd decrease, cancels **in the sum of means**.
Individual attempts can be unbalanced. Restricting to both orders
switching would balance the two final electric squares exactly,
but would select outcomes. The main comparison uses every admission.

**Held bit.** At 5, holder 1557806851 sees 5 with rates
$r=.031754$ and $s=.005608$ on N and P. At 6, E₇ can reach 6
only by exchanging 54 on seats 7,8. The last turn at 8 factorizes
from seats 0–7 on the admitted input, and the parked companion
distinguishes the two orders. Thus the E₇ = 6 rates on parked N,
parked P, opened N, opened P must be
$h_{27}(0,s,hr,(1-h)s)$. Opening raises their sum by .00650.
Use separate stops. No intermediate charge copy is needed.

## A delayed test

Park 8 again immediately after C. After D apply the
[independent random delay](UNIFORM.md).
At each of four successive offsets read all nine squared cuts divided
by 108 and, separately, π/2 per odd answer on each active dressed swap.
Sum the four means. Repeat with a supplied phase flip on odd E₁ just
after D at 1557806144–1557804672. This commutes with the preceding D
and following A generators. It cannot affect the held bit at 6.

| Control after 4 | Park N | Park P | Open N | Open P | Open minus parked sum |
|---|---:|---:|---:|---:|---:|
| Ordinary | 5.55405 | 6.24603 | 6.11041 | 5.80327 | +.11361 |
| E₁ flip | 6.52281 | 6.60062 | 6.89029 | 6.19565 | −.03749 |

Let $D_{ij}$ denote this price starting on i and ending with the
companion of j. All later questions preserve E₈. Retention at C
gives the parked output up to phase. Therefore the contrast equals
$h(D_{NP}+D_{PN}-D_{NN}-D_{PP})$. This identity also holds for
any common two-order unitary on 8 acting independently of the first
eight seats. Its off-diagonal probabilities coincide by unitarity,
and each retained order acquires only a scalar. Hence changing that
turn alone can reduce the signal to zero but cannot reverse its sign.
The claim of zero net switch cost uses the registered generator.

Every additive starting and destination price cancels, including
any constant companion price. The nonzero result excludes
$D_{ij}=u_i+v_j$ for these delayed readings. It cannot
order the isolated masses. A [charge price](../baryons/REACTION.md)
still shifts the nine against its companion with zero effect on the
neutral sum. Neither activation costs elsewhere, the guard and control
apparatus, nor an independent battery or breakup threshold are measured.

Under the [finite delay bounds](UNIFORM.md#finite-bound-and-replay)
the error per price is below .0031 (norm below 25, averaging both
destination sectors). Require .005 total per conditional price,
including preparation, guard and calibration errors. An error of
.00004 per odd rate and mean E²/36 uses less than .001 of this.
The two contrasts then exceed +.093 and fall below −.017 respectively.
The held bit sum stays positive at .001 error per conditional rate.
These are required resolutions. The receipt uses hundred-millionths.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_14
.venv/bin/python -B -W error -m "$p.balanced_visit"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_balanced_visit"
~~~
