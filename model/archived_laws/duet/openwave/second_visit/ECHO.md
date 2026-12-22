# One returning single carries a phase sign

**The two tags match with probability .77847 when both are 0 or
3.** Removing the single's phase gives .5 with the same probability
of qualifying. The
detector reads the single sent back from 6. The surviving double
or vacancy travels the other way.

[Independent calculation](echo.py) · [Predicted probabilities](echo.json).
From the repository root run
`python -B -m model.candidate_laws.duet.openwave.second_visit.echo`.
The calculation uses the native two-hand instrument and a full
225-coordinate linear solve. It makes no random draws.

## 2a · What 0 and 6 compare

Place the sign at 0 and its opposites at 1, 4, 15 and 16, with
singles elsewhere. At 0 use ground, elsewhere upper $e_4$. Give
0 and 6 price 3.5, all others 3. Start with blank seams. Match a
0→6 launch on the first jointly ready offer touching either home
and require tag 4 at 0. Keep all refunds to 0. Also report the subset
that refunds on **6's first subsequent ready mark**, including any
number of waits. These are
conditions on the free lottery. No setting or answer is forced.

No hold can precede a first-mark refund. The single at 0 remains upper
$e_4$ up to a scalar since both other load contacts are unfunded.
After refund the signed traveller is at 0. The single now at 6
registers tag 0 or 3 with probability .02423623 each, or 4 with
probability .95152754. Sum every work label. In all three cases
the traveller has the same preparation and both prices are 3.5.

Keep every subsequent offer until the first price or load change
at either 0 or 6. Score the shared event if it is a 0–6 transfer
or donation. All other endings are one miss category. The pair
can verify a shared ending by checking both local histories since
their refund. The comparison needs no order between disjoint misses.

Score a tag as +1 on 0, −1 on 3 and zero otherwise. On a new
0→6 departure use the new single's tag at 0. Set this second
score to zero for every other ending, including donations. The
next table conditions on a **first-mark** refund and its tag.

| Initial sign | Refund tag at 6 | Shared ending | New departure | Mean second score |
| --- | --- | ---: | ---: | ---: |
| Double | 0 | .201476 | .154070 | +.070770 |
| Double | 3 | .201476 | .154070 | −.070770 |
| Double | 4 | .213635 | .163368 | 0 |
| Vacancy | 0 | .201477 | .154071 | +.092248 |
| Vacancy | 3 | .201477 | .154071 | −.092248 |
| Vacancy | 4 | .213636 | .163368 | 0 |

Pooling all refund tags gives shared probabilities .21304537
and .21304623. The mean product of the two scores is .00343041
and .00447149 per first-mark refund. These are conditional
probabilities and means, with no claim of sample precision.

## All refund ages and the same selection rule

An informative pair requires 0 or 3 on both the refund at 6 and
the new departure at 0. Let $M,L$ count matches and mismatches
as probabilities per refund, with every other outcome worth zero.
Then $M-L$ is the tag product mean. Divide $M$ by $M+L$ for
agreement. Combine the two equally frequent launch signs by pooling
their joint probabilities before dividing.

| Refund ages at 6 | Double agreement | Vacancy agreement | Pooled agreement | Informative per launch |
| --- | ---: | ---: | ---: | ---: |
| All | .741764 | .815170 | .778467 | .001244340 |
| First mark | .741820 | .815197 | .778509 | .000545661 |

The 65,536 launches per sign in [the separate sample](sample.json)
give 55/69 and 46/60 matches across all refund ages, or **101/129**
pooled. The first-mark subset gives 21/28 and 25/29, or **46/57**.
Sum counts with cause 0 and both tags in $\{0,3\}$. For the second
line additionally require $n=1$. This subset overlaps the first line.

**The number of informative pairs is low.** The predictions are
163.10 and 71.52 respectively. The probability of at most 129
in the first line is .00328 from the convolution of two binomial
laws, one per sign. This descriptive comparison uses the observed
cut after inspecting the sample. The agreement fraction does not
resolve this discrepancy.

## 1 · Independent calculation

Sum the initial waits on the triplet at 6 by multiplying entry
$ij$ by $R_i\bar R_j/(1-W_iW_j)$ with the native ready and wait
amplitudes at 3. The ready partner and refund setting have constant
probabilities on that mark. To include all ages, call the summed
wait-to-ready map $D$ and the opposed hold turns $H_6$. At each
mark a given jointly approved setting on one of the three load
edges has probability $q=13\exp[(\gamma-3)/16]/165$. Five settings
end this visit. One holds both hands and rotates the upper single
at 0. From the first ready input, sum the entire series with

$$
q\{I-D[(1-6q)I+qH_6]\}^{-1}.
$$

Its trace on the input gives the refund probability $1/5$.
The first-mark term alone has weight $q$. Keeping both hands here
preserves correlations between the hold count, the travelling
triplet and the refund tag. Apply the refund instrument and retain
the full triplet at 0 and all five components of the single at 6.

In units of 1/1200 the offers touching 0 alone, 6 alone and both
have weights 85, 85 and 80. Unrelated contacts preserve prices,
loads and upper scores. Let $R_j,W_j$ now denote **unnormalized
filter maps** at price 3.5, $d$ upper readiness at 3, $H$ the two
turns on an approved hold. Sum surviving offers without and with
a ready mark at 0, respectively.

$$
250 B=85W_0+85W_6+(85-4d)R_6+80 W_0(R_6+W_6),
$$
$$
250 C=(85-56d)R_0+80R_0W_6+50R_0R_6+13H R_0R_6 .
$$

External losses have weights $56dR_0$ and $4dR_6$. The first
includes four strict settings and two donations. The latter counts
two donations, even before the first mark at 0. For a normalized
refund preparation $X$ form
$Z=R_0R_6(I-B-C)^{-1}X/250$. Shared endings have probability
$17\operatorname{Tr}Z$, departures $13\operatorname{Tr}Z$. A
uniform positive chance of joint approval ensures termination.

Tags 0 and 3 prepare $(e_0\pm e_3)/\sqrt2$ at 6. Every surviving
operation preserves the distinction between the triplet and
doublet blocks. Reversing their relative sign leaves all timing
and exit probabilities unchanged. On departure the single turns
and travels to 0, where the native phase analyser mixes these
blocks. Summing its noisy work labels multiplies this cross term
by $(2+2\sqrt{22})/15$. For either age selection the two refund
labels have equal weight, and flipping the upper sign exchanges
their entire conditional inputs. Dephasing at 6 replaces both by
their average, retaining the earlier label. Their identical
departure distributions then give equal match and mismatch
probabilities, with $M+L$ unchanged. This isolates the single's
memory. It supplies no independent phase measurement of the moving
sign.
