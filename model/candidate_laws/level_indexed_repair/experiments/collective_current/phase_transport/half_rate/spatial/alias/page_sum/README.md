# What if energy adds over every observer’s book?

**2a · OW-03/30 · Retrospective.** No sum of 52 separate notebook readings can give the one-particle energies of the [wave fit on a square](../FIT.md). Changing the speed and allowing extra spatial turns gives a different fit with exactly such a sum. Both reproduce the same three observers' sampled signs.

[Books](../../../independent_time/books.json.gz) · [Clock differences](../correlation/README.md) · [Exact checks](read.py)

## One sum rule

Use both bounded Level 202 scans separately. Keep the centre launch fixed at first or opposite. Write $i,j$ for whether the left and right launches differ from the centre. At **each** worker, the two complete free pages on 00 and 11 are the same pair of byte strings as on 10 and 01, including multiplicity. This is the [single-page comparison](../QUARTER.md). The checker repeats it on all 52 workers and both centre choices.

Let each worker convert its page to a real number by any fixed function of its own. Add those numbers, allowing a common offset. In order 00, 10, 01, 11 write the totals $a,b,c,d$. Then

$$
a+d=b+c.
$$

This includes nonlinear comparisons between dates on one page. Joint operations across pages, other stations and measurements on new copies lie outside the argument. For the interpretation below assume **one excitation per preparation**, $E=\hbar\omega$ with common units, and 00 at rest. Measure energies in units of $\pi\hbar/T$ for primary period $T$. The proposed harmonics $1,5,5,7$ violate the equality by two.

## What geometry excludes

Suppose the three nonzero wave vectors are $p,r,p+r$ and the common speed is $v>0$. Massive dispersion and additivity require

$$
2v^2 p\cdot r=d^2-b^2-c^2+a^2=2(b-a)(c-a)>0,
$$

using wave vectors in units scaled by $T/\pi$. Orthogonal increments fail at any nonzero lengths and on every temporal alias. For nonorthogonal increments the required cosine is $\sqrt{(b-a)(c-a)/[(b+a)(c+a)]}$. A rectangular arrangement of readers alone does not imply orthogonal increments.

**Even unrelated spatial aliases fail at the original gap and speed.** Keep $a=1$, $q=(vT/D)^2=24$ for arm length $D$, and the fit’s two-dimensional integer wave vectors in units of $\pi/D$. Allow all extra whole turns. A single flip requires one odd and one even component, so

$$
n=x^2+y^2=(b^2-1)/24
$$

is odd. Hence $b$ is 3 or 5 modulo 8, and $b^2=1$ modulo 3. Suppose $b=1$ modulo 3. Factor $n$ as follows.

| $b$ modulo 8 | Two odd coprime factors | Factor congruent to 3 modulo 4 |
|---|---|---|
| 3 | $(b-1)/6$ and $(b+1)/4$ | First |
| 5 | $(b-1)/12$ and $(b+1)/2$ | Second |

The indicated factor contains a prime congruent to 3 modulo 4 to an odd power. Coprimality leaves that power odd in $n$. This is impossible for a sum of two squares. Such a prime dividing $x^2+y^2$ divides both $x$ and $y$ since $-1$ has no square root modulo it. Removing pairs of prime factors proves the assertion. Thus both $b,c$ are $-1$ modulo 3. Additivity makes $d=b+c-1$ divisible by 3, contradicting $d^2=1+24N$ for integer $N$. This argument needs integer spatial phases and no unmeasured transverse component. A threshold sign alone supplies neither.

## A fit that survives the sum rule

Keep the same chart, primary period, gap and intervening half interval. Set $q=16$ instead. In the [travelling cosine](../FIT.md#four-plane-waves-and-a-standing-component) substitute the following waves.

| Flips | Spatial vector | Harmonic |
|---|---|---:|
| 00 | $(0,0)$ | 1 |
| 10 | $(1,2)$ | 9 |
| 01 | $(2,1)$ | 9 |
| 11 | $(3,3)$ | 17 |

Each vector gives the same corner signs by parity and satisfies $h^2=1+16(x^2+y^2)$. The harmonics are $1+8(i+j)$. The [two local counts](../correlation/README.md) give $i=|N_{65255}(34)-50|$ and $j=|N_{65165}(42)-62|$. This constructs a page sum. **The conversion factor eight was chosen for the fit.** No purchaser measured that energy.

For the other 56 settings keep the original corner completion and coefficients. In the standing component $B$ replace its spatial argument coefficient by $\pi\sqrt{3/q}$. This gives harmonic two and a nonzero interpolation denominator. All 3,840 later signs on both scans still agree. Mixed preparations generally use multiple modes. No energy sum is claimed for those mixtures.

## What could distinguish the fits?

At a quarter period all four new odd modes agree with the independent local oscillators on the three readers. At one eighth of a period the two single flips instead have the opposite central signs to those oscillators. This is an unmeasured prediction of this **particular** fit.

In fact, let any finite proposed sample dates be rational multiples of $T$ and let $m$ be a common denominator. Put $s=4m-1$, $h=s^2$, $q=2(h-1)$. Use spatial vectors $(2m-1,2m)$, $(2m,2m-1)$ and their sum. Their harmonics are $h,h,2h-1$, again additive with rest harmonic one. The single squared length is $(h+1)/2$ and the double squared length is $2h$. Since $h-1$ is divisible by $8m$, the normalized cosine of every odd mode agrees with the local oscillator at **every proposed date** at the three readers, up to its fixed corner sign. The same $B$ interpolation works. The construction allows a new speed for each grid. Independent speed, energy or harmonic bounds would restrict it.

Run `python3 -IBS read.py`. The finite checks use integer congruences, exact rational amplitudes and the original receipt records.
