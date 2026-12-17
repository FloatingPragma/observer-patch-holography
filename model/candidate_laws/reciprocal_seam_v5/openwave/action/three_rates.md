# Three exact rates identify the contact action within its family

**2a · OW-23, OW-13 and OW-15.** Two charge contrasts, one local
visit and three probabilities suffice to identify the magnitudes of
both coefficients and their relative sign. No maximum frequency,
second visit, balanced auxiliary link or short-time approximation
is needed in the **ideal probability** argument. This is a theorem
about the v5 prediction. A finite sample still needs error bounds
and an allowed frequency range.

[First two measurements](polarization.md) · [Third measurement](lifts.md)
· [Source action](README.md#action-fixed-by-the-registered-contacts)
· [Polynomial and control checks](test_three_rates.py)

This shortens the [four-rate argument](../baryons/TRANSFER.md#why-exact-uniqueness-needs-a-precision-caveat).
The strict birth replaces two second-visit measurements with one
first-visit comparison and resolves the relative sign. The elimination
of the extra turn counts uses the same transcendence argument.

## The readings

**2b.** Use the registered isolated pairs of Level 202 job
`20261216-v5-r13952-02` shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Use fresh follow-ups, the same zero internal field, fixed exteriors
and a single matched visit per holder after release.

* At 1513561408–1513561920 record the first holder's lower charge
  after a sharp start and after a strict birth. Denote these
  probabilities by $p_3,s_3$. Keep both collar outcomes and preserve
  the relative sign of the strict birth.
* At 1510291373–1510291365 record the switch probability $p_1$
  from the sharp start. The indices 3 and 1 give the absolute
  charge differences in thirds.

In the [registered two-coefficient action](../../SPEC.md#release-and-detection),
assume common exposure and exchange convention, with $g>0$. For
$w_q^2=g^2+q^4\chi^2/4$ the two-order exponential gives

$$
p_q=(g/w_q)^2\sin^2 w_q,\qquad
\chi/g=2(s_3-1/2)/(9p_3).
$$

The latter ratio is positive for the tested orientation. Reversing
both generator signs would give identical probabilities on these real
inputs. A common scalar action also drops out.

## Uniqueness at the registered probabilities

Let $g_0=\pi/4,\ \chi_0=1/108$ be the values whose **predictions**
we want to distinguish. Suppose another permitted pair gives exactly
the same three probabilities. Since $p_3>0$, the ratio forces the
other pair to be $\lambda(g_0,\chi_0)$ for $\lambda>0$. This removes
the amplitude ambiguity in both sharp readings.

Write $x_q=w_q(g_0,\chi_0)/\pi$. The zeros and aliases of the
squared sine give integers $m,n$ and signs $s,t\in\{-1,1\}$ with

$$
\lambda=s+m/x_1=t+n/x_3.
$$

Set $z=1/(216\pi)^2$, $A=x_1^2=1/16+z$, $B=x_3^2=1/16+81z$.
By [Lindemann's theorem](https://encyclopediaofmath.org/wiki/Lindemann_theorem),
$\pi$ is transcendental, so $z$ is also transcendental.

* Equal signs imply $m^2B=n^2A$. Comparing constant and linear
  coefficients forces $m=n=0$, hence $\lambda=1$ by positivity.
* For unequal signs, $h=t-s$ is nonzero. Squaring
  $h=m/\sqrt A-n/\sqrt B$ twice gives the necessary condition

$$
(h^2 AB-m^2 B-n^2 A)^2-4m^2n^2 AB=0.
$$

Its left side is a rational polynomial in $z$ with nonzero leading
coefficient $81^2 h^4$. Thus it cannot vanish. This excludes all
remaining branches in the stated family. The argument uses a property
of the target probabilities. It does not infer the transcendence of
a number from a finite journal.

## A control on the third reading

Multiply both coefficients by $\pi/w_3-1=2.994382899\ldots$ evaluated
at the registered values. Both first-holder rates agree exactly at
contrast 3. At contrast 1 this rival predicts .50435322 instead of
.49999627. The [sample](../row_04/pair_window.json) gives .49999629.
The third comparison separates these settings. Arbitrarily large
common multipliers still return arbitrarily close to every fixed
finite set of probabilities. [Six finite readings](lifts.md) give a
bounded exclusion with their stated frequency ceiling.

What this fixes is the dimensionless action per matched visit **within
the specified family**. The data do not determine an interpolation
among all local generators, absolute duration, a continuum Lagrangian,
a mass zero or a physically running coupling.

~~~sh
d=model/candidate_laws/reciprocal_seam_v5/openwave/action
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true "$d/test_three_rates.py"
~~~
