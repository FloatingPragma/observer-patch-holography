# Does holding the far pair change the first exchange?

**2a · OW-23.** A four-setting comparison on the same first pair bounds the
difference of the highest and lowest mode prices below $4\,10^{-7}$ in
exchange units, **if** changing the released set and moving an exterior
supply have additive effects on the local price. Without that calibration
even a site price linear in charge can hide any slope. Adding a third
charge species cannot resolve this ambiguity.

[Native replay](site_gate.py) · [Probabilities](site_gate.json) ·
[Controls](test_site_gate.py) · [Fixed-exterior contrasts](site_free.md)

## The two switches

**2b.** Use the [registered World line and branches](cut_modes.md#four-homes-and-three-cut-readings)
on Level 202 job `20261216-v5-r13952-02`, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Add 1597150000 to $A,B,C,D=1115,1113,1118,1106$ respectively.
Observer 0 is C. The echo ruler identifies the three successive segments.
Supply isolation, repetition, work and the following initial preparations
on fresh copies. No later operation changes the release on a running copy.

* Park positives $n=(e,3-e+x,1-x,2)$ on the four branches, in order
  from their roots, with $e=1$ and $x=-1,+1$. Prepare 4554 or 0654.
  Both have rightward fields $(e,x,-2)$ in thirds. Check these separately.
* Release the line or just AB. On the pair trial hold C,D and both
  remaining links outside. The parked supply and rightward edge at B
  then give an effective supply $n_B-x=3-e$ at B. Check the entire
  boundary account against both outgoing orders. Only released edges
  receive the [primary pass](../../SPEC.md#primary). The additional
  primary offers on the line see two singles, preserving both orders.
  At A's first subsequent visit only AB acts, in either trial.

A counts charge $-3$ with probability $p$ from 45 and $s$ from 06.
Both private strict outcomes give the same signed pair with dressed
link readings. As in the [action derivation](README.md), for a real
exchange with diagonal price $U$ in exchange units,
$$
 t=(s-1/2)/p=(U_{54}-U_{45})/2 .
$$
Each setting needs the same nonzero transfer, exchange convention and
diagonal for the two launches. A common exposure multiplier within the
setting cancels. No frequency lift, comparison of elapsed times or
assumption of price additivity across different species is needed.

## The inferred coefficient

Allow the line price $E^T K E$ with symmetric $K$ fixed in exchange units.
The isolated pair may have **any** link price depending only on its own
field. In addition allow a nuisance half-difference of local prices
$u_e(x)+v_e(\text{released set})$. In particular the background may
change the local price by any amount provided that shift transfers to
the pair. The 54 order subtracts 3 from $E_0$. Thus
$$
 t_{\rm line}^{\rm field}=(9/2-3e)K_{00}-3xK_{01}+6K_{02},\qquad
 R(x)=t_{\rm line}-t_{\rm pair}=r_e-3x K_{01}.
$$
So $K_{01}=[R(-1)-R(1)]/6$. All four settings are necessary in this
two-by-two design with free additive offsets. Any three ratios
fit arbitrary offsets at either proposed slope.

Let $L=DD^T$ for successive differences $D$ on the **four-home** line.
For a price depending only on this ruler write $K=f(L)$,
$f(λ)=a+bλ+cλ^2$ on its three modes. Then
$$
 K_{01}=-b-4c,\qquad
 f(2+\sqrt2)-f(2-\sqrt2)=-2\sqrt2 K_{01}.
$$
This measures the extreme mode difference directly. Combining it with
$c$ from the [two lower comparison](site_free.md) also separates $b$
when $K$ transfers. Without the spectral assumption the reading
still tests the adjacent-link entry.

All four simulated settings yield $p=.49996645$, $s=.50884135$,
$K_{01}=0$. Hold back the middle setting $x=0$. Adding the mean of the
two $R$ values to the middle pair ratio predicts the line ratio
$.01768388$ within $10^{-12}$. The second bias $e=2$ reverses the
strict excess while preserving $p$. Copying the first outgoing link
before the release at $e=1,x=0$ gives $s=.5$.

At $10^{-7}$ absolute error per probability the ratio error is below
$2.1\,10^{-7}$, since it is at most $(1+|t|)10^{-7}/(p-10^{-7})$.
Hence the entry error is below $1.4\,10^{-7}$ and $|b|<3.3\,10^{-7}$
using the earlier $|c|<4.7\,10^{-8}$. These are required resolutions.
Any uncalibrated contribution to the numerator from a joint change in
the site price adds one sixth of its magnitude to the entry allowance.

## A control that passes every full-line test

Add $βL$ on each released path and give its charges a potential
$-2βn_i q_i$, using the same physical parked stocks for the two releases.
On the line the extra price reduces to a scalar. With $β=.01$ at $e=1$,
the pair ratio shifts by $-3βx$. Its strict rates are **.52383031 and
.49384214**. The measured contrast recovers $K_{01}=-.01$.
This changes only the candidate interpretation used as a control.

Now let the potential follow the **effective** exterior $N_i$ of each
released tree. Gauss balance gives $D^T E=-(q+N)$, so
$$
 β E^T L E-2β\sum_i N_i q_i=β\sum_i (N_i^2+q_i^2).
$$
The right side is fixed by the exterior and the released inventory.
Every swap preserves it. Within each such sector the propagator changes
only by a scalar on every layer. This works for vacancies, neutral
uppers and all other single charges with **one linear rule**. Even
charge-linear additivity is therefore insufficient. On the pair this
replaces $n_B$ by $3-e$, hiding the previous signal exactly.
Separating the two interpretations requires a constraint on the local
price when a link is held, or an independent reading of just one
payment. The specified [release](../../SPEC.md#release-and-detection)
has no such additional potential. The inferred bound tests its response
in the stated comparison class. Physical momentum and a running
threshold from the lightest charged excitation remain open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.action
.venv/bin/python -B -W error -m "$p.site_gate"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_site_gate"
~~~
