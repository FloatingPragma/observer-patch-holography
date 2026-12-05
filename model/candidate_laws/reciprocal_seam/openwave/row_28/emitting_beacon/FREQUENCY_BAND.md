# An emitting beacon's held frequency, with nonuniform clock readings

**The inference is conditional on a stable freely comoving emitter, prompt
optical propagation, a proper reception clock, and the expanding constant-$H$
flat FLRW branch.** The central receiver does not need a common zero with
a second clock.
No material-book version enters the inference. The experiment below tests
the reader and its false positives, not those physical attachments.

## Freeze the first three observations, predict the fourth

Let $r$ name a reception on the central clock, $s$ its emission on the
reconstructed comoving time description, and $K>0$ the normalized fixed
radial separation. The integrated radial light flight gives
$e^{-Hs}=e^{-Hr}+K$. Differentiating with respect to reception time gives
$ds/dr=e^{H(s-r)}$. An independently stable emitted phase frequency
$\nu_e$ then gives the inverse received frequency

$$
Y(r)=1/\nu_r = \frac{1}{\nu_e}\big(1+K e^{Hr}\big).
$$

On a local clock lattice of quantum $\delta$, write
$Y_i=A+B g^{n_i}$, with $g=e^{H\delta}$, $A=1/\nu_e$, and $B>0$.
The arbitrary receiver clock origin changes only $B$. On ordered, possibly
unequal gaps, define $S_g(a,b)=\sum_{j=a}^{b-1}g^j$. The first three
frequencies give

$$
\frac{Y_2-Y_1}{Y_1-Y_0} = \frac{S_g(n_1,n_2)}{S_g(n_0,n_1)}.
$$

For $0<x<y$, each cross product for $j\ge n_1>i$ has
$x^j y^i<y^j x^i$. Summing proves strict increase in $g$, including
for nonuniform clock gaps and any separated numerator/denominator intervals.
Thus exact nonconstant observations determine at most one positive $g$.
The ratio at $g=1$ is the ratio of the two clock gaps, not the signal of
a steady emitter under pure flat comoving propagation. That control
gives constant inverse frequency and does not identify a rate.

Hold the fourth frequency out. With the held reception time known,
the premise predicts

$$
Y_3=Y_2+(Y_1-Y_0)\frac{S_g(n_2,n_3)}{S_g(n_0,n_1)}.
$$

The executable propagates outward clock and inverse-frequency bands, including
the shared middle frequency in each ratio. The clock bands can enclose
off-grid times. At fixed gain the ratio increases with the first and
third clock positions and decreases with the middle one, so its extrema
are evaluated at lattice endpoints. Exact rational bisection bounds
$g$, then geometric sums bound the held interval. When the emitter also
measures $A$ on a separately calibrated clock, use the additional relation
$(Y_j-A)/(Y_i-A)=g^{n_j-n_i}$. A proposed fixed $g$ can be checked against
all the supplied boxes by reducing to interval constraints on the single
strength $B$. The returned held band is an enclosure. A disjoint held
read excludes the model under the stated premises. Overlap is not proof
of the premises or of a fit throughout the band.
[Lean identities and monotonicity](FrequencyBand.lean) ·
[Exact interval implementation](frequency_band.py)

In the positive analytic control the receiver-clock windows are
$0,[19,21],[49,51],[79,81]$, the inverse-frequency halfwidth is $10^{-4}$,
and the independent emitter calibration encloses $A=1$. The first three
records bound $g$ in $[1.009787,1.010222]$ and forecast the held fourth
in $[1.539962,1.569401]$. The reference read passes. A held read confined
to $[1.75,1.76]$ fails. If the source frequency scale is not used,
the bound widens to $[1.005062,1.015253]$. A programmed flat source chirp
reproduces all four received frequencies but fails the source stability
check. The stationary control does not manufacture a rate.
[Reference inputs, bounds and controls](frequency-band.json)

## A finite period is not an instantaneous frequency

The booked Level 1 acquisition records **pairs** of named marks, not the
derivative of an optical phase at a window start. Treating the mark period
as the local inverse instantaneous frequency is a deliberately naive
diagnostic. It passes the held fourth in both the source-chirp and the
receiver-duty arms, even with conservative uncertainty in the locally
sampled start times. Their predicted intervals are
$[2.021097,2.429854]$ and $[2.026852,2.428486]$ in exposure units.
The source sees the chirp itself. In the receiver-duty arm the held remote
reader still sees a constant period, and the naive near-only fit would
require a steady source period in $[0.481235,0.676257]$ rather than its
independently read value of about $0.8$.

There is also an **exact finite test** that does not approximate a
derivative. Let $p_s,p_r$ be the proper emission and reception elapsed
times of each same pair of marks, in the clock quantum. Subtract the
two integrated light-flight identities to get

$$
K_i=\left(\frac{1-g^{-p_{r,i}}}{1-g^{-p_{s,i}}}-1\right)g^{-n_i}.
$$

All $K_i$ must be one positive constant for a fixed comoving source.
Allowing every growth value in the receiver-duty arm's apparent near-only
band, the independent source periods and clock bands give $K_0\le0.023631$
but $K_1\ge0.082194$. That entire apparent gain interval is incompatible
with a single separation even before reading the fourth period.

The held fourth strengthens this conditional exclusion to **all $H>0$**
when the emitted pairs have the same proper spacing $p_s$. For two
ordered received periods $q>p>p_s$, the ratio of their inferred
distances with start-to-start spacing $d>0$ is

$$
\frac{K_{\rm late}}{K_{\rm early}}
  =\frac{1-g^{-(q-p_s)}}{1-g^{-(p-p_s)}}g^{-d}.
$$

The fraction is one plus a ratio of separated geometric sums at $1/g$.
It strictly decreases with $g>1$, as does $g^{-d}$. At fixed gain the
ratio increases with $p_s$ and $q$ and decreases with $p$ and $d$.
Two exactly calibrated periods $q>p>p_s$ can therefore already
identify the unique candidate gain by setting this ratio to one.
Its limit at $g=1$ is $(q-p_s)/(p-p_s)>1$ and its limit at large $g$ is zero.
The next period becomes an independent test.
For the receiver-duty control a cut at $g=2507/2500$ now certifies both
sides by outward bands. For $1<g\le2507/2500$, the first three reads
force $K_2/K_1\ge1.055112$. For $g\ge2507/2500$, the held read
forces $K_3/K_2\le0.891991$. A common separation needs both ratios
equal to one. The cut is an algebraic witness to disjoint constraints,
not a preregistered threshold, and the fourth period is not fitted.
This rejects the commissioned receiver-duty false positive, not an independently
qualified physical Level 1 branch.

In the stationary arm all four can share a constant period on the
emitter and the held remote reader. The first three receiver increments
are unresolved. This does not distinguish a zero metric rate from a
below-resolution drift or a sensor that is not a proper clock.
No Level 1, Level 13, or Level 202 expansion rate is measured.
[Exact Level 1 reduction](frequency-native.json) ·
[Underlying booked counts](native/clocked-train.json)

From the repository root:

```sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.emitting_beacon.frequency_band
python3 -B -O -W error -m "$p" --verify
python3 -B -O -W error -m "$p" --native --verify
```

From the Lean workspace:

```sh
lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_28/emitting_beacon/FrequencyBand.lean
```
