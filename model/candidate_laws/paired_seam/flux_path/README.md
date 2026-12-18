# Can opposite signs separate without paying for every contact?

Observer 126 releases a neutral pair. Observers along a chain of 24
homes record their local signs. With zero initial electric field,
the probability that the positive sign precedes the negative sign by
at least six contacts is 0.000019. With field $-1$ it is 0.442622.
Reversing the field interchanges the signs. The clocks and release
are the same.

This is a finite result for the **continuous** conversion version of
[Paired Seam](../README.md), prepared centre charge 2. A local number
comparison at 126 also detects a lower frequency band. The preparation
is essential. In a larger matter sector on the same law a lower energy
configuration can screen the field.

Run the calculation from the repository root.

~~~sh
python -m model.candidate_laws.paired_seam.flux_path
python -B -m pytest -q -W error model/candidate_laws/paired_seam
~~~

The output gives the preparations, reciprocal copies, calibration
records, withheld probabilities, frequency bounds and screening costs.
All probabilities are calculated. The only archive inputs are the
small sphere contact lists from the [deposited preparations](../../reciprocal_seam_v5/preparations.json),
release `20261203-electric-seams-v1`, seed 2026120113. The level 2
archive has SHA-256
`81382f8608b0123fc68cf1fec7362bd68a2737022b863e8cd95cf8e94ba8cdeb`.
The loader checks the digest on every level. These are fresh mathematical
preparations on those lists. The calculation uses no archived particle
records or Collider run.

## 1 · Substrate

The [active path](release.py) runs from 0 to 208 through 126 on the
level 2 carrier. A second path with disjoint interior closes the cycle.
Every oriented link on the cycle starts with field $e$. Its opposite
end records $-e$. All other fields start at zero. The initial divergence
vanishes at every home. The active path alone exchanges matter. Its
exterior readings stay fixed on the return path. No full face is active.
The switch settings, known field, identity frames and common release
are part of the apparatus.

Use the frame in which the local pulse $KZ+\rho X$ is diagonal. As in
the [conversion calculation](../README.md#counting-pairs) the same
rotation at every home commutes with hopping and preserves all imbalances.
A rotated carrier in block $r$ costs $\epsilon_r=\sqrt{K_r^2+\rho^2}$.
Use units $\rho=1$. The colour and weak blocks have $K=4,6$ and centre
charges $2,-3$. The reference with each mode in its lower even level
is an eigenvector on the path. In the rotated frame it is empty.

For one fundamental at $i$ and one dual at $j$, the reciprocal copies
and Gauss's law fix the field between them to $e+q$ if $j>i$ and
$e-q$ if $i>j$. Write $[x]$ for the representative modulo 13 between
$-6$ and $6$. The [two-sign generator](../sector.py) relative to the
reference has common cost $2\epsilon_r$, hopping $-J,+J$ and potential

$$
 V(i,j)=U\,1_{i\ne j}
  +\kappa\left[s_+\max(j-i,0)+s_-\max(i-j,0)\right],\qquad
 s_\pm=\frac{[e\pm q]^2-e^2}{2}.
$$

For $q=2,e=-1$ the slopes are 0 and 4. In the first orientation
the field simply reverses. For $e=0$ both slopes are 2. For $e=1$
the first and second orientations interchange.

For any odd modulus and nonzero charge modulo that modulus a vanishing
forward slope requires $2e=-q$ modulo the modulus. This has exactly
one solution. At moduli 13, 17, 23 and 41 the colour solution stays
at $-1$. The same field gives slopes 7.5 and 1.5 for the weak block.
Its own flat solution at modulus 13 is $-5$, with reverse slope
$-10.5$. The repair charge 1 gives $e=6$ and reverse slope $-5.5$.
Those negative slopes pay energy back for each additional contact in
the other orientation. The [controls](test_field.py) check all four
moduli. The colour result is specific to its charge and field.

## 2a · Predict the signs from the clocks

For this comparison start the colour pair together at 126 and the
other modes empty in the number basis, before the conversion rotation.
Measure $D=N_a-N_b$ locally at the stop. Each shot gives either two
opposite signs or zero everywhere. Count the ordered separations of
six or more contacts in each direction, closer split pairs and all
zero reports. The order follows the named contact list.

Calibrate $J,U,\kappa,\epsilon_C,\epsilon_W$ at zero field on 0 and 16
using the [two local batches](../conversion.py), with control lengths
0.20 and 0.40. The charges and the form of the generator are supplied.
On the path give the [reader](inference.py) the initial field copies,
the launch address, the sum of colour occupation fractions and the
weak occupation fraction. Withhold **every sign**. Subtract the known
two carriers from the active sum as in the
[path reader](../path.py). If there are $n$ homes and $g$ active
modes of each sign, a sum $S$ gives $(gS-1)/(gn-2)$. This and the
weak fraction read $\sin^2(\epsilon_r t)/\epsilon_r^2$ in their
respective blocks. Intersect all branches within the declared range
$0\le t\le6$. For the control stop 4 and absolute error $10^{-5}$
on each input mean the unique interval lies in $[3.99869,4.00131]$.

The reader constructs a hopping matrix on the two lists of positions
and uses the two slopes. The source calculates all the intervening
fields. Their ideal sign probabilities agree to $10^{-10}$. At the
stated input error the predictions for a forward separation of at
least six are

| Initial field | Predicted probability | Calculated forward | Calculated reverse |
| ---: | ---: | ---: | ---: |
| $-1$ | 0.27936 to 0.60588 | 0.442622 | 0.00000024 |
| 0 | 0 to 0.16328 | 0.00001885 | 0.00001885 |
| 1 | 0 to 0.16326 | 0.00000024 | 0.442622 |

Here is the error estimate. Remove the common energy. Use the midpoints
of the calibrated intervals to form $H=JT+U A+\kappa B$, where $A$
is the indicator of separation and $B$ the field increment with
nonnegative entries for these preparations. The initial pair is together,
so $\|H\psi(t)\|\le2J$ by conservation. The hopping norm is at most
$4J$. Thus $\|(UA+\kappa B)\psi(t)\|\le6J$, which bounds
$\|B\psi(t)\|$ by $6J/\kappa$ at every stop. Integrating the difference
of the two unitary evolutions against this reference trajectory bounds
the vector error by

$$
 t_{\max}(4\Delta J+\Delta U+6J\Delta\kappa/\kappa)+2J\Delta t
$$

for interval half widths $\Delta$. The last term shifts the reference
stop. The error of any event probability is bounded by the trace distance
between pure preparations, at most this vector error. The bound is
independent of path length.

## 2a · The lowest frequency seen by a local number pulse

This is a second preparation. Use the lower even reference and resolve
one colour mode and its dual. A local number pulse there connects the
reference to one coincident pair. Let $E_n$ be the lowest energy above
that reference in this pair sector on an $n$-home path with $e=-1$.
For $m=\lfloor n/2\rfloor$ the [bounds](inference.py) are

$$
 2\epsilon_C+U-4J\ \le E_n\ \le
 2\epsilon_C+U-4J\cos(\pi/(m+1)).
$$

For the upper bound put the two carriers on disjoint halves in their
lowest hopping modes. One mode alternates in sign. The field increment
is zero on this support. For the lower bound group the pair amplitudes
by $r=j-i$ and call the norm of each group $g_r$. Hopping between two
successive groups is the sum of two partial shifts, with norm at most
$2J$. The cross term is therefore bounded below by $-4Jg_rg_{r+1}$.
Subtract the proposed lower edge. Complete squares
$2J(g_{r+1}-g_r)^2$ separately on $r\ge0$ and $r\le-1$, extending
both tails by zero. The remaining terms are $4\kappa|r|g_r^2$ for
$r\le-2$ and the quadratic form on $g_0,g_{-1}$ with matrix

$$
 \begin{pmatrix}2J-U & -2J\\ -2J & 2J+4\kappa\end{pmatrix}.
$$

It is positive definite at unit settings and throughout the calibrated
box at error $10^{-5}$. The determinant is at least 1.88 there.
The argument for $e=1$ reverses the order. The limiting edge is thus
$2\epsilon_C+U-4J$, in $[5.2262,5.2662]$ from calibration. The finite
edge on 24 homes lies in $[5.2262,5.3823]$.

The same squares show what approaches the edge as the path grows.
For normalized preparations approaching it, $g_0,g_{-1}$ and the
total adverse tail vanish. The positive-side differences tend to zero.
Hence the probability of any fixed bounded separation vanishes.
The edge describes separating charges. A local number pulse has nonzero
weight at the lowest finite line because multiplying each basis vector
by $(-1)^j$ makes all hops negative and the graph is connected. The
lowest vector then has a strictly positive representative. Its local
weight can shrink with length.

**Zero-field control.** On the complement of the coincident positions
the diagonal minus the absolute hopping row sum is at least
$\delta=\min(U+2\kappa-2J,U+4\kappa-4J)$. Hopping from the coincident
subspace has norm at most $\sqrt8 J$ by row and column sums. The
two-subspace variational bound gives
$2\epsilon_C+(\delta-\sqrt{\delta^2+32J^2})/2$ as a lower bound,
above 5.85 with the same calibration.

### Detect weight without a list of energies

At 126 apply $e^{-i\alpha N}$ with $\alpha=\pm\pi/4$ on fresh copies.
Here $N$ counts the resolved pair of modes. Measure $N/2$ at the same
home after $j$ identical release pulses. Supply repeatability. Calibrate
one pulse of control length 0.025 from the weak occupation fraction
on an empty preparation and its first rising arc. The interval for
its length $h$ is $[0.02479,0.02521]$ at the stated precision.
Only this one-pulse calibration enters the frequency reader. Applying
it repeatedly requires identical generators and release settings.

In the rotated frame $N=1+(K_C Z-X)/\epsilon_C$. Write $v$ for the
coincident pair at 126. Up to a global phase, the pulse gives vacuum
amplitude $\cos\alpha+iK_C\sin\alpha/\epsilon_C$ and pair amplitude
$i\sin\alpha/\epsilon_C$. In the mean difference between the negative
and positive settings, the two diagonal contributions cancel. With
$w_l$ the squared overlap of $v$ with pair level $l$, this leaves

$$
 R_j=\epsilon_C^{-2}\sum_l w_l \sin(jh E_l),\qquad \sum_l w_l=1.
$$

The [calculation](spectrum.py) forms both means including their diagonal
contributions. A direct six-dimensional fermion calculation on one
contact checks the preparation, sign and scale without the rotation
argument. The reader receives the means and calibration. It never uses
eigenvalues to locate a peak.

Take $M=16384$ and test angular centre $f=0.1325$ with half width
$d=0.005$ per pulse. These settings target the predicted finite edge.
Weight $R_j$ by $4(1-j/M)\sin(jf)/M$ for $0\le j<M$ and sum.
The result is the weighted mean of

$$
 \frac{F_M(hE_l-f)-F_M(hE_l+f)}{\epsilon_C^2},\qquad
 F_M(x)=\left(\frac{\sin(Mx/2)}{M\sin(x/2)}\right)^2.
$$

This follows by expanding the squared sum of the first $M$ phases.
The kernel lies in $[0,1]$. Each $hE_l$ lies in $(0,\pi)$ since
the hopping norm is at most $4J$ and the potential lies between
zero and $U+4\kappa(n-1)$. The reader checks the bounds with calibration
errors. Outside the tested band the first kernel is at most
$1/(M\sin(d/2))^2$. The second can only reduce the sum.
Subtract the worst error of the weighted means, multiply a positive
remainder by the lower bound on $\epsilon_C^2$ and subtract the
leakage bound. This is a lower bound on the total weight inside the
band.

For $e=-1$ the score is 0.000128879 and the leakage bound is 0.000597.
The normalized weight is at least 0.00116 in $[5.0590,5.5453]$ at
absolute input error $10^{-5}$. For $e=0$ the score is 0.000000122
and the lower weight bound is zero. The zero-field energy bound
independently excludes the band. The precision assumes simultaneous
bounds on the means. It describes sensitivity to errors in calculated
probabilities. Sampling that many settings to that precision would
be expensive.

## 1 and 2b · A limit from the rest of the matter code

The field-reversing preparation has a lower-energy competitor. At the
first home put a dual of each block, with total charge $-2+3=1$.
At the last put a fundamental of each, with total charge $-1$.
All active electric readings change from $-1$ to zero while the return
readings stay fixed. The two imbalances are $-2$ and $2$. This trial
has zero hopping expectation and energy relative to the reference

$$
 2(\epsilon_C+\epsilon_W)+4U-(n-1)\kappa/2.
$$

On the level 4 wiring the active path has 96 homes from 0 to 3328.
The trial gives an upper bound below $-22.84$ with calibration errors.
The prepared reference therefore fails a ground-state test on this
finite carrier. The rotated occupations are conserved here. The trial
is in a different sector and supplies no decay rate.

The observers share the field copies, signed outcomes and number
readings on the specified path. The contact separation has no established
conversion to physical distance. This calculation measures a **neutral
pair threshold**. Adding $\nu\sum_x D_x$ to the generator changes no
reading in the zero total imbalance sector, but shifts the energies
assigned to single signs in opposite directions. A single-sign energy
interpretation needs an additional symmetry or reference. Identifying
a freely moving charged species in the reconstructed volume also needs
independent clocks, transport away from the isolated path and stability
under additional active matter channels.
