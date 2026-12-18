# Can the neighbours tell a missing occupation from an extra one?

Yes, if the receivers can compare different local occupation
numbers. The [parity clocks](BANK.md) alone cannot do this.
The distinction lets two receivers [predict the work of a
charged transfer](ROUTES.md) on either of two paths.

Here the source A changes its occupations on a uniform settled
background without changing any link. A repeats the same
unknown word on fresh preparations. Each spin of each component
has an ordinary mode and an opposite mode. Let $l_j=1$ if the
ordinary mode is empty and $a_j=1$ if the opposite mode is
filled. Write $h=l+a$ and $e=a-l$. A vacancy and a double both
have $h_j=1$. Their population changes $e_j$ are opposite.

## Two clocks that complement one another

The neighbours keep the [ordinary standards](COHERENCE.md).
At 0 add nine comparisons. Each compares the ordinary word
with a word having signed population change $u$ from this list.
A negative entry removes the ordinary occupation. A positive
entry adds the opposite occupation.

* Move one of slots 1 through 5 to slot 0, in five separate arms.
* Move 7 to 6 or 9 to 8.
* Fill the two opposite modes 8 and 9.
* Fill the opposite modes 0, 2, 4 and 6.

These are even operations. Each preserves the electric charge
for the tested assignment. For the last two arms use a local
neutral controller supplying the occupations in coherent
exchange with the probe. The controller states must have the
same energy during exposure or a separately accounted phase.
The initial balanced superposition and the joint readout of
the two arms are supplied. Without this control the count
comparison below has not been established.

Let $M_j=|q|g_j$ and $R=M\cdot h$. On the edge to A put
$W_{ij}=|T_{xi,Aj}|^2$ within a component, zero otherwise.
Write $d_i$ for the ordinary parity phase minus its phase with
the source present, and $d(u)$ for the corresponding difference
of the new comparison, both per tick at $x$. Then

$$
 \begin{aligned}
 d_i &= \frac{2\lambda t_x}{3}
           [M_i R+(Wh)_i],\\
 d(u) &= \tfrac12 |u|^\top d
                -\frac{\lambda t_x}{3}u^\top W e .
 \end{aligned}
$$

To see this, the trace cross term in the energy has coefficient
$-\lambda/3$. The mixed change of the projected hop sum for
two changed homes is minus the weighted sum of losses on one
end times additions on the other, in both directions. Its
energy coefficient is $2\lambda/3$. Thus a probe with its own
changes $h',e'$ reads
$\lambda t_x[(M\cdot h')R+h'^\top W h-e'^\top W e]/3$.
A parity probe has $h'_i=2,e'=0$. A new comparison has
$h'=|u|,e'=u$.

### Decode without assuming a charge

The first equation uses half the single-reversal calibration
matrix from [the previous test](BANK.md). Use all 30 readings
for $h$ and round only when the error is below a half. For $e$
use only receiver 0. For a matched row and column subtract a
single-reversal response from a different component of equal
mixing and divide by four. This measures $\lambda t_0 W_{ij}/3$.
The [reader](occupation.py) multiplies that matrix by the nine
rows $u^\top$ and checks every ternary vector $e$ against the
resulting nine differences.

How can nine readings suffice for ten numbers? The nine rows
annihilate the single direction
$(-1,-1,-1,-1,-1,-1,3,3,0,0)$. The identical two-spin blocks
of $W$ preserve this direction because their spin sums agree.
They are nonsingular on the four tested witness contacts. A
nonzero integer change along that direction would have to
change each charged weak slot by at least three. A difference
of ternary words has entries of magnitude at most two. This
argument uses the detector settings. The input need not be
charge neutral for the decoding to work. Finally check the
parity of $h$ against $|e|$ and return $(h-e)/2,(h+e)/2$.

### Finite accuracy

Let $\epsilon$ bound one phase error, including numerical
padding. In the first matrix each entry has error at most
$\epsilon$. The residual is at most $22\epsilon$ per row.
For the forecast reduce the smallest singular value by
$10\sqrt{30}\epsilon$, an upper bound on the matrix perturbation.
Divide $22\sqrt{30}\epsilon$ by that reduced value. The report
includes the computed inverse defect and a rounding allowance.
The largest resulting radius is below 0.086.

For the second matrix the common reference cancels in each
subtraction, so a spin entry has error at most $\epsilon/2$.
Each move uses at most four rows of two nonzero entries.
Hence a predicted response has error at most $4\epsilon$.
The measured combination has error at most $6\epsilon$.
Demand separation above $20\epsilon$ in maximum norm for the
measured templates. The forecast adds $8\epsilon$ for motion
of both templates. Across the four spheres and both positive
couplings the remaining margin exceeds $10^{-8}$.

The [enumeration](neutral.py) runs with the report's
`--records` option. On each level the two electric preparations
each recover all 116896 allowed words. Indeed the largest change
in charge is twelve, so zero modulo thirteen means zero exactly.
In the global control all 1048576 words are accessible if the
controller can supply the complementary occupation numbers,
including a parity reference for odd transfers. An odd change
of the home can be paired with an odd change of the controller.
No parity coherence is needed for preparing a definite word.
Common inputs yield identical phases. The calibration and one
fixed unknown require 24824 signed means with 77090 independent
repetitions per mean at risk 0.01 by the [phase bound](CLOCKS.md).
These are forecasts, separate for each unknown.

## What work do the readings imply?

Let $S=\sum_j M_j$, $D$ be the squared on-site Wilson entry,
$V$ the off-site squared row sum at A and $n_2$ the number of
double slots. Relative to the ordinary preparation,

$$
 \Delta\mathcal E=R(1+2\lambda S)-\lambda R^2/2
 +\frac{\lambda}{2}\sum_j M_j^2 e_j
 +\lambda D n_2+\frac{2\lambda}{3} V\sum_j a_j .
$$

The projected on-site contraction gains $M_j^2$ per extra
occupation and loses it per vacancy. Each double also includes
both Wilson off-diagonal entries. Only opposite modes contribute
to the exchange with occupied neighbours. The reader obtains
$D$ from the transverse standard and the coefficient of $\sum a_j$
by subtracting the trace contribution from a single reversal.
All terms are converted to receiver 0's tick units.

For example, emptying slots 0, 2, 4 and 6 at A on Level 1
at $\lambda=1/256$ costs 1.183359 in those units. Doubling them
costs 1.216837. The parity readings coincide. The [checks](test_occupation.py)
project the five full Wilson blocks into occupied orbitals,
compare the new arms and reverse the signs of individual errors.
This extends the domain of **fixed words**. The coherent
comparison still requires one occupation per slot.
