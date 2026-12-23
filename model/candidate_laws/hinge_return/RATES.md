# Can repair change the clock and the spread of a pulse together?

[Plan](RATES_PLAN.md) · [Instruments](rate_disks.py) · [Analysis](rate_reader.py) · [Hinge Return readings](rates.json) · [Hinge readings](../hinge/packet_clock/rates.json) · [Tests](test_rates.py)

**On Hinge Return the two instruments both slow down, by different factors.** Swapping the two regions on a Level 5 sphere exchanges their readings. The long-wave coefficient changes by $6/7$ and the principal oscillation frequency by $\arccos(-3/4)/\pi$, about 0.770. On [Hinge](../hinge/README.md) neither changes. A single time conversion with the detector scale fixed fails this comparison. Both are candidate laws. The final law remains open.

## 2a · What the receivers get

Use a complete sphere of 20,480 homes with root 0. In each of two regions one group of listeners measures an oscillation. Two other groups measure the response to a local change. The three groups have disjoint records. Each listener gets its own three ordered incoming lanes. Group them by local ordinal from first delivery. Neither an ordinal nor a difference in ordinals has a supplied duration.

| Pulse centre | Local reference | Oscillator centre | Incident reversals on 14130236 | On 14130237 |
|---:|---:|---:|---:|---:|
| 832 | 1856 | 2880 | 0 | 1 |
| 3840 | 8000 | 10048 | 1 | 0 |

Each disk of radius 30 has a regular [signed field chart](../hinge/packet_clock/FIELD.md) and one incident tree side per home. The controller reads the first signs of a pilot, aligns the regular frames, changes the opening as specified in the [plan](RATES_PLAN.md) and runs the actual repair again. Negating the frame at a home changes its three signs while keeping every corner vote. Reversing the selected tree sides before repair makes repair reverse those same sides back. Thus the settled signs agree in the regular frame. The counts change. For Hinge Return the absolute first receipt from a neighbour is six minus that neighbour's count. For Hinge it is the count after division by three at the first arrival. The Hinge control uses the full normalization by $3^t$ on triple $t$.

**Oscillator.** Change the frame sign at the first-half sites with both chart coordinates divisible by twelve. The listeners restore a common sign convention by comparing first receipts. In it the change negates the equal launch at those sites. Use the periodic sum described below. Write the first four values as $u,v,w,y$. A constant and a single real oscillation predict

$$
c=\cos\omega=\frac{y-w+v-u}{2(w-v)},\qquad
s_{t+3}=(1+2c)(s_{t+2}-s_{t+1})+s_t .
$$

Refuse a zero denominator. This estimate uses no amplitude calibration or knowledge of the reversal count. Use it to predict all eight subsequent readings and the response in the other two disks. The first four readings are $0,-108,0,-108$ at zero reversals and $0,-72,-108,18$ at one on Hinge Return. For these two profiles the ratio of the third to the second reading is 0 or $3/2$. Additive errors at most $|v|/8$ on both readings still separate them by a threshold of $3/4$, even with a common nonzero gain. This bound applies to the two summed signals. It gives no general precision guarantee for the subsequent signed differences.

**Pulse and reference.** Change the frame at just the pulse centre. In each disk align signs from the first receipts, fixing the sign at the same unflipped neighbour. Subtract the pulse disk from the reference at corresponding positions, then divide by six times the measured launch count. This gives a unit impulse in the sum of incoming lanes. The launch has equal entries. At each of fifteen consecutive arrivals keep the sums within fifteen contacts and extend their contrast by zero. Every dependence region fits inside the prepared disk and the contrast can move at most one contact per arrival. No companion simulation enters the subtraction.

## 2a · The transfer predicted on a regular region

Let $r$ be the number of incident reversals and $q=3+r$ on Hinge Return. For the Hinge control use $q=3$ throughout the transfer even when the launch count changes. Write $m=6-q$. At a home let $S_t$ be its incoming sum. The outgoing triple before signs subtracts each input from the same $u_t$. With $b_t$ the [retained word](README.md),

$$
u_t=2(S_t+r b_t)/q,\qquad b_{t+1}=u_t-b_t,\qquad b_0=0.
$$

Here $r=0$ in the control transfer. Eliminating the opposite word gives $S_{t+2}+S_t=A u_{t+1}+3u_t$ for the signed incoming matrix $A$. For a unit impulse in $S_0$, $S_1=m A S_0/(3q)$. In the series variable $z$, $u=2(1+z)S/L$ with

$$
L=q+mz,\qquad D=q+mz-mz^2-qz^3 .
$$

Substitution gives $S=L(3-zA)S_0/[3(D-2z(1+z)A)]$. On the launching half only even powers of $A$ contribute. At spatial eigenvalue $x$ of $-A^2$ the predicted response is

$$
F(z,x)=\frac{L(3D+2xz^2(1+z))}{3(D^2+4xz^2(1+z)^2)} .
$$

This calculation predicts finite coefficients by extending a regular region for the duration needed. It assumes no periodic sphere. At $x=0$ write $C=3/(3+q)$ and $c=-3/q$. The coefficient $F_t(0)$ is $C+(1-C)\cos(t\arccos c)$. The fitted oscillator therefore predicts $q=-3/c$. A second estimate of $c$ comes from the first four pulse readings alone. Only that second estimate enters the pulse slope calculation.

### Measure the spatial coefficients

Use $B=A^2+3I$. The doubled lattice after alternating sign alignment has $B^2=6I-T$ where $T$ sums the six neighbouring shifts. Its symbol is $s(k)=2(\cos k_1+\cos k_2+\cos(k_1-k_2))$. For $d=\sqrt{6-s}$ the two branches have $x=3\mp d$. A cosine sum on this sublattice after applying $I\pm B/d$ reads each branch at the impulse. Indeed even powers of $B$ give powers of $d^2$ there and odd powers alone give zero. When $d=0$ use the sum alone.

At $K=(2\pi/3,-2\pi/3)$ this gives $x=0,6$. At $(\pi/2,\pi/2)$ it gives $1,5$. At zero it gives 3. The oscillator uses the same $K$ projection at $x=0$, over one representative of each doubled coordinate modulo six. Representatives lie within sixteen contacts. The projector needs two more and twelve triples fit. The constant background has zero projection from the alternating cosine weights. Launches from the other half contribute nothing to this projection since $A$ kills the zero eigenspace of $-A^2$ on the periodic cell. Every coefficient here can be computed from the actual finite disk.

For the signed second moments use $54I\pm(27B-B^3)$ divided by 108 with twice the cosine weight. These normalized filters select the two branches at $K$ and their first derivatives in $d$ vanish there. The gradient of $d$ vanishes as well. Write $H$ for the matrix with diagonal 2 and off-diagonal $-1$. The Hessians of $x$ at $K$ are $H/6$ and $-H/6$, respectively. The signed second moment is the negative Hessian of the Fourier sum. Thus the measured tensors should be $-H F'_t(0)/6$ and $H F'_t(6)/6$, with the prime denoting differentiation in $x$. The second tensor is a follow-up check on the same releases.

### Read the slopes from the pulse

Put $a=\sqrt{x}$. At a complex phase $e^{i\omega}$ the denominator gives

$$
\pm a=\tan(\omega/2)(3+q\cos\omega).
$$

For $q=3$ first cancel the common factor at the alternating phase to get $\pm a=3\sin\omega$. The branch through zero has slope magnitude $2/(3+q)$. For $q>3$ the nonzero phase at $x=0$ splits with slope magnitudes $1/(3+q)$, since the right side has derivative $-(3+q)$ there. For $q=3$ the alternating branch has slope magnitude $1/3$.

There is a direct finite check. Let $g_t$ be three times the first diagonal moment, hence $-F'_t(0)$. Differentiating the rational series gives

$$
\sum_t g_t z^t=\frac{4Lz^2(1+z)^2}{D^3}-\frac{2Lz^2(1+z)}{3D^2}.
$$

It has only a polynomial of degree at most two and oscillations at $c$ multiplied by polynomials of degree at most two. The leading quadratic terms in $g_t$ are $t^2/2$ times $C$ times the squared slope at zero and $t^2/2$ times $(F_t(0)-C)$ times the other squared slope. This follows by expanding the two opposite phase shifts in $a$ to second order. Changes of their weights contribute at most one power of $t$. Equivalently compare the cubic poles above.

For the first coefficient apply $(E^2-2cE+1)^3$ to $g$, with $E$ the shift by one sample. Take two differences and divide by $C(2-2c)^3$. For the other, apply $(E-1)^3(E^2-2cE+1)^2$ to both $g_t$ and $t^2(F_t(0)-C)/2$ and take their common ratio. At $c=-1$ use $(E+1)^2$ for the oscillatory factor. All usable entries must agree. Neither slope is obtained by fitting to a speed in physical units.

## 2b · What transfers?

| Transfer | Measured cosine | Squared slope at zero | Other squared slope at $x=0$ | Recurrence order at $x=3$ |
|---|---:|---:|---:|---:|
| Hinge, either preparation | $-1$ | $1/9$ | $1/9$ | 4 |
| Hinge Return, no reversal | $-1$ | $1/9$ | $1/9$ | 4 |
| Hinge Return, one reversal per home | $-3/4$ | $4/49$ | $1/49$ | 6 |

Each of the eight regional comparisons predicted all eight further clock values. Substituting the other cosine failed on every one. All five spatial characters matched at every arrival, with both signed second-moment tensors. At $x=3$ solving for the shortest recurrence on twelve entries gave $E^4-2E^2/3+1$ or $E^6+E^5-E^3+E+1$, respectively. Both predicted the last three entries. These tests reuse four sphere releases. [What this rules out for mass](BANDS.md) depends on the branch and on how the observers compare timing and scale.

At fixed spatial calibration the ratio of long-wave rates is $6/7$. The principal oscillator rate ratio differs since $\cos(6\pi/7)=-\cos(\pi/7)<-3/4$. The comparison uses the principal discrete phase and a shared packet convention. Other physical clock models, different spatial calibrations and finer branches remain possible. A field in one regular region has yet to predict clock transport or free motion between regions from measured stress.

## Replay

Run with assertions enabled at the repository root.

~~~sh
python -m model.candidate_laws.hinge_return.rate_trial
python -m model.candidate_laws.hinge_return.rate_trial --hinge
~~~

Each [Hinge Return receipt](rates.json) and [Hinge control receipt](../hinge/packet_clock/rates.json) gives the pilot and settled release SHA-256 separately. They cover compact JSON arrays of reduced rational strings in arrival, home and lane order, after the stated Hinge normalization. Local corner service, sending and delivery are checked against separate array settlement and integer transfer on the same mesh and tree. The projection, coverage, uniform reversal density, periodic preparation and relation of local ordinals between homes are supplied.
