# Clock and ruler comparisons for a guarded matter wave

The source uses the swapped electrical guide in the native Interval Echo law. Observers compare the two signs of the dimer orientation strings. The isolated exchange clock times all pieces of the calendar, including the shuttered phase waits and both whole-dimer swaps. Amount-two arrivals witness the route independently of the phase readings. One spatial unit is two contact hops. The 23- and 45-dimer stock is exposed development material. The two duties are distinct operating points. [Acquisition and controls](PROTOCOL.md) · [Native guard](../../row_20_electric/guard_echo/README.md) · [Complete counted results](receipt.json)

At half duty the separate phase benches give a rest phase gap of `[0.0091898327, 0.0091901341]` per isolated exchange clock. A full-duty time and fringe comparison on a separate source gives a reference speed in `[0.0182793105, 0.0183846883]` dimers per clock. The exact angle transfer gives the half-duty speed in `[0.0129421523, 0.0130170090]` in those same units. The ten half-duty lines with spatial phase at most 0.50 radians per dimer and the seven higher lines agree with the predicted lattice frequencies and the finite fourth-order envelope. Seven of the ten low lines exclude the independently fixed parabolic frequency tangent. All ten exclude the unchanged full-duty reference speed, including its own fourth-order allowance. All seven higher lines exclude an exact uncorrected ordinary square. The intervals report compatible records at 99% simultaneous confidence under the simulated count law. The exact native recurrence supplies the remainder bound. [Counted lines and interval comparisons](receipt.json)

Reducing the unlike ordering contribution from 65/2 to 195/8 leaves the half-duty calendar, route, alphabet, exchange, private offsets and readers fixed. The maximum adjacent orientation-sign contrast remains 0.046492, compared with 0.061972 at native strength. All seven changed-law lines exclude the native lattice prediction and its ordinary-wave envelope. They agree with the same lattice form using the changed arm's own independently read coefficients. The comparison tests the numerical implication of the native ordering contribution. [Changed arm and held shutter results](receipt.json)

## From shared signs to the finite equation

On the one-occupied-rail-per-dimer material let $Z_i,Y_i$ denote the orientation quadratures and $X_i$ the exchange parity. A string consists of all the preceding $X$ signs times one orientation sign at address $i$. The sender and receiver retain both signs at their appointments. The same staggered convention at the sender and receiver makes the spatial coefficient positive. The two native layers preserve the span of the strings. Their real, orthogonal linear action $R$ satisfies, on every interior receiver,

$$
R+R^{-1}=2\cos a\cos b\,I+v(S+S^{-1}),\qquad v=\sin a\sin b,
$$

where $S$ shifts the address by one dimer. On one resolved nonzero contrast, the summed temporal neighbors multiply it by $2\cos(\omega T)$, and the summed spatial neighbors multiply it by $2\cos k$. Eliminating that same contrast gives

$$
\sin^2(\omega T/2)=\sin^2((a-b)/2)+v\sin^2(k/2).
$$

The strings anticommute pairwise. A real paired rotation plane with orthonormal basis $x,y$ defines the fermionic mode operator $F=[\Gamma(x)+i\Gamma(y)]/2$. It has $F^2=0$ and $FF^\dagger+F^\dagger F=1$, and its occupation commutes with the full calendar. The mode changes the product of exchange parities while preserving the amount-two dimer records. The measured gap is the stroboscopic mode phase in the physical exchange-clock units. The ordinary cycle-energy measurement is a separate quantity. [Lean record implication](../../../../../../Lean/Screen/OPHScreen/ClockedMatterWaveRecords.lean) · [Ordinary energy audit](../../row_20_electric/guard_echo/energy_audit.md)

With $d=|a-b|$, define $m=d/T$ and $c^2=v d/(T^2\sin d)$, with the continuous value at $d=0$. Put $z_0=\sin^2(d/2)$ and $z_*=z_0+v\sin^2(K/2)<1$. For $|k|\le K\le\pi$ the exact model satisfies

$$
\left|\omega^2-(m^2+c^2 k^2)\right|
\le \frac{k^4}{T^2}\left[\frac{v}{12(1-z_0)}+\frac{v^2}{8(1-z_*)^2}\right].
$$

Indeed, $F(z)=4(\arcsin\sqrt z)^2$ has $F'(z_0)=4d/\sin d$. The integral formula for $F'$, obtained from $\arcsin\sqrt z/\sqrt z=\int_0^1 (1-z u^2)^{-1/2}\,du$, bounds $F'(z)\le4/(1-z)$ and $F''(z)\le4/(1-z)^2$. Taylor's inequality and $\lvert\sin^2(k/2)-k^2/4\rvert\le k^4/48$ give the displayed bound. The full duty fixes $v_0$ from one time and fringe line. On the same geometry the half-duty prediction uses $v=v_0\sin a\sin b/(\sin a_0\sin b_0)$ and the clock for that duty. To compare with an unchanged full-duty speed $c_0$, the reader grants the comparator $v'=c_0^2 T^2\sin d/d$ in its fourth-order bound. [Interval propagation](read.py)

## Counting and replay

For each signed timer $u$ the triangular sampling law has Fourier kernel $H_M(x)=[\sin(Mx/2)/(M\sin(x/2))]^2$. Comparing signs at the two appointments and multiplying by the independent cosine-controlled sign therefore applies $[H_M(\theta-\varphi)+H_M(\theta+\varphi)]/2$ at temporal angle $\theta$ and preparation tag $\varphi$. Two independent timers square that weight. The finite native phase separation of 0.00035 gives an off-line bound of $8.82\times 10^{-10}$. The held time ratio incurs at most twice that bound divided by its observed zero-lag contrast. The spatial reader bounds each non-target matrix entry by the same filter bound. Independent even and odd spatial stencils determine ordinary $k$ geometrically. [Source and tag check](acquire.py) · [Count decoder](read.py)

The source audit reconstructs the native rotation from its unitary spectral evaluation. A conservative operation error $5\times 10^{-14}$ gives a long-timer allowance below $3.50\times 10^{-8}$ in signed probability using telescoping and the expected absolute timer delay below $M/3$. A simultaneous Hoeffding bound covers the 26,350 held sign and ruler comparisons. The frequency scout proposes tags. The source independently verifies single-line isolation and the held time and position banks test the outcome. The finite-count reader replays the bank without the source eigensystem. [Four-outcome count archive](counts.npz)

From the repository root, use Python 3.12 with NumPy 2.3.5 and SciPy 1.18.1. The ordinary check takes about four seconds locally. The source audit repeats the native word columns and the seed-bound acquisition, and the gate audit shifts a held clock record inside its own scout tag while preserving its ruler and calibration data.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
pkg=model.candidate_laws.interval_echo.openwave.row_30_native_wall.clocked_guard
.venv/bin/python -B -W error -m "$pkg.read" --check
.venv/bin/python -B -W error -m "$pkg.read" --audit-source
.venv/bin/python -B -W error -m "$pkg.read" --audit-gate
~~~

A distinct native prism design supports an arbitrarily long route and a precisely scaled common-speed limit. Its geometry, clock drift, exact open boundaries, and additional local calibration benches are specified separately. [Prism refinement](REFINEMENT.md)

On this prism the independent 180-dimer clock and spatial banks resolve four finite long waves. Each meets the native prediction and the finite common-speed bound. The matched changed-contact arm still propagates and misses all four native forecasts. [Measured prism records](PRISM_READOUT.md)

## Direct readout on the 180-dimer prism

The four native macro wave-number intervals are [0.239156, 0.239408], [0.307681, 0.307957], [0.376349, 0.376561] and [0.445064, 0.445317] to the shown precision. Every frequency interval intersects its fixed native forecast and the common-speed comparison with the finite correction. All four exclude the uncorrected limiting shell here. The changed-contact arm retains adjacent signed contrast above 0.06970 and misses all four native forecasts. Its last spatial interval, [0.551689, 0.552052], lies above the 0.50 window and remains in the bank. The other three control intervals are in the low window. The native and changed source agree with the separate predictions from their own local contact instruments. [Reduced comparison](prism_lines.json) · [Four-sign count banks](prism_counts.npz)

The two experimental arms contain 35,334 held sign and ruler comparisons. Their union has familywise coverage of at least 99% under the stated model. The four-prism-line comparison consumes those measurements and at most 1,094 signed readings from the earlier full-duty reference. Their total of 36,428 fits the 40,000-comparison simultaneous 99% budget. Taking the conclusions of both complete studies together gives at least 98% by a union bound. The independent audit reconstructs the wave numbers from integer sign products and the eight native/control frequency comparisons from the two 360-dimensional rotations. [Independent reader](prism_readout_audit.py) The initial attempt to summarize every selected control as a low wave encountered a control line above 0.50. The complete readout keeps that outcome and flags each line's window membership. On the four native lines the finite error interval intersects the measurement interval. The width of the latter includes count, clock and spectral-filter allowances.

From the author repository root, run the following checks with one numerical thread.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
pkg=model.candidate_laws.interval_echo.openwave.row_30_native_wall.clocked_guard
.venv/bin/python -B -W error -m "$pkg.prism_readout"
.venv/bin/python -B -W error -m "$pkg.prism_readout" --audit-source
~~~

## Long-wave tests with independent centering

On a separate 80-dimer full-duty reference, independent time and position comparisons give a propagation speed between 0.01833128 and 0.01833301. Seven long waves on a 320-dimer prism and five on a 768-dimer prism meet the finite correction and exclude the calibrated frequency tangent. Subtracting the measured linear detuning leaves a signed squared-frequency remainder of order $L^{-2}$ relative to the rest gap at each scale. The open-end shift is independently visible in the spatial and time records. With alternating bounded detunings the speed has one limit while the rest gap has two. [Two larger prisms and controls](../../../../../../openwave/interval_echo/row_30/local_research/README.md) · [Complete clock and fringe intervals](../../../../../../openwave/interval_echo/row_30/local_research/records.json)

Five long waves at 45 dimers and ten at 180 dimers meet the bounded finite common-speed law. All fifteen reject the uncorrected shell and the matched frequency tangent. A fresh zero-delay centering bank precedes the independent clock and spatial reads. Both changed-contact arms retain motion and miss the native low-wave forecasts. Every admitted orientation preparation yields the same sign-product statistics of the filtered banks. [Finite sign proof](source_preparation/README.md) · [All exposed counts and controls](../../../../../../openwave/interval_echo/row_30/confirmation/README.md) · [Independent count decoder](../../../../../../openwave/interval_echo/row_30/development_headline/README.md)
