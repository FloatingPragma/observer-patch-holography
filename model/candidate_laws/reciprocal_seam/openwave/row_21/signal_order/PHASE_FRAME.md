# A moving clock and ruler read from two free waves

Seven station lines compare two held harmonics on the regular Reciprocal Seam screen. At period 512 the measured phase clock and ruler predict the waveform to within 0.01338 on a unit-amplitude scale. A common time assignment matched to that same clock at its moving origin misses by 0.89894. The limiting Lorentz boost gives an error of 0.01606, within the finite-screen bound of 0.03113. Its own origin-matched common time gives an error of 0.89754. The measured clocks here are field phases. The separate [reunion experiment](CLOCK_SIGNAL.md) transports a material clock. [Released field and held records](phase-frame.json)

## Signal and instrument

The source uses the seven signed face responses measured around a Level 202 charge circuit. Two-contact neutral range measurements give the independent spatial quadratic form $Q=\left(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\right)$. Repeat this local wiring periodically on a two-dimensional array of period $N$. The translation symmetry and the field calendar are supplied. The radius-six chart of the disputed consultation has its own enrollment and clocks. [Measured face stencil](../../row_29/screen-field.json) · [Material range calibration](../../row_29/wave-clock.json) · [Archived contact](ARCHIVE.md)

On separate copies, imprint integer numbers of electric circulations around faces using the rounded cosine and sine of the source phase times $A=\max(2^{24},2N^2)$. The sign gives the direction of the charge circuit. The charge returns before the wait. The exact field implementation permits this preparation by superposition of the registered closed circuits with field updates held. The large winding counts specify preparation costs. Open all face updates at $h=1/3$ and end all source commands. For a profile $f$ of the site phase $z=(u m+v n)\bmod N$, all faces with that phase have identical records. At the first update the observers read the measured seven-point stencil applied to $f$. Subsequent magnetic readings obey the exact second-order face equation. A separate test runs the signed electric updates on every seam of a finite array and reconstructs every magnetic record by integrating the six local readings. [Propagation and analyzer](phase_frame.py) · [Port-level test](test_phase_frame.py)

Two axial station scans identify both signed spatial windings from the paired preparations. Linear Fourier analysis of all faces selects the resolved harmonic and removes the additional harmonics of integer rounding. Let $Z_j$ be its shared complex magnetic reading after $j$ updates. With $Z_0=0$ the receivers measure $\cos\theta=Z_2/(2Z_1)$. The two-sample analyzer $[Z_{j+1}-e^{i\theta} Z_j]/Z_1$ selects the positive-frequency traveling component. Its opposite direction comes from reversing the signed spatial winding. The array supplies the calibration and can reconstruct an isolated Fourier component. Independently, each held face applies the two-sample analyzer to its own two release copies with the same stored calibration. This includes all the harmonics of integer rounding. A station line indexes the origin of its translated analyzer. It takes separate readings at $N/4$ and $N/4+1$ updates on each held line. The seven receiving lines compare the paired field records at the same booked release and sampling updates. This calendar belongs to their prepared apparatus. It supplies no elapsed time for another observer. Observer 0 on the archived Level 202 chart reads its own first home record at local time zero. No field phase in this periodic experiment is aligned to that event.

The increase of $A$ at large periods protects the spatial detector. Rounding perturbs each complex face preparation by at most $1/\sqrt2$. The first-update stencil has absolute coefficient sum twelve, so each normalized Fourier bin on either scan changes by at most $6\sqrt2$. For a nonzero torus harmonic its ideal peak is $A\lambda$, where $\lambda=4[\sin^2(\pi u/N)+\sin^2(\pi v/N)+\sin^2(\pi(u-v)/N)]\ge32/N^2$. At least two of the three integer differences are nonzero modulo $N$. The chosen gain makes the intended response more than four times every other bin. This guarantee concerns the integer source and exact flux readings. A noisy instrument would need its own resolution budget.

## How the waves specify coordinates

Write $a=2\pi/N$, $x=m$, $y=(m+2n)/\sqrt3$ and $s=ct$, where $t$ counts field updates and $c=h\sqrt2$ is the long-wave speed in these spatial units. For measured positive axial windings $r,l$, use a right-moving train at $r$ and a left-moving train at $-l$. A separate counterpropagating stationary reference uses winding $b$ with $b^2=rl$. This winding match is a preparation criterion. Denote the three measured positive angular frequencies by $\theta_r,\theta_l,\theta_b$. Half the difference of the two train phases gives position in units of $ab$. Minus half their sum gives time in units of $\theta_b$. The corresponding map from $(s,x)$ to $(s',x')$ is

$$
M_N=\begin{pmatrix}
(\theta_r+\theta_l)/(2\theta_b)&-ca(r-l)/(2\theta_b)\\
-(\theta_r-\theta_l)/(2cab)&(r+l)/(2b)
\end{pmatrix}.
$$

The transverse coordinate is carried by the independent stationary range chart. An antinode of the moving optical pattern has fixed $x'$. Its speed relative to $c$ is $-M_{10}/M_{11}$ and its time rate there is $M_{00}-M_{01}M_{10}/M_{11}$. At a common laboratory update, adjacent equal ruler increments have spacing ratio $2b/(r+l)$ relative to the stationary pattern. This last number is fixed by the observed winding ratio. Held signals test the accompanying time transformation independently.

For $(r,l,b)=(9,1,3)$ at $N=512$ the speed is 0.799645, the clock rate is 0.599906 and the optical spacing ratio is 0.6. A second receiver at $(N/16,-N/32)$ lies at the same transverse coordinate as the origin. At the same laboratory update the product of its two phase readings divided by the product at the origin is $-1$ to the reported precision. The corresponding two-face measurement at period 512 gives $-0.9999694-0.0002117i$. The phase difference follows from the selected windings. The later held waveform tests their motion. A clock that only rescales the common laboratory time predicts $+1$ for that phase product. This rejects common slicing for the specified optical clock convention.

## Which symmetry follows?

The first-update stencil and the native free recurrence give $\sin(\theta/2)=c\sin(k/2)$ on the positive axial branch. For $0\le k\le\pi$, concavity of sine on the first quadrant and $\sin z\ge z-z^3/6$ give

$$0\le ck-\theta(k)\le ck^3/24.$$

Let $\gamma=(r+l)/(2b)$, $\sigma=(r-l)/(2b)$ and $\epsilon=[a\max(r,l,b)]^2/24$. Since $\gamma^2-\sigma^2=1$, the limiting matrix $L$ with diagonal $\gamma$ and both off-diagonal entries $-\sigma$ is a Lorentz boost with rapidity $\log(r/b)$. In the order $00,01,10,11$, the absolute differences between the entries of $M_N$ and $L$ are bounded by $\gamma\epsilon/(1-\epsilon)$, $|\sigma|\epsilon/(1-\epsilon)$, $\gamma\epsilon$ and zero. The Euclidean operator norm is therefore at most $2\gamma\epsilon/(1-\epsilon)$. With fixed windings this bound falls as $N^{-2}$. The cubic frequency correction $-c(1-c^2)k^3/24$ is nonzero. The finite lattice dispersion distinguishes its update frame at short wavelengths.

There is also a planar invariant action for this signal. For the magnetic amplitude $B$ the measured equation is the variation of the quadratic action with time term $\sum(B_{j+1}-B_j)^2/2$ and spatial term $-h^2\sum_{d}(B_{z+d}-B_z)^2/2$, summed over sites and updates with the three forward face directions $d=(1,0),(0,1),(1,-1)$. The spatial sum gives $Q$ above. Under uniform refinement at fixed smooth wavelengths, time and space differences converge to derivatives. Up to one overall normalization the limit in $(s,x,y)$ is $\int[(\partial_s B)^2-(\partial_x B)^2-(\partial_y B)^2]\,ds\,dx\,dy/2$. A Lorentz boost preserves this form and volume. This is the action of the source-free planar amplitude. The [charged one-cell action](../action_replay.py) tests a different coupling. Carrying the symmetry to charged matter or a three-directional physical field requires their own source and response records.

## Held signals

Two rest harmonics with winding $2b,3b$ specify a waveform with weights $2/3,1/3$ and initial phases 0.31 and 0.91 radians. Read their rest frequencies. Use the measured fundamental windings to predict the released $2r,-2l$ and $3r,-3l$ waveform at seven shared station lines. For each harmonic, the stationary forecast is $\cos(k_b x')\cos(\theta_b t'-\phi)$ with its own rest winding and frequency. The held moving harmonics supply only the comparison outcomes.

The finite chart uses $M_N$ from the fundamental phase readings. Write $(ct'_N,x'_N)=M_N(ct,x)$ and $x_0(t)=-ct M_{10}/M_{11}$, the laboratory position where the two trains have $x'_N=0$. Its common-time control uses the same $x'_N$ at every station and assigns $t'_N(t,x_0(t))$ throughout the screen. Thus both predictions agree along the measured moving origin for every laboratory time. In the separate limiting boost $L$ the origin moves at $c\sigma/\gamma$ and its clock reads $t/\gamma$. The common-time control for $L$ uses this rate with the spatial coordinate of $L$. Finite dispersion shifts the two origins.

For each harmonic put $k_R=anr$, $k_L=anl$, $k_b=anb$, with $n=2,3$. Since the change in a unit phasor is bounded by the phase error, its limiting-boost waveform error is at most $c[t(k_R^3+k_L^3)/2+|t'|k_b^3]/24$. To bound the finite-chart forecast add $k_b|x'_N-x'|+\theta_b|t'_N-t'|$ for that harmonic. This follows from the unit Lipschitz bound on cosine in each argument of the waveform. The receipt sums the bounds with the declared weights and covers every sampled station.

| Period | Maximum waveform error, Lorentz | Bound | Maximum waveform error, common slicing |
| ---: | ---: | ---: | ---: |
| 64 | 0.46123 | 1.99170 | 1.06660 |
| 128 | 0.27413 | 0.49793 | 1.06574 |
| 256 | 0.06161 | 0.12449 | 0.94332 |
| 512 | 0.01606 | 0.03113 | 0.89754 |

| Period | Maximum waveform error, measured phase chart | Bound | Maximum waveform error, common time at the measured origin |
| ---: | ---: | ---: | ---: |
| 64 | 0.47669 | 2.39245 | 1.13762 |
| 128 | 0.23481 | 0.59799 | 1.08702 |
| 256 | 0.05092 | 0.14949 | 0.94885 |
| 512 | 0.01338 | 0.03738 | 0.89894 |

Four additional waves have signed winding pairs $(2,1),(-2,-1),(1,2),(3,-1)$. Each wave supplies its own temporal frequency and both spatial readings. Expressing its phase covector in the calibrated chart tests the oblique Doppler shift and the null relation. At period 512 the forward and reverse frequencies expressed in the measured chart are 0.887736 and 4.886584 in units of $ca$, against forecasts 0.886751 and 4.886751. Across all four waves the largest fractional squared null residual is 0.004606. At period 64 the oblique $(3,-1)$ reading gives 0.25544. Independent ruler preparations with rapidities $\log 2$ and $\log(3/2)$ compose to the $\log 3$ matrix within 0.000379 at period 512. The covector conversion uses the field calibration. It supplies no independent material frequency reading in the moving frame. The stations establish an optical family of boosts and quantify its finite failure. The rank-43 terminal records did not measure these optical phases.

The private two-sample waveforms at the seven faces differ from their collective Fourier projections by at most 0.000023 at period 512. Both sets of readings distinguish the two time assignments.

## Does the fastest signal follow this cone?

Release one unit circulation on a single face, and compare it with a parked blank. The real seam updates on a 13-period tangent give first magnetic changes at updates one through six along $(j,0)$, with magnitudes $1,1/9,1/81,1/729,1/6561,1/59049$. Until periodic wraparound the extreme receiver is reached by a unique path of $j-1$ further stencil steps from the initially responding neighbor. Each contributes $h^2$. The exact front advances one face per update or $2/\sqrt3$ in the calibrated planar spatial units. This is $\sqrt6$ times the long-wave speed $c$. A fixed positive detection threshold eventually loses that first change. The ideal finite field therefore distinguishes the strict signal front from the Lorentz cone of the long waves. [Exact signed front](phase-frame.json) · [Receiver thresholds on the Level 202 camera](../../row_29/WAVE_RECEIVERS.md)

Run `python -B -O -m model.candidate_laws.reciprocal_seam.openwave.row_21.signal_order.phase_frame --verify` from the repository root.
