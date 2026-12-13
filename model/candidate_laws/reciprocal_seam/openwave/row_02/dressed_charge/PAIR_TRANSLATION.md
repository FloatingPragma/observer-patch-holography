# Can the two partners account for the whole recoil?

**Both the electric supports and the ends take part.** Two receivers recover an alternating decrement of **0.083327 to 0.083341** neutral exchange units from joint translation readings alone. It agrees with the independent electric reading $(238-235)/36$. A separate exact test excludes every nonzero conserved signed momentum odd under complex conjugation on the 4,290 words of this finite apparatus.

[Calculation and integer witness](pair_translation.py) · [Independent checks](test_pair_translation.py) · [What the measured speeds imply](SPEED_SHELL.md)

## Two labels together

Use the [same five collisions](PULSE_RECOIL.md#a-pulse-without-a-reflected-input) on replicas of the 2661–2663 service in Level 4 of `20261203-electric-seams-v1`, seed 2026120113. Observations manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The clock of 2661 counts 72 continuing comparisons with matching counts on the path, one third of a neutral exposure each. Repeat the third launch with the electric evolution parked during flight. These are simulated comparisons with supplied coherent controls.

On a pair at $(l,u)$ let $S_d$ move both partners $d$ places to the right, with the corresponding electric writes. Route any overflow to an orthogonal port. No outcome is dropped. A controlled comparison with the unchanged word gives the real and imaginary parts of $\langle S_d\rangle$ by sign readings. Equivalently, on the two zero-padded Fourier apertures average $\exp[-id(p_l+p_u)]$ over **joint** outcomes. This retains correlations lost in two separate histograms. Conservation of the summed phases modulo a full turn would preserve both readings, for $d=1,2$.

Let $Q_i$ exchange the words at $i,i+1$, including reciprocal writes. Let $Z$ be $+1$ on even lower positions and $-1$ on odd ones. At each delay take additional sign records for
$$
B_d=i(S_d Q_{65-d}-Q_{d-1} S_d)/2,\qquad A_d=-i S_d Z .
$$
For $B_d$ choose the two orders with equal probability and opposite signs. For $A_d$ apply the parity phase before shifting. Multiply the controlled arm by the indicated quarter turn. These are separate terminal tests.

Write the electric energy as $-D$ on odd lower positions, zero otherwise after a common subtraction. Every exchange inside the translated path cancels in $[H,S_d]$ by relabelling. An exchange wholly beyond it acts on two vacancies or stays in the overflow. The two remaining contacts meet a vacant margin, so their occupied-pair strength never enters. The electric difference between translated and initial words is $-D Z$ for one pitch and zero for two. Hence
$$
i[H,S_d]=B_d+(d\bmod 2)D A_d,\qquad
\Delta\langle S_d\rangle=\int\langle B_d\rangle\,dt+
(d\bmod 2)D\int\langle A_d\rangle\,dt .
$$
Time here is the calibrated exposure between the two specified records. This holds for arbitrary packet shapes, including entangled partners.

For the third launch the one-pitch change is $0.110745-0.013694i$. The ends give $0.008456+0.005175i$. The remainder is $0.102289-0.018868i$. With the electric term parked, both components of the remainder are below 0.000002 in magnitude and the inferred decrement lies between −0.000021 and 0.000031. At two pitches the ends alone predict **all six** changes to within 0.000003 per component. Omitting them misses each complex change by more than 0.01 in magnitude. The half-strength contact changes the recoil yet returns a compatible decrement.

## Integral from integer clock readings

Each exchange projector is positive with strength at most one. A word has at most four active edges. The diagonal and absolute off-diagonal row sum are each at most two before the electric term. For $|D|\le1/4$ the spectral width is at most 4.25. For the one-record conjugation $T$ on observables set $d_*=(2-T-T^{-1})/4$. On a frequency difference $\omega$, put $x=\omega/6$. Then $d_*=\sin^2 x$. The exact integral divided by the trapezoidal rule on one record is $\tan x/x$. Use the continuous value at zero. Thus apply to the composite trapezoid the series for
$$
F(d_*)=1/g(d_*),\qquad g(z)=\sqrt{1-z}\,\arcsin(\sqrt z)/\sqrt z.
$$
From $2zg'=1-g/(1-z)$ its coefficients satisfy $g_0=1$, $g_n=-\sum_{k<n}g_k/(2n+1)$. Their partial sums stay positive. All $g_n$ after the first are negative and their total absolute sum is at most one. By convolution every coefficient of $F$ is in $[0,1]$.

The operator norm of $d_*$ on observables is at most $\rho=\sin^2(4.25/6)$. Indeed $4d_*(X)=[U,[U^\dagger,X]]$ for the one-step unitary $U$. Its spectral arc lies in a disk of radius $\sqrt\rho$ about the midpoint of the chord for the bounding arc. Subtract this scalar centre in each commutator. For a terminal contraction the integral error at order 22 is at most $24\rho^{23}/(1-\rho)$. The resulting weights $w$ use delays −22 through 94. For early controls prepare conjugate launch phases, evolve forward and conjugate the terminal comparison with the corresponding quadrature sign. The generator is real in the dressed basis. No clock runs backwards.

Use $2^{42}$ independent simulated sign draws per delay, component and setting, seeds 26612663 through 26612668. For 96 real scores let $\epsilon=\sqrt{2\log(192/0.01)/2^{42}}+10^{-10}$. The endpoint radius is $\epsilon$ per component and the integral radius is $\epsilon\|w\|_2$ plus the truncation bound, below 0.0000061. Weighted Hoeffding and a union bound give 99% simultaneous sampling coverage. Subtract the end integral, divide by the measured field integral with both radii, then intersect both components and the five active launches. The two-pitch check needs no division. The intervals assume the specified coherent operations, clock and generator family.

## Can another momentum formula give exact conservation here?

Consider a Hermitian observable $P$ of these two mobile words, odd under conjugation in the real exchange basis. Ask for the same mean after one record for **every** input, including coherent inputs. This requires $U^\dagger P U=P$. The spectral width times $1/3$ is below $2\pi$, so distinct energies give distinct one-step phases.

The integer matrix $12H$ has a cyclic vector, the sharp word $(22,2)$, for both occupied gains with the electric term active. The code constructs it directly with weights 6 on vacancy bonds, 6 or 3 at contact, and −1 on odd lower positions. It checks the matrix against the separately compiled dressed exchanges. Reduce modulo 1,000,003 and orthogonalize consecutive powers starting with that vector. For symmetric $M=12H$ set $d_k=v_k^T v_k$ and
$$
v_{k+1}=Mv_k-\frac{v_k^TMv_k}{d_k}v_k-\frac{d_k}{d_{k-1}}v_{k-1},
$$
omitting the last term at zero. Symmetry gives orthogonality to every earlier vector by induction. All 4,290 norms are invertible. The last residues are 726900 and 385215 respectively. The next vector vanishes. The integer Krylov determinant is therefore nonzero over the rationals. A real symmetric matrix with a cyclic vector has simple spectrum, since the projections of all powers on any one eigenspace are collinear.

Consequently $P$ is diagonal in a real eigenbasis and therefore even under conjugation. Oddness forces $P=0$. This excludes exact closed signed momentum for that whole finite instrument, including any nonlinear calibration obeying those conditions. It leaves local approximate conservation, an enlarged detector including the supports, different time reversal actions and infinite leads undecided. The result gives no electron rest energy.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.pair_translation"
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_pair_translation.py
~~~
