# Common-speed refinement on a native electrical prism

On the 180-dimer prism at scale two, independent temporal and spatial sign banks now resolve four finite waves. Each measured frequency agrees with the exact native forecast and the finite common-speed allowance, and each excludes the uncorrected limiting shell at this scale. The matched mobile control changes all four lines. The full 7/14/28/57 line lists below remain finite predictions, with four modes checked by these separate records. [Direct prism readout and counting scope](PRISM_READOUT.md)

The fixed electrical comparison uses 23 and 45 dimers on the existing 320-cell federation. Its half-duty phase lines exclude the full-duty speed at the same ruler and clock. The prism construction supplies a separate family of native carriers and schedules on which a common-speed limit follows from finite observer implications. [Fixed-carrier comparison](README.md)

## Material and appointments

Each cell retains its twelve labelled native ports and all thirty internal seams. Arrange cells on the two rings of a prism. Each external link in a ring joins port 8 of one cell to port 2 of the next cell. Port 0 joins the two rings. The three external ports are distinct in each cell. Along one ring the native internal path traverses ports 2, 3, 6 and 8. The successive electrical rails have degrees 6, 6, 5, 5, with each pair of sixes spanning a ring link. Cutting the route before the ring closes and using a prefix gives any requested finite number of dimers. The recipe fixes the degrees used by the exact local return and whole-dimer guard proofs. Its carrier geometry is a separate design from the existing federation.

Let L be a positive integer. Adopt a ruler and a clock unit of L native dimers and L exchange-clock units, respectively. Use N = 45 L² dimers. Keep the isolated intradimer angle $a=1/8$ and use the active inter-dimer duty $1-1/(2L)$, giving

$$
b_L=a-\mu/L,\qquad \mu=1/16,\qquad
d_L=\mu/L,\qquad v_L=\sin a\sin b_L.
$$

The macro spatial phase is $k=Lq$ when the spatial stencil reads $q$ on the native ruler. The macro frequency is $\Omega=L\omega$. One clock calendar still includes both whole-dimer swaps and every private wait. [Finite carrier generator and local acquisition](refinement.py)

## Complete open-end comparison

On the staggered pair of orientation quadratures, the interior diagonal of $R+R^{-1}$ equals $2\cos a\cos b_L$ times the identity. Every adjacent dimer contributes $v_L$ times the identity. At the two ends add $(1-\cos b_L)E_-$ and $(1-\cos b_L)E_+$ respectively, where

$$
E_-=\begin{pmatrix}2\cos a&-\sin a\\-\sin a&0\end{pmatrix},
\qquad E_+=2\cos a\,I-E_-.
$$

These follow by multiplying the two matchings, with no inter-dimer rotation past the end. The two matrices commute. Their common real rotation gives two reversed tridiagonal comparisons. After subtracting the common interior diagonal and dividing by $v_L$, each has off-diagonal 1 and opposite-sign end coefficients

$$
\eta_{\rm plus}=\cot(a/2)\tan(b_L/2),\qquad
\eta_{\rm minus}=-\tan(a/2)\tan(b_L/2).
$$

Both coefficients have magnitude at most one. Row bounds enclose the spectrum in $[-2,2]$. The endpoints are strict because equality in the row bound would propagate a nonzero maximal component to a strict row of this irreducible chain. Thus each eigenvalue is $2\cos q$ with an ordinary interior spatial phase $0<q<\pi$. Compared with the Dirichlet chain there is one positive and one negative rank-one change. The min–max inequalities place ordered $q_j$ between $(j-1)\pi/(N+1)$ and $(j+1)\pi/(N+1)$, clipped at the ends. Consequently the macro spatial phases have mesh at most $3\pi L/(N+1)$ including the zero endpoint. This becomes arbitrarily fine as L increases. The spectrum calculation keeps these actual end terms.

## A bound in the common reference units

Write $C=65/2$ for the native unlike cost, $J=1/2$ for exchange, and $V=32$ for the private offset in a mixed-degree link. The active inter-dimer duration is $\tau_L=b_L/C$ and $\nu=\sqrt{(V/2)^2+J^2}$. The conditional half-link return ratio has argument $2\alpha$, where

$$
\alpha=\arctan\!\left(\frac{V}{2\nu}\tan\!\left(\frac{\nu\tau_L}{4}\right)\right).
$$

The physical clock period, including waits and swaps, is $T(\tau)=a+\tau+4(\pi-2\alpha)/V+2\pi$. On the selected branch, differentiating gives $T'(\tau)=-\rho/(1-\rho)$, with $\rho=(J/\nu)^2\sin^2(\nu\tau/4)$. For $\tau\le\tau_0=a/C$, the independent local return bounds it by $\rho_{\max}=(J\tau_0/4)^2$. Write $T_L=T(\tau_L)$ and $T_0=T(\tau_0)$. Then

$$
0\le T_L-T_0\le D_L=\frac{d_L}{C}\frac{\rho_{\max}}{1-\rho_{\max}}
\le 4.445\times10^{-10}/L.
$$

The common reference speed is $c_0=\sin a/T_0$. The independent full-duty time and spatial counts place this value in their reference interval. The reference macro gap is $m_*=\mu/T_0$. The exact shell on each prism first gives the macro coefficients $m_L=\mu/T_L$ and $c_L^2=v_Ld_L/(T_L^2\sin d_L)$. Since $|\sin a-\sin b_L|\le d_L$ and $d_L/\sin d_L-1\le d_L^2/(6-d_L^2)$,

$$
\begin{aligned}
|m_L^2-m_*^2| &\le B_m=\frac{2\mu^2D_L}{T_0^3},\\
|c_L^2-c_0^2| &\le B_c=
\frac{\sin a\,d_L+\sin^2 a\,d_L^2/(6-d_L^2)}{T_0^2}
+\frac{2\sin^2 a\,D_L}{T_0^3}.
\end{aligned}
$$

Put $z_0=\sin^2(d_L/2)$ and $z_*=z_0+v_L\sin^2(K/(2L))$ for a fixed macro window $|k|\le K$. The finite bound from the exact lattice shell and the common clock/ruler rescaling is

$$
\left|\Omega^2-(m_*^2+c_0^2 k^2)\right|
\le B_m+B_c k^2+\frac{k^4}{L^2 T_L^2}
\left[\frac{v_L}{12(1-z_0)}+\frac{v_L^2}{8(1-z_*)^2}\right].
$$

The right-hand side tends uniformly to zero on every fixed bounded macro window. The mesh bound then gives the ordinary limiting shell at every wave number there, with spatial phase expressed in common reference units as $c_0 k$ and one phase gap $m_*$. The construction controls finite waves before taking a limit. It also states the additional premises an observer must establish. [Lean rescaling and transfer inequalities](../../../../../../Lean/Screen/OPHScreen/ClockedMatterWaveRecords.lean)

## Implication for independently calibrated schedules

The mechanism also applies when the link duties, rest gap, and route lengths are established by independent observers. Suppose that the exact guarded bulk comparison and a bounded-rank open end perturbation hold on each route. Let its length be $N_L$ with $N_L/L\to\infty$. Use a fixed independently read intra angle $0<a<\pi/4$ and measure the full calendar $T_L$ on the native exchange clock. Suppose $T_L\to T_0>0$, where $T_0$ is independently identified with the critical reference calendar, and the isolated phase benches give a bounded macro gap $m_L=L|a-b_L|/T_L$ with limit $m$. These measurements force $d_L=|a-b_L|=m_L T_L/L=O(L^{-1})$. They give $v_L\to\sin^2 a$ and $d_L/\sin d_L\to 1$. The critical reference speed measured on the same contact ruler is then $c_0=\sin a/T_0$.

For an extended phase line, write $k=Lq$ and $\Omega=L\omega$. On each fixed macro window $|k|\le K$, the exact local consequence is

$$
\left|\Omega^2-(m^2+c_0^2 k^2)\right|
\le |m_L^2-m^2|+
K^2\left|\frac{v_Ld_L}{T_L^2\sin d_L}-c_0^2\right|
+B_LK^4/L^2,
$$

where the finite lattice coefficient $B_L$ in the preceding bound stays bounded. Use the continuous value for zero detuning. A uniformly bounded-rank termination changes the ordered Dirichlet index by at most that rank, so the bulk macro mesh vanishes at rate $O(L/N_L)$. Any end modes outside the oscillatory band remain separate from the extended spatial comparisons. This argument only uses the measured limiting gap and clock, the shared local guard and ruler, and a dense bulk mesh. The four worked prism panels instantiate the exact finite implications for one family.

The frequency and spatial implications concern lines with a resolved nonzero common contrast in both interior stencils. Establishing them with finite acquired records requires angle and native phase errors that vanish in macro units, alias-resolved appointments, and enough contrast on the stated receivers at each length. The longer routes allow additional sender and receiver addresses and larger count banks. The finite prism benches check local inputs at their four scales. They leave convergence in an independently constructed physical family conditional on its own calibrated gaps, rulers, clocks, and guard.

## Calibration evidence and its scope

Four executed prism panels use L = 1, 2, 4, 8 and N = 45, 180, 720, 2,880. Separate local two-sign clock and ordering count banks enclose the true physical total dwell and the scaled difference $L(a-b_L)=1/16$ at each panel. The exact normal form supplies 7, 14, 28 and 57 model modes at macro spatial phase at most 0.50. Their squared frequency residuals satisfy the finite bound. The complete lists follow from the source theorem. On 180 dimers, four long waves in these lists were also independently clocked and read spatially. The fixed 23/45-dimer carrier has its own 17-line acquisition. [Local calibration banks and model lines](refinement.json) · [Independent prism records](prism_lines.json)

To close this implication for a new realized prism, observers establish the alternating contact route, exact same-law guard, isolated exchange clock, and the two phase bench angles over the stated domain. The native return calculation supplies the tiny clock drift even when the individual clock intervals cannot resolve it. For empirical convergence across independently built devices, angle errors must shrink faster than $1/L$ to infer the common macro gap, and clock and effective ruler errors must tend to zero in their declared units. The measured massless reference and the separate finite half-duty result therefore have an explicit transfer premise. The construction concerns one guarded orientation mode along a guide.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
pkg=model.candidate_laws.interval_echo.openwave.row_30_native_wall.clocked_guard
.venv/bin/python -B -W error -m "$pkg.refinement"
~~~
