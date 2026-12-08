# Signed neutral-stock frequencies about a conical crossing: method note

**Scope**: One neutral load-one stock on a supplied periodic array of Reciprocal Seam twelve-port cells (the motif of Level 202 owner 1431127786, mouths 0, 2 and 8, release `20261203-electric-seams-v1`), evolved by a specified continuous exposure of all internal and gateway bond generators, read by commissioned instruments on fresh copies: a two-arm path interferometer, a dimer clock on a supplied calendar, translation readers, a current reader and column detectors. Lowest conical doublet, period N = 384, refinement N = 48 to 1,536. The settled-matter face result stands on a separate construction (an earlier Level 202 material archive, native ordinary repairs, a commissioned translation and an ideal analyser) and is reported beside it. Retrospective exact computation and seeded draws of computed outcome laws. Local grade Partial; filing on HOLD.

## Equations

**Local update.** Every active bond (i, j) between ports contributes

$$H_{ij}=8(n_i-n_j)^2+\tfrac12(I-S_{ij}),$$

with $n$ the load and $S_{ij}$ the exchange of the two ports. For one load-one stock on vacant ports this gives $2H$ a diagonal entry 17 per incident bond and −1 per hop. Each cell has 30 internal bonds; mouths 0, 2 and 8 join the A cell at $(m,n)$ to the B cells at $(m,n)$, $(m-1,n)$ and $(m,n-1)$. At translation phases $(u,v)$ the 24-port Bloch block carries $-\tfrac12 e^{-i\phi}$ on the three mouth pairs, with $\phi=0,u,v$. The exposure $t$ advances every copy by $e^{-iHt}$, held fixed during flight.

**Spectral map.** With $x=2E$ and $y=x-85$, eliminating the nine interior ports of each cell gives the full characteristic polynomial

$$L(y)\left[P(y)^2-\rho^2Q(y)^2\right],\qquad \rho=\left|1+e^{-iu}+e^{-iv}\right|,$$

$P$ of degree 7, $Q$ of degree 4 and the flat factor $L=(y-1)^4(y^3-19y^2+13y+41)(y^3-17y^2+11y+37)$. With $F=P/Q$ the dispersive pairs solve $F(y)=\pm\rho$. The valleys $(u,v)=\pm(4\pi/3,2\pi/3)$ have $\rho=0$. On the lowest pair the valley is the root $y_*$ of $P$ in $81.19\le x\le81.23$, and the slope per unit of $\rho$ is $s=1/(2F'(y_*))$.

**Mode family and bound.** With $a=2\pi/N$, $v=2\pi/3+a\eta$, $u=\pi+v/2+ak$, $r=\sqrt{k^2+3\eta^2/4}$ and $B=k^2/2+\eta^2/4$,

$$\left|\frac{|E_\pm-E_*|}{a}-sr\right|\le a\left(\frac{B}{352}+C(r+aB)^2\right),\qquad C=\frac{51}{4\cdot176^3}.$$

The limiting signed frequencies obey $\omega^2=s^2k^2+3s^2\eta^2/4$. The gap of the Klein-Gordon limit along k is $(\sqrt3/2)s|\eta|$ in these scaled units, set by the selected transverse phase.

**Instrument.** O compares a target arm with a reference arm parked at the corner doublet $E_*$. Its two path quadratures give $\Pr(\text{bright }X)=(1+\mathrm{Re}(z))/2$ and $\Pr(\text{bright }Y)=(1+\mathrm{Im}(z))/2$ for the overlap $z$ of the two arms. At waits $t_n=\pi 2^n$, $n=0,\dots,13$, the measured angle $\alpha_n$ is unwrapped within the radius $\arcsin(2\epsilon+2\sqrt2R)$, where $\epsilon$ is the coarse-window failure fraction plus $R$ and

$$R=\sqrt{\frac{\ln(2\cdot320/0.01)}{2\cdot2^{25}}}+2^{-32}.$$

The intersection of the allowed windings over the fourteen waits is the signed frequency interval relative to $E_*$, in units of the scheduled exposure π per tick.

**Clock.** The isolated dimer transfers with probability $\sin^2(T/8)$ at a quarter tick of exposure $T$. A Clopper-Pearson interval at tail $0.01/640$, widened by $2^{-32}$, gives $T$. A frequency per exposure is $\pi f/T$.

**Spatial reading.** The translation readers return $\Pr(\text{bright})=(1+\cos(2\pi k/N))/2$ and $(1+\sin(2\pi k/N))/2$; the index is the unique $k$ within $2R$ on both quadratures. The current reader's outcomes $\pm1/2$ give $s\in[(p_+^{lo}-p_-^{hi})/2,(p_+^{hi}-p_-^{lo})/2]$. The forecast of a held magnitude is $[\max(0,s_-\rho-C\rho^2),s_+\rho+C\rho^2]$ with $\rho$ from the measured indices.

**Travel.** The column detectors read the occupied column $c$ of every copy; the observable is the mean $\bar c$, with Hoeffding radius $383R$.

**Settled matter on the face.** For spatial settings $m=0,1,2$ the coherent launch has coefficients $e^{-2\pi imx/6}/\sqrt6$ on the six face sites. Each wait applies ordinary repairs to every registered seam and one face step $h=1/3$. The analyser reads the translation contrast $c_m(w)$; the relative temporal advance is $\arg(c_m(w)/c_m(0))$.

## Terms and code

Research code paths are relative to the repository root. Line numbers were checked in this worktree.

| Term | Research code | Package replay |
| --- | --- | --- |
| Bond terms, diagonal 8.5 and hop −0.5 per bond | `model/candidate_laws/reciprocal_seam/openwave/row_30/cell_readings.py`, `bonds` (line 50) | not rebuilt; uses P and Q |
| Bloch block, mouth phases | `cell_readings.py`, `block` (line 68) | not rebuilt |
| P, Q, L and the elimination | `row_30/cell_spectrum.py`, `twice_onsite` (line 26), `polynomials` (line 43), `spectral_map` (line 66) | `headline.py`, `Map`, `sturm_real_roots`, flat-factor product in `check_spectrum` |
| C and the bound | `cell_spectrum.py`, `INVERSE_REMAINDER` (line 23), `positive_on_low_interval` (line 73) | `check_spectrum` (all 36 refinement rows) |
| Mode family, fits, held-out misses | `premises/choice_ledgers/row30_winding.py`, `energies` (line 46), `cone_bound` (line 58) | `rho_mode`, `Map.branch`, `check_winding` |
| Reference arm at K, corner filter | `cell_readings.py`, `at_corner` (line 84), `sources` (line 92) | not rebuilt |
| 24-port source synthesis by a spanning tree | `cell_readings.py`, `prepare_cell` (line 100) | not rebuilt |
| Dimer clock and its interval | `cell_readings.py`, `dimer_hand` (line 133), `binomial_interval` (line 161) | `clopper_pearson`, `check_clock`, `reject_three_pi` |
| Current reader and s interval | `cell_readings.py`, `slope_calibration` (line 168) | `check_cell` |
| Translation readers | `cell_readings.py`, `translation_readings` (line 178) | `check_cell` |
| Phase unwrapping | `cell_readings.py`, `phase_interval` (line 195) | `phase_interval` |
| Forecast, signed clock, calibrated frequency | `cell_readings.py`, `spectroscopy` (line 216) | `check_cell` |
| Packet and quiet control | `cell_readings.py`, `packet` (line 273) | `packet_stats`, `check_packet` |
| Settled face, translation fringes | `row_30/flux_release.mjs`, `release` (line 66), `translate` (line 81), `translationFringe` (line 89), `compare` (line 108) | `check_flux` (exact rationals) |
| Settlement and zero advance | `row_30/SettledMatter.lean`, `sweep_quiet` (line 53), `unread_field_preserves_matter` (line 66), `flat_excludes_positive_slope` (line 75) | not rerun |
| Sphere arrivals and level counts | `row_30/port_graph.py`, `held_read` (line 198), `report` (line 234) | `check_ports` (read back) |

## Results beside their gates

| Result | Gate | Value |
| --- | --- | --- |
| Valley energy of the lowest doublet | inside the stored bound | $E_*\in[40.6046176983,40.6046176984]$ |
| Slope per unit of ρ | recomputed from P and Q | $s=0.0028113373$ |
| Dispersive pairs and flat bands | Sturm count, exact product | 7 simple conical doublets, 10 flat bands, four at E = 43 |
| Refinement, N = 48 to 384, η ∈ {−2, 0, 2}, k ∈ {0, 1, 3} | every mode inside the bound | 36 of 36; at k = 3, η = 2, N = 384 the positive magnitude 0.009645454 against the limit 0.0097388 |
| Winding fits at N = 384 | held-out misses | largest relative miss 1.911 × 10⁻⁴; c/(s·a) from 0.95592 to 1.01399; gap over (√3/2)·s·a equal to 0, 1.00236, 2.00936, 3.02096, 4.03707, 6.08260 and 1.99046 at η = 0, 1, 2, 3, 4, 6, −2 |
| Current calibration | Clopper-Pearson, 99% simultaneous | s ∈ [0.002780320, 0.002836968] from 188,999, 514 and 33,364,919 outcomes |
| Dimer clock | quarter-tick rate | T ∈ [3.137469362, 3.143220694]; 3π rejected (0.85355 predicted, 0.14634 read) |
| Held lines, computed from the spectral map | inside forecast and both signed intervals | 45,999.9; 80,047.8; 157,816.4; 122,432.9 (10⁻⁹ per exposure) at (1, 0), (1, 2), (4, 2), (1, −2) |
| Positive line at (1, 2) after the clock calibration | interval excludes zero | 0.000079925 to 0.000080237 per exposure |
| Packet means after 1,024 ticks | separated from the quiet control by more than the radius 0.156 | −8.97816, +8.98428, quiet +0.00131 (computed −8.97776, +8.9824, 0) |
| Settled face, m = 0, 1, 2 | contrast unchanged at 1 and 4 waits | zero free temporal advance at all three settings |
| Level 1 sphere, launch 0/1 to owner 3 | forecast within error plus sampling radius | 358,054 of 524,288 against 0.681742 (read back) |

## Not computed in this package

- The 24-port evolution, the draws and the packet code are not rerun; [headline.py](headline.py) recomputes every headline number from the stored counts and the polynomial coefficients.
- The packet at η = 2, 4, 6 was not run in the research record; 8.694, 7.863 and 6.571 columns are group-velocity estimates.
- No ruler-and-bearing record of a transverse displacement (experiment E30-A).
- No mover under the law's own registered process, timed and ranged by one observer (experiment E30-B).
- No dependence of the conical form on the coefficients 8 and 1.
- No laboratory units: lengths are cell translations and times are material exposures on the supplied calendar.
- The Lean modules were not rerun for this package.
