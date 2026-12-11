# Adding and removing a charge above one stationary reference

**The twelve-site device gives 0.25253719 for either single switch, but 0.50660209 when both are thrown.** The joint excess above two singles is 0.00152770. Its sign changes with the size of the device. The individual reading includes 0.25 in a single connecting link. The interior relaxes, with a decrease of 0.13974 to 0.14092 lowers four to seven sites into the arm when the total increases by one. These are stationary charging costs of the measured medium.

The [source and timing controls](MEDIUM_SOURCE.md) start on the enrolled 10–11 birth of `20261203-electric-seams-v1/level4`, seed 2026120113. The manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The journal fixes enrolment and one sharp assignment. The tree shutters, additional stocks, clocks and coherent operations are supplied on replicas. All times below count local comparisons at 10 and 11 using the neutral rate and the agreed schedule $h=1/3$. The binary count examples are simulated.

## One arm with two suppliers

Take the A path from the [source](MEDIUM_SOURCE.md), using its first $m=8$ or 12 positions. Mobile sites carry a lower $L$ or a vacancy. The first mobile owner is 10. Let $n_i$ be one for $L$ and zero otherwise. The pinned side branches carry $c_i=1,2,1,2,\ldots$ positive thirds, starting at 10. Put a donor at 11 with occupancy $d$ and a chain of three colours at 9, 262 and 263. The far collector at 1082 or 1078 has occupancy $t$. Reserve 8 for the upper. Use just the stated links on this tree. The [apparatus calculation](terminals.py) lists the closed contacts and verifies every retained edge in both the ordinary and extended arrangements.

Prepare the strict double at 10 with 11 vacant. Retain the lower-at-10 branch of probability $1/2$ over both collars. Move the upper from 11 into 8, then the lower from 10 into 11. The remaining mobile positions start in the first sharp word for length $m$ in the [launch list](MEDIUM_SOURCE.md). This prepares the $10$ endpoint setting, where the digits are $d,t$ in that order. The neutral arm has $m/2$ lowers. The measured total charge fixes the interior count at $m/2+1-d-t$ in any of the four settings. Every transfer includes its donor or collector.

Keep the exchanges with the two suppliers off during a reading. All internal exchanges stay on. The tree carries no free face mode. Its cut readings in thirds, oriented from donor to collector, are the prefix sums of

$$
(3-3d,\ c_1-3n_1,\ldots,c_m-3n_m,\ -3t).
$$

Thus the two outside links read $3(1-d)$ and $3t$. Write $F_j$ for the intervening readings. After subtracting the identical side-branch costs the registered generator is

$$
H_{dt}=\frac{(1-d)^2+t^2}{4}
 +\sum_{j=1}^{m-1}\left(\frac{F_j^2}{36}+\frac{J}{2}(I-S_{j,j+1})\right).
$$

$S$ swaps the stocks and writes the electric transfer. In a tree the labels fix the field, so no additional sum over unresolved paths enters the spectrum. This is the simultaneous [release calibration](RELEASE.md) with no extra cost per load difference. There is a separate load control below.

**Which reference is stationary?** The lowest word superposition in each sector is unique and strictly positive. Neighbour swaps connect the words, and a sufficiently large scalar minus $H$ is an irreducible nonnegative matrix. The [integer bounds](medium_bounds.py) put the $10$ ground strictly below $00$ and $11$, and those strictly below $01$, at every registered length and gain. This selects the reference within the specified total inventory. A filter prepares it. No spontaneous cooling is assumed.

**Why should the single costs be equal?** Reflect and complement each binary mobile reading, sending $(d,t)$ to $(1-t,1-d)$. The charges reverse order and sign. By zero total charge the prefix fields reverse order, and all internal swaps are carried into their reflected swaps. The side costs are independent of occupancy. This proves an isometry of the complete calibrated internal and terminal energy measurements. It fixes the two reference settings $10$ and $01$ separately and maps $00$ to $11$. The states are conjugate on this apparatus. The transformation concerns the binary motion and the combined electric readings, with the colour supports fixed by construction. It supplies no charge-conjugation theorem for free particles.

Let $E_{dt}$ be these four minima. The single cost is $E_{00}-E_{10}=E_{11}-E_{10}$. The signed interaction is $E_{01}+E_{10}-E_{00}-E_{11}$.

| Mobile sites | Unit-gain single | Unit-gain joint | Unit-gain interaction | Half-gain interaction |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 0.25390898 | 0.49245300 | −0.01536495 | −0.00279464 |
| 12 | 0.25253719 | 0.50660209 | +0.00152770 | +0.00006934 |
| 16 | 0.25268268 | 0.50522121 | −0.00014415 | +0.00000306 |

For 16 sites reroute the twelfth side branch to 1078 and 1045. Continue the arm through 1076, 1044, 1224 and 1227 to the collector 1226. This is a separate supplied extension used for the energy bounds. These three sizes give no infinite-size error estimate.

## Read the two switches separately

Select the neutral reference from its sharp word by the duration filter described below. Put the control in equal superposition. Only on the test branch exchange the near supply, the far supply or both. Check that the selected output sector $s$ was reached, accepting the reference branch unconditionally. Retain the failures. Wait $n$ comparisons, undo the swaps on the test branch and interfere. Use matched full-swap pulses with the material dwell and field exposure suspended during the switches. The pulse conventions here are distinct from the stepped loader. The preparation uses the latter.

Write $X$ for the selected swaps, $g$ for the reference ground and $P_s$ for the required sector. The prepared test vector is $P_s Xg$ with squared norm $p$. Read both quadratures of the normalized overlap. For eigenvectors $f_j$ and energies $e_j$ in $s$, the acceptance and the complex hand are

$$
p_{\rm keep}=(1+p)/2,\qquad
z_n=\frac{1}{p_{\rm keep}}\sum_j|\langle f_j,P_s Xg\rangle|^2
               \exp[ihn(e_j-E_{10})].
$$

For 8 and 12 sites the leading weight dominates all other weights combined at either gain. The [counter](terminals.py) retains every line. Its inversion allows arbitrary phases on all but the first. On $2^{16}$ accepted trials per hand, the joint 99% complex error over 480 sign panels is bounded by $2\sqrt{\log(960/0.01)/2^{16}}+0.001$. The last allowance includes the filter. Indeed initial trace distance $\epsilon$ changes an accepted sign numerator by at most $2\epsilon$ and the acceptance by at most $\epsilon$. With acceptance at least $1/2$ the combined complex error is bounded by $8\sqrt{2}\epsilon$. The code checks this against the pass and stop bands.

If the leading normalized weight is $a$, the remaining sum $b$ and the error radius $r$, the relative phase after measuring zero delay has error at most $2\arcsin((b+r)/a)$. This is below $\pi/3$. Use one step on the principal branch, then double the duration through $2^{18}$, picking the nearest turn to twice the previous angle. The energy enclosures place all differences below $\pi/h$. The detector simulation resolves the joint interaction, including its sign, in all four cases. At length twelve and unit gain it gives **0.001517 to 0.001539**.

## Charge at a second interface

In a second experiment use the two mobile arms A and B of the [coherent source](MEDIUM_SOURCE.md), with just the central exchange turned off during the dwell. Their first colours contribute 1 and 2 respectively. Complementing the B occupations gives the A energies on the opposite charge. Denote by $e_s$ the A minimum with $m/2+s$ lowers, omitting the centre link. At the two tested lengths and gains the balanced reference $s=0$ is again the unique lowest preparation. Direct enclosure checks $s=\pm1$. For $|s|\ge2$ the stem alone costs at least 1. The next two cuts on either side carry magnitudes at least 4 and 3, since one site absorbs at most two thirds and the first two together at most three. The resulting lower bound $1+2(16+9)/36$ exceeds $2e_0$.

Transfer one negative charge between the arms in either direction. The pair readings are

$$
G_\pm=\tfrac14+2(e_{\pm1}-e_0).
$$

At length twelve and unit gain they are **0.25507438** and **0.36962311**. The first interior difference is $0.00253719$ from electric work $-0.03119557$ and exchange work $+0.03373276$. The second is $0.05981155$. This comparison keeps the same near end for addition and removal. The unequal values distinguish it from the reflected experiment. The average interior cost $(G_++G_- - 1/2)/4$ is invariant under a common linear energy shift per lower on arm A. The calibrated central detector gives **0.031171 to 0.031178** at unit gain and **0.013113 to 0.013119** at half gain. These intervals include the preparation and counting uncertainties below.

### How the central detector selects its line

The [calculation](medium.py) retains both strict alternatives in a common collar. Each input arm is a sharp word with parking energy $V$ from its observed internal fields. For $n=0,\ldots,511$ compare $n$ active exposures against the corresponding number of parked exposures. Place all parked steps first. A uniform coherent duration control with phase correction $hn(e_s-V)$ and uniform postselection multiplies a line of energy $e$ by

$$
\frac1{512}\sum_{n=0}^{511}\exp[-ihn(e-e_s)]
$$

up to the common parked phase. Repeat four times, applying the accumulated waits before all active exposures. Keep equal total durations. Run the two independent controls in parallel. During the paired preparation the signed centre flux controls the tuning coherently. The applied phases, including the fixed field on the central link, are tracked through the initial read. Choosing a wrong frequency would lose heralds. All subsequent delay readings are taken with the tuning controls removed.

The lowest-line amplitude on each sharp input follows from the numerical eigensystem. The [integer check](medium_bounds.py) independently verifies each tuning energy. With error allowance $10^{-8}$, the main-line power is bounded below by the eighth power of $\operatorname{sinc}(512h\,10^{-8}/2)$, where $\operatorname{sinc}(x)=\sin(x)/x$. Take the smaller separation $d$ from the second line and from the uppermost line to the next clock alias, subtracting the tuning allowance. Every other power is at most $(512\sin(hd/2))^{-8}$. Both the positive separation and the complete finite eigensystem residual are checked. If $b$ is this last bound and $p$ bounds the desired retained weight from below on either arm, the unwanted fraction on a product is at most $2b/p$. The corresponding complex hand error is bounded by $2\sqrt{2b/p}<0.0005$. This step uses numerical spectral bounds. Only the integer proof of the lowest energies below is independent of floating-point accuracy.

Condition on both flags. The two sectors now interfere at the centre. Retain the component with opposite endpoint bits connected by a central swap between the neutral and selected charge sectors. Read the swap sign, or its quadrature with forward off-diagonal entry $i$ in the order neutral, transferred. Return a fair sign for all rejected word combinations. A bare swap on equal endpoints would add a diagonal signal. The [independent full-chain test](test_medium.py) checks the selected matrix element and that unwanted term.

For one arm let $p_0,p_s$ be the sharp-input probabilities in the two ground vectors. Their complementary partners have the same probabilities. Up to filter errors the two-arm yield is $(p_0^2+p_s^2)/2$. The visibility is $2p_0p_s M/(p_0^2+p_s^2)$, with $M$ the square of the one-arm ground overlap on word pairs differing only at the first site. For the twelve-site, unit-gain runs the two yields are 0.000119 and 0.000269. The corresponding visibilities are 0.479 and 0.248. The decoder uses the full post-filter vectors, including their other frequencies. Recording the path instead would give zero coherence and no reading.

Use $2^{15}$ independent heralds per hand at zero delay and powers of two through $2^{17}$. For the eight registered choices of length, gain and direction the simultaneous 99% complex radius is $2\sqrt{\log(608/0.01)/2^{15}}+0.0005$. Divide it by the smallest observed contrast and take twice the arcsine for the initial-phase-subtracted error. Refuse an unresolved contrast or inconsistent turn. The stated coverage applies to the vacancy panel. The upper substitution is a separate control.

### Integer energy bounds and a polarization test

Write $M=3600H+dB$ for $d=0,\pm1$. The perturbation $B$ counts lowers on A sites four through seven. For any strictly positive integer vector $x$, the smallest and largest component ratios $(Mx)_i/(3600x_i)$ enclose the lowest energy. Multiply the two component inequalities by the positive ground vector to see this. The [independent calculation](medium_bounds.py) uses a numerical proposal followed by integer relaxation. Every final inequality is evaluated over all words with integer arithmetic. The energy intervals have width at most $2\times10^{-11}$. The mixed differences have width at most $8\times10^{-11}$.

Let $E(d)$ denote the ground energy of $M/3600$. Using the unperturbed ground as a trial at both signs gives

$$
3600(E(1)-E(0))\le\langle B\rangle\le3600(E(0)-E(-1)).
$$

Read $\phi_3,\phi_7$ on the two cuts just after positions three and seven, with flux directed back toward the centre. Then $B=(6-\phi_3+\phi_7)/3$. At twelve sites and unit gain the change on adding one lower lies between **−0.140914 and −0.139743**. Two banks of 65,536 independent ground readings give simultaneous comparison error below 0.036 at 99% by Hoeffding for the difference of two means in $[0,4]$. The negative sign rules out adding a single lower to an otherwise unchanged medium. The other occupants rearrange.

## What changes the result?

**Reopen the centre.** With eight sites per arm restore the fifteenth exchange. The [full 12,870-word calculation](medium_open.py) mixes the two charges. At unit gain the lowest gap is 0.369279. The central flux is even under reflection and complementation. The reference ground is even and this first excitation is odd, so it is invisible to that reader. The first visible gap is 0.370681. Its weights on central charge $-1,0,+1$ in units of $e$ are approximately 0.278, 0.528 and 0.194. A sharp negative transfer has ceased to be a stationary line. These spectral values are numerical. [Independent ordering and leakage checks](test_medium_open.py)

For an initial sharp centre sector $q$, let $u$ be the probability of unlike endpoints. With $t=J/2$ write $H=H_0+t(I-S)$ for the restored swap. In the interaction picture the leading exit amplitude has norm $t\tau\sqrt u$. The two neighbouring exchanges and the central field give $\|[H_0,S]P_q\|\le 2J+(2|q|+1)/4$. Integrating the variation of the swap costs at most $t\tau^2$ times half that bound. After removing the scalar phase, the unitary remainder costs at most $(t\tau)^2/2$. For $u=1$, $|q|=1$ and one comparison this proves exit probability at least $121/20736$ at unit gain and $1/324$ at half gain.

**Change the load calibration.** Add $8(n_i-n_j)^2$ to each internal occupied-vacant bond, as in the [loaded-contact reader](TRANSFER.md). In the eight-site vacancy device the nominal $10$ reference now lies above the other sectors. The single difference is about $-0.74984$. On an all-single upper/lower background the load contrast vanishes. Even without that extra term, replacing an upper changes the arm's electric charge by the same amount as filling a vacancy while changing the load by zero. The [source labels](MEDIUM_SOURCE.md) distinguish those two readings.

**Interpretation.** The exact symmetry fixes a comparison of the installed meters including their suppliers. A shift proportional to conserved load still adds equally to both *complete* configurations and changes the portion assigned to a single added stock in the vacancy arm. The opposite switch carries the opposite reassignment. The symmetric and mixed readings survive. The charge-even threshold is a reproducible work difference in this medium. Independent particle identification and a rest calibration for one mobile excitation remain open. No external mass enters the calculation. Reproduce the comparisons from the [experiment index](README.md#reproduction).
