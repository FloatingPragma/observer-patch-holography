# What does a sharp clock reading do to the energy?

**2a · [PC-008733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/) and OW-03 calibration.** At observer 10, one registered bit is positive once in 39 issues. A thermal description that returns this pattern exactly with a sharp detector has a testable consequence. If the rise in mean energy on a hit takes its smallest possible value, asking again after **half an issue interval** must give another hit with probability **0.40550…**. A different clock fits the entire sampled record and gives **zero** there.

The [payment books](PAYMENTS.md) supply the binary sequence. The [single release](BURSTS.md) changes it. Equal physical spacing, a closed thermal system and a projective detector are proposed interpretations. There is no measured temperature, fractional issue time or particle mass in these trials. This is a finite instrument question suggested by [Qian's thermal test](https://github.com/OpenRSI-Foundation/physics-commons/issues/19243). It does not decide unitary evolution of a cosmological patch.

## Two ways to test the clock

Take n ≥ 2 samples, spacing $\Delta>0$, period $\tau=n\Delta$. Use a finite Hamiltonian H, $U=\exp(-iH\Delta/\hbar)$, $\rho=\exp(-\beta H)/Z$ at $0<\beta<\infty$, and a fixed projector P for yes. Write $P_j=U^{-j}PU^j$. Measure a hit probability $1/n$ and either of the following on identical preparations.

1. The unsymmetrized equilibrium readings $\operatorname{Tr}(\rho P_jP)=0$ at all lags $1\le j<n$, both quadratures.
2. For each such lag perform just two measurements, at zero and lag j. Use the Lüders rule, retaining $P\rho P$ before normalization on a hit. **No pair has positive probability of two hits.** This version needs no measurement of a complex correlation.

Both imply that $P_0,\ldots,P_{n-1}$ are an orthogonal partition of the identity. For the first, stationarity and expansion give $\operatorname{Tr}\rho(\sum P_j-I)^2=0$. Faithfulness forces the operator sum to be I. Compress to each summand to see that all other products vanish. For the second, $\operatorname{Tr}\rho PP_jP=0$ forces $P_jP=0$ by positivity and faithfulness. Translate to every pair. The resulting projection sum has probability one and hence is I. Translating the sum by one step gives $P_n=P_0$.

Therefore **all** integer-step joint and sequential answers are fixed. One phase is selected uniformly. After a yes the next yes comes at exactly n steps, with certainty, regardless of which other integer samples were requested in between. Exact zeros and the undisturbed evolution between queries matter. A classical phase average of a word alone establishes neither laboratory test.

## The energy comparison

Put
$$
 h=\frac{2\pi\hbar}{\tau},\qquad z=e^{-\beta h},\qquad
 \sigma=nP\rho P,\qquad D=\operatorname{Tr}H(\sigma-\rho).
$$
Here h is an energy spacing. The sharp lower bound is
$$
 \boxed{D\ \ge\ h\left(\frac{n-1}{2}-\frac{z}{1-z}
                   +\frac{n z^n}{1-z^n}\right).}
$$
The unread yes/no measurement raises mean energy by exactly $2D/n$. Indeed, the terms $P\rho$ and $\rho P$ each have energy trace $\operatorname{Tr}(H\rho)/n$ by translation and the partition. Expand $P\rho P+(I-P)\rho(I-P)$. Resolving all n phases without reading the result raises mean energy by D, because each conditional phase has the same energy. These are changes of the system's mean energy. Assigning work or heat to an actual meter requires a model of the meter.

The conditional mean **above the ground** obeys
$$
 \operatorname{Tr}(H-E_{\min}I)\sigma\ge (n-1)h/2 .
$$
If the whole closed predictor after the hit may spend at most the rest energy $mc^2=2\pi\hbar/\tau$, then on 20 commands it needs at least **9.5** such units and on 39 issues at least **19**. This excludes that particular budget. A reference, an active meter or a continuing drive can supply resources outside it.

## Proof for arbitrary rank

Since $U^n$ commutes with P, split into eigenspaces of $U^n$. Both H and P act blockwise. Within a block let W be the range of P there. The n translates of W are mutually orthogonal and exhaust the block, and $U^n$ is a scalar phase. Removing an overall phase from U gives a cyclic shift of these n copies of W. Fourier transformation on the copy index identifies each root space with W. All n roots occur with the same multiplicity and P has every matrix block $I_W/n$ in these coordinates. Consequently $n\mid\dim H$. This is also the premise of the [entropy and purity bounds](ENTROPY.md).

Let $H_k$ be H restricted to root k and carried to W, $0\le k<n$. Its energies are of the form $e_0+h(k+n m)$ with integer m and a common block offset $e_0$, after choosing the root order. Repeated energies and independent rotations within each root are allowed. The numerator of the conditional energy is
$$
 Z\operatorname{Tr}(H\sigma)
  =\frac1n\sum_{\mathrm{blocks}}\sum_{k,l}\operatorname{Tr}
      (H_k e^{-\beta H_l}) .
$$
For each pair, the squared overlaps of the eigenbases form a doubly stochastic matrix. The smallest trace occurs by matching ascending energies of $H_k$ with ascending energies of $H_l$. Indeed the Gibbs weights decrease, and removing an inversion cannot increase the cost. Equivalently the minimum over doubly stochastic matrices is attained at the sorted permutation. All these lower bounds use the **same** sorting within each root.

Group one energy of each root at each sorted index. Each resulting list has n distinct energies spaced by at least h. The expression after sorting, divided by Z, is the average of their uniform means, weighted by the Gibbs masses of the lists. This proves the ground bound. Subtracting the original thermal mean leaves the same mixture of uniform minus Gibbs means.

Sort one list increasingly. Increase one gap by raising all m levels above it together. With q their total conditional Gibbs mass and $\mu_+,\mu_-$ the respective upper and lower conditional means, the derivative of the difference is
$$
       m/n-q+\beta q(1-q)(\mu_+-\mu_-)>0.
$$
Indeed $q<m/n$. Thus every minimizing list must be consecutive. A geometric sum gives the displayed minimum. A single consecutive list, with P projecting onto the uniform superposition of its energy vectors, attains it.

## What equality forces between samples

Equality in every pairwise trace comparison also forces a common eigenbasis. Varying one matrix by infinitesimal unitary conjugation at a minimum gives $[H_k,e^{-\beta H_l}]=0$. Strict monotonicity gives pairwise commutation of the energies. In a common basis there can be no strict inversion between any two energy lists. Order by the sum of the energies to sort all of them at once, allowing ties. The result is an orthogonal direct sum of consecutive ladders with arbitrary offsets, one uniform hit ray per ladder.

Thus on **any** state supported on the hit space at equality the probability of a hit at time t, with no intermediate interrogation, is
$$
 \left|\frac1n\sum_{j=0}^{n-1} e^{-ijht/\hbar}\right|^2 .
$$
Offsets drop out on each orthogonal ladder. At $t=\Delta/2$ this gives $1/[n^2\sin^2(\pi/(2n))]$. This is a sequential probability. It is generally different from an unsymmetrized equilibrium reading.

**Control.** Replace energies $jh$ by $(n-1)jh$, retaining the uniform hit ray and recomputing the Gibbs preparation at the same temperature. This permutes all residues modulo n. All integer queries still agree, but the half-step answers change.

| Dates per turn | Minimum D, half-step hit probability | Lifted spectrum, half-step hit probability |
|---|---:|---:|
| 20 | 0.406119 | 0.002515 |
| 39 | 0.405504 | 0 |

The test requires resolving an interval **after** a hit on otherwise undisturbed copies. A detector that resets the preparation inside a higher-rank yes subspace may change the energy cost. A supplied projection update is part of this conditional comparison.

Run **python3 -IBS heat.py** here. The [replay](heat.py) reads the two sample grids, checks lifted spectra, rotated two-dimensional root spaces and the unread energy formula. The proof above covers arbitrary finite multiplicity.
