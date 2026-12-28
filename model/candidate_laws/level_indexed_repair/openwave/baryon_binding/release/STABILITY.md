# What can certify a bound baryon after release?

**OW-13 asks whether the two identified nucleons have persistent three-quark structure.** Resolve the proton's valence flavour content $uud$ and the neutron's $udd$ with flavour-sensitive probes and independent species identification. A colour-singlet reading, three source switches or a total charge alone leaves competing preparations. Specify the detector’s resolution and the allowed sea and gluon responses. The stability asked of a freely prepared neutron is stability against strong breakup. Its weak decay is observable on longer clocks. [PDG quark-model review](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-quark-model.pdf) · [Free-neutron lifetime](https://pdg.lbl.gov/2025/AtomicNuclearProperties/neutron.html)

### Read the relative positions and energy

For a tagged species, use its rest laboratory and local probe records. Choose a physical aperture $R$ and register a binary response $D$ for constituents too far apart to fit the specified bound configuration. Comparing *relative* ranges permits a moving baryon. Calibrate on resolved fragments and compact preparations, including apparent reunions. In a finite measured channel space let $Q$ project onto resolved separated outcomes and $P=I-Q$. Certify the detector inequality $\|D-Q\|\le\epsilon_D$ on this space. Unknown acceptance and missing outcomes must enter the error budget. The [native reunion](README.md) checks an alternative using working-contact distances only.

Let $H$ denote the time-independent energy generator of the **released strong sector**, calibrated against observer work. Include relevant radiation and apparatus exchanges in the accounting. The unitary evolution at the observer’s later clock readings must preserve the certified low-energy band. Obtain these quantities independently of later compactness measurements.

* **Fragment channels.** Include all separated $2+1$, $1+1+1$, screened and rearranged channels allowed by the charges and energy window. Cover any unresolved internal states by bounds valid for their *entire* subspace. For channel $j$, measured fragment thresholds, nonnegative relative kinetic energy and independently bounded residual interactions give $Q_j H Q_j\ge t_j Q_j$. Physical asymptotic standards can use colour-neutral fragments. For an unscreened triality sector, a separately calibrated flux-energy lower bound on the spanning graph and independently bounded kinetic and residual terms give another route to $t_j$. [Finite flux-energy implication](../../confinement/README.md)
* **Mixing.** Bound $\|Q_j H Q_k\|\le b_{jk}=b_{kj}$ for different fragment channels and $\|QHP\|\le v$ from coherent response or a certified symmetry. Bounds on a few diagonal line energies or a few transition amplitudes do not control a whole degenerate block. Set $T=\min_j(t_j-\sum_{k\ne j}b_{jk})$. For $x=\sum_j x_j$ in $Q$, the worst cross term is bounded below by $-2b_{jk}\|x_j\|\|x_k\|\ge-b_{jk}(\|x_j\|^2+\|x_k\|^2)$. Hence $QHQ\ge TQ$. These inputs test separate preparations and couplings. An unresolved channel with no certified lower bound blocks the inference.
* **Preparation.** Certify on the same released species that the probability of energy above a cutoff $E<T$ is at most $\delta$, including measurement error. One possible route uses the measured mean and variance and a one-sided energy-tail inequality. An energy measurement intended to characterize the undisturbed preparation uses fresh equivalent copies.

On a finite orthonormal panel, coherent work readings give a concrete test of the mixing bounds. Independently prepare $(|i\rangle\pm|j\rangle)/\sqrt2$ and $(|i\rangle\pm i|j\rangle)/\sqrt2$. Half the difference of the first pair of calibrated mean energies gives $\Re H_{ij}$. Half the minus-phase reading less the plus-phase reading of the second pair gives $\Im H_{ij}$. From componentwise modulus upper bounds in a rectangular array $M$, its largest row sum $r$ and largest column sum $c$ bound the operator norm by $\sqrt{rc}$. The panel must span the claimed sector or bound the omitted coupling independently. For a released preparation of mean $\mu<E$ and variance $s^2$, the one-sided variance bound gives $\delta\le s^2/[s^2+(E-\mu)^2]$. All these work probes can be made before the later separation reading is revealed.

### A bound at every later observer-clock reading

Let $\Pi$ be the spectral projection of $H$ onto energies at most $E$, and let $g=T-E>0$. Write $X=Q\Pi$ as a map from the low-energy band to the separated space. With $A=QHQ|_Q$ and $B=\Pi H\Pi|_\Pi$, invariance of the energy band gives

$$
AX-XB=-QHP\,P\Pi .
$$

Choose unit singular vectors with $Xx=sy$ and $X^*y=sx$ at $s=\|X\|$. The real matrix element of the left side between $y,x$ is $s(\langle y,Ay\rangle-\langle x,Bx\rangle)\ge sg$. Its absolute value is at most $v$ on the right. Thus $\|Q\Pi\|\le v/g$, including coherent superpositions and unresolved substates in the certified band. The zero map satisfies the same bound.

At any freely selected later clock reading a pure preparation splits into low- and high-energy amplitudes, with the latter of norm at most $\sqrt\delta$. The same argument for a purification covers mixed preparations and arbitrary coherences. Consequently

$$
\Pr(\text{detector reports separation at this reading})
\ \le\ \min\!\left(1,\,[v/(T-E)+\sqrt\delta]^2+\epsilon_D\right).
$$

It is sufficient to repeat the checks separately on both nucleon preparations and obtain bounds below the stated spatial detector sensitivity. In the exact uncoupled, cold and ideal-detector case the probability is zero. The bound applies to the chosen reading after unobserved release. A sequence of invasive monitors needs its own dynamics. To exclude a completed *on-shell breakup* exactly, certify that all accessible asymptotic product channels in the conserved strong sector have energy above the whole preparation’s support. Finite-distance tails and asymptotic outgoing products are different detector questions. Larger finite domains require renewed control of channel coverage, thresholds and boundaries.

### A coherent control that matters

Use a compact state of energy 1 and two separated basis states each reading 6 in isolation. Couple the compact state to their symmetric superposition by $v=1/4$. When the separated states have zero mutual coupling, the exact maximum transfer from the compact state is $1/101$. Change only their mutual coupling to −5. Their symmetric superposition now has energy 1 and the same release transfers **all** probability to separation at $t=2\pi$ in these clock units. Each original diagonal energy and each compact-to-separated amplitude agrees. A coherent channel probe distinguishes the two models. [Exact finite control](control.py)
