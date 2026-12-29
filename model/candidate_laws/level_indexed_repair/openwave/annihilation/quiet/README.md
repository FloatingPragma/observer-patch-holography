# Can two quiet fractions count photons on the same bearing? [OW-08]

**Yes, if the detector’s loss is calibrated per photon on the outgoing modes.** The count follows from two binary readings, even for photons on one bearing and without an upper limit on their number. Observer 5 resolved three deposits from the same payer when each arrived in a separately marked window. When three deposits shared one shutter setting and one readout, the apparatus gave the single-deposit response. This gives an operational check on the remaining detector premise. [Plan](PLAN.md) · [Paid records](books.json.gz) · [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=quiet-photon-count)

### What observer 0 measured

On the complete Level 0 sphere, each source makes one paid three-door turn per requested impulse. One ticket per turn enters its designated gate at 0, 8 or 16. Select any subset of gates before readout. Each selected gate attempts one payment to observer 5. Observer 5 attempts one payment through its ready door to 0. Observer 3 then pays the closing ticket. In the marked window 0 counts either that closing receipt alone or the receipt from 5 followed by the closing receipt. The same reporting door handles every multiplicity.

We tested all twenty placements of zero to three inputs, all eight shutters and both receiving priorities, giving **320 native windows**. Equal enrollment of the eight shutter settings gives a per-gate miss chance of 1/2. Combining two independent such settings by opening their union gives 1/4. The latter statistic uses the same measured windows with the exact multiplicities of the 64 switch pairs. These are supplied setting weights. The binary replies are actual payments. [Native acquisition](acquire.py) · [Bilateral reader](read.py) · [Counts](readings.json)

| Preparation | Quiet at 1/2 miss | Quiet at 1/4 miss |
|---|---:|---:|
| Two deposits on separate gates | 1/4 | 1/16 |
| Three deposits on separate gates | 1/8 | 1/64 |
| One third single deposits, two thirds separate triples | 1/4 | 3/32 |
| Three deposits through the same gate | 1/2 | 1/4 |

The mixture exactly imitates a pair at the first setting. The second distinguishes them. The last row agrees with a single deposit at *both* settings, even though the input gate has three authenticated receipts. This gate measures the number of occupied entrances. A single-particle calibration alone cannot transfer that result to shared-mode light.

A [two-station threshold experiment](../threshold/README.md) subsequently distinguished unsplit packets delivered through a single inlet before either station paid. It uses adjacent threshold settings to recover the two- and three-deposit fractions.

### A held test on one physical inlet

Three consecutive deposits from **the same payer 25** enter register 8. Before each slot, 8 uses ordinary funded turns to aim at 5 or at 7 according to the preselected shutter. Two actual pilot receipts from 16 delimit each science window in 5’s journal. Any payments used to set the shutter remain in that journal outside the marked windows. Register 8 receives no grant during its science attempt. A late reader reports only whether any of the three windows contained a payment from 8. Blanks yield three empty windows.

In 128 releases on both intake priorities this reader recovers **1/8 and 1/64** when all three slots carry a deposit, and **1/4 and 1/16** on every two-slot source. The single receiver and single reporting direction can count the three when the shutters act independently on the three occupied time slots. Photons sharing one unresolved optical mode still require the physical loss calibration below. [Single-inlet records](time-books.json.gz) · [Acquisition and independent local-window reader](time_gate.py)

### The finite implication

Tag the bound preparation independently of its daughter count, randomize the attenuation independently of the emission, and retain all enrolled windows, including silence. Let $t$ be the calibrated probability to miss one photon. For uniform passive linear loss into vacuum, each occupied mode's creation operator at the input maps to $\sqrt t\,a^\dagger_{\rm missed}+\sqrt{1-t}\,a^\dagger_{\rm seen}$ on distinct output modes. Projection onto no detected photons retains only the all-missed term. Its squared norm is $t^N$ on the entire $N$-photon subspace, including indistinguishable photons in one mode. Orthogonal missing modes preserve this identity on arbitrary superpositions. A positive operator with this same independently verified response on the populated sector also suffices. Blind directions, background clicks, losses before the instrument and varying efficiencies must be bounded on that sector. [On/off photon detection in the laboratory](https://sites.unimi.it/mgaparis/wp-content/PDF/CVP.pdf)

For the *same* source ensemble at both settings the two quiet probabilities are $F(t)=\mathbb E[t^N]$ and $F(t^2)=\mathbb E[t^{2N}]$. For integer $n\ge1$ and $0<t<1$,
$$
\Pr(N\ne n)\le
\min\left(1,\frac{F(t^2)-2t^n F(t)+t^{2n}}{t^{2n}(1-t)^2}\right).
$$
The numerator is the mean square deviation of $t^N$ from $t^n$. Any wrong count differs by at least $t^n(1-t)$, including arbitrarily many photons. Zero numerator certifies the multiplicity exactly. [Lean proof of the full bound for finite weighted samples](Quiet.lean) With finite data use a simultaneous upper bound on the numerator from the two readings and a lower bound on the denominator, including calibration uncertainty. These two settings bound the total fraction outside the nominated channel. Assigning that fraction to a particular rare channel requires another reading. The experimentally known five-photon channel of orthopositronium illustrates why the accuracy and spin-selected branching fractions must be stated. [Five-photon measurement](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.54.1947)

**Connection to the whole row.** Identify the initially isolatable electron and positron independently. Compare the pair, each input alone and the empty exposure. Match the common encounter to independent radiation readings on a closed charge, energy and momentum ledger, including detector recoil, changes of storage and escapes. If the residual energy is below the lowest allowed energy of any surviving parent on this setup, the [finite disappearance theorem](../README.md) excludes a survivor. Calibrated counter-efficiencies and the physical light identification still need verification on that same target. For the positronium follow-on, prepare and independently tag the bound singlet and triplet, measure their decay windows and apply the quiet test at $n=2$ and $3$ respectively. The inferred fractions constrain the dominant channels separately from rare alternatives. The paid experiment supplied neither bound positronium nor a quantum loss channel. The next microscopic comparison is a common-mode pair against two separately illuminated ports on the same calibrated radiation meter.

Run `python3 -IBS read.py` to verify the archived receipts or `python3 -IB acquire.py` in the law's environment to regenerate them. For the held single-inlet test run `python3 -IBS time_gate.py` for the books or `python3 -IB time_gate.py --acquire` for reacquisition.
