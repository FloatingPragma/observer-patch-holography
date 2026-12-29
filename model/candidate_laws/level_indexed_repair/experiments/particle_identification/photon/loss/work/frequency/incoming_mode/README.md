# Can the receiver distinguish an incoming phase from a phase it generates?

While one released unit from 1940 is still travelling, observer 2011 receives exactly the same paid word as it does from a one-link substitute. Its next work payment and the entire onward journal also agree. Elsewhere, Ada and Bea can distinguish four phases loaded directly into their chamber. These records support a quantitative test of whether an incoming excitation can carry that distinction to a receiver.

### 2a, 2b · What is measured before capture?

Stop at 2011's first receipt from 1994, before its first outgoing payment. The two guided flights from 1940 have made five or seven payments by this cut. Across seven guide/background combinations, the local substitute yields the same word `03` at 2011. Either funded preparation buys its next job to 2004 without a grant, while a dark preparation requires one. All 14 funded continuations give identical *new* payment journals through 417→160. On independent forks, two neighbouring face circulation readings distinguish the remote flights from the substitute by changes of (−2, 2) and (4, 1). Those readings establish a record of the different paths. Which optical phase, if any, the travelling signal transfers is open. [In-flight measurements](../../../../flight_field_energy/README.md)

### 2a · A receiver with two calibrated phase readings

Ada and Bea recorded signed work on chamber bins 31 and 32. The real and imaginary quadratures are the two measured work differences divided by −256 and +256 respectively. An unmasked population instrument supplies a second reading of the imaginary quadrature on matched, conjugate preparations. Use four equally weighted direct standards with known unit Bloch vectors $s=+X,-X,+Y,-Y$. For each standard write the measured output as $w_s=X_s+iY_s$. Combine both quadratures in the complex contrast

$$
K=\tfrac14\sum_s w_s\,\overline{(s_x+i s_y)}.
$$

| Direct chamber standards | Real part of K | Imaginary part | Maximum error per component |
|---|---:|---:|---:|
| Signed work on both axes | 0.999998848 | 0 | 0.000015522 |
| Signed work on X, independent current on Y | 1.000000755 | 0 | 0.000019633 |

The ideal direct value is one. Ada and Bea had all twelve work words by their own credits 25,405 and 51,546, and all four independent population words by 10,621 and 22,170. The four standards, coherent chamber generator, masks and measurement calibration were supplied. No travelling phase was admitted to the chamber in these exposures. [Direct standards, controls and error bounds](../../../../phase_pairs/chamber/loading/step/README.md)

### What result would establish transfer?

Prepare those four states on the same two travelling modes and blind the receiver to the setting. This requires independent evidence of the single-excitation preparations, their nonorthogonal overlaps and a common phase reference. Keep every enrollment, giving misses zero output. Read the accepted two-mode population $\eta_s$ as well as the unnormalized quadratures. Write $\bar\eta=\sum_s\eta_s/4$. A receiver that measures the offered qubit and prepares any new state from that classical result obeys

$$
|K|\le\bar\eta/2.
$$

To see this, write each measurement effect as $a(I+\mathbf b\cdot\boldsymbol\sigma)$. Given that result, let the prepared mode have accepted weight $p$ and normalized Bloch vector $\mathbf c$, with $|\mathbf b|,|\mathbf c|\le1$. The input vectors have zero mean. Their second moments in the two tested axes are both $1/2$, with zero cross moment. Therefore $\bar\eta=\sum ap$ and $K=\tfrac12\sum ap(c_x+ic_y)(b_x-ib_y)$. The triangle inequality gives the bound, including loss dependent on the measurement result. Measuring X and preparing its measured eigenstate attains equality. A common receipt driving the same prepared state gives zero. An ideal phase-preserving transfer with a fixed rotation gives $|K|=\bar\eta$ at any rotation angle.

Exceeding the bound, with sampling and calibration errors propagated, would rule out every such measure-and-prepare account under the tested qubit preparation and detector assumptions. Keep the trial setting out of the ticket, timing, actuator and all other inputs to the receiver. Even four classical settings copied to four receiver presets could otherwise give one. A result below the bound leaves coherent transfers compatible with the readings.

A held delay adds a separate frequency test. If the transported modes accumulate a stationary relative phase, two calibrated delays on one clock predict a change in $\arg K$ of $2\pi(f_2-f_1)\Delta t$ modulo a turn. Additional delays or an independent band bound must resolve aliases. This would measure a frequency **difference**. Identifying an absolute incident optical band for the [energy comparison](../colour_batches/README.md) also needs a frequency reference. Neither the raw receipt nor the chamber's radial bin indices supply one.

Run `python3 -IBS read.py` to reanalyse the two existing experiments. [Reader](read.py)
