# Which exit records a vacancy in contact with the neutral source?

Two exit observers measure the absence of a stock after recombining two coherent routes. A third observer at the side contact records the local stock on the same trial. Switching Bernhard's neutral star on changes the first exit probability from 0.60825 to 0.71651 at a side exposure of $\pi/6$. The escape probability is 0.03349 in both preparations. The two measured exit contrasts give a source-induced fringe rotation of $\pi/12$ and a reduction in normalized coherence from 1 to $\cos(\pi/12)$. A completed charge tour adds 27 units of stored electric energy at fixed stocks and preserves every exit and side-stock probability. [Joint Born probabilities](matter.json) · [Executable](matter.py)

## Preparation and instrument

The source owns the four ports of the neutral star on the rank-49 three-face archive. The ordinary preparation supplies neutral upper singles. In the loaded preparation a weak lower stock occupies the hub, the three leaves carry distinct colours, and their electric fluxes balance the four local charges. A third preparation carries the hub stock to the ring, completes one circuit and retraces the approach before emission. It restores all stocks and adds 27 to the electric storage. A fourth preparation moves the weak lower stock from the hub to uncontacted leaf 1557806171 by one full exchange. Its electric storage changes from 3/2 to 11/2. Every joint exit and side-stock probability agrees with the original star. The material around the source is prepared for this experiment. [Source charge and energy](../../row_26/neutral_field_source/README.md)

Prepare one vacancy at 1557806151. A balanced dwell shares it with owner 1557806150. Full exchanges carry the two alternatives to opposite sides of the ring. Owner 1557806148 books a side exposure with source leaf 1557806192 before the exit observers 1557806856 and 1557806859 recombine the two alternatives. The sender can prepare a relative phase of zero or $\pi/2$ on the second alternative. Comparing the resulting exit counts on fresh copies resolves both quadratures.

The full current-carrying exchange $W$ swaps the stocks and changes the oriented electric record by the local charge increment. Its square is the identity. The commissioned dwell uses $H=8(n_i-n_j)^2+(I-W)/2$. The contrast commutes with the exchange. Its $\pi$ dwell reproduces the released full swap on all admitted stocks. The charged fractional dwells, phase setting, routing and timing specify the apparatus. The release's signed single-stock port pulses act on a different generator. These acquisitions use the archived wiring and exact Born probabilities of the commissioned circuit. [Electric swap](../../../electric.py) · [Contrast and parity](../../../../../experiments/joined_seam/replay.py) · [Exchange clock](../../row_03/exchange_clock/README.md) · [Material repair specification](../../../SPEC.md)

## Reading both quadratures

Write $h=(1+e^{-i\theta})/2$. On the contacted rail the amplitude to retain the vacancy on the ring is $a=e^{-8i\theta}h$. On the other rail both side stocks are present. Their unexchanged joint record has overlap $s=1$ for two identical neutral stocks and $s=h$ for a neutral stock and a distinct colour. The latter full exchange leaves readable stock and flux records. The two exits, after a preparation with phase $i^q$, have probabilities

$$
P_{\mp}=\frac{1+|a|^2\mp2\operatorname{Re}(a\,\overline{s i^q})}{4},
\qquad P_{\rm escape}=\frac{1-|a|^2}{2}.
$$

With $D_q=P_+-P_-$, the two real differences give $D_0+iD_1=a\bar s$. The ratio of this complex contrast with the star present to its ordinary value is $\bar h$. The phase thus rotates by $\theta/2$ for $|\theta|<\pi$ and reverses with the side exposure. After allowing for the measured arm loss, $(D_0^2+D_1^2)/(1-2P_{\rm escape})$ equals 1 for the ordinary preparation and $|h|^2$ for the star. A pure phase change at the same arm populations would preserve this quantity.

The side observer can identify what reduced the contrast. In the star preparation both exit records together retain the original colour with probability $|h|^2$. Within this subensemble the two quadratures recover unit fringe visibility. The side observer reads a neutral upper stock with probability $(1-|h|^2)/2$. These trials divide equally between exits at either quadrature. The remaining probability $(1-|h|^2)/2$ is the vacancy at the side observer. The unconditional probabilities above include every outcome. Applying the inverse side exposure before reunion restores the bright port with probability one on both sources at zero launch phase.

A common sharp shift of the initial flux translates every joint history by the same link offsets. Each booked swap adds a stock-dependent current, and each contrast phase depends on stocks. Translation therefore commutes with every dwell and stock reader in this circuit. For the physical 27-unit tour the receipt checks the openings and all measured outcomes explicitly. A second implementation builds and exponentiates the joint Hamiltonian from the occupancy and oriented charge changes and checks each exit and side-stock combination, including complete exchange and reversal. [Independent matrix checks](test_matter.py)

The fringe shift identifies coherent contact with a distinguishable source stock. The finite calculation supplies neither a surveyed change of direction nor the elapsed proper time of a freely propagating signal. The contact exposure is an independent setting an observer can reverse.
