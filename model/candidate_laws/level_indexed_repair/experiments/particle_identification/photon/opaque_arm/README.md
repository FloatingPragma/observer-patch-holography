# Can a surviving emission reveal an opaque arm?

An emission from 1940 reached output observer 167 or 1601 without paying the opaque shutter on the other arm. **Every paid word on that surviving trial was identical when the other shutter was transparent.** Both the output observer and the untouched shutter received independent closing payments. On this preparation, the two dark-output rates with opposite arms blocked add up exactly to the transparent rate. A balanced, phase-aligned optical interferometer gives **¼ + ¼ versus 0** on the same three questions. [Protocol](PLAN.md) · [Bilateral books](books.json.gz)

### 2a · The source, shutters and output

Use two sectors of the Level 202 aperture, enrolling each in both circulation senses. Every shot funds the same source, 1940, with one unit. It pays 2035. The supplied guide sends it through 2011 or 2019. Either shutter can start empty and stop its first incoming payment, or start with one resident and forward it. The unused switching unit is parked at a separate silent site. Both open routes join at 417→160. From one resident the arrival enables 160 to make a single payment to the output selected before launch. Both candidate output counters start empty. The two output directions are realized by physically turning 160’s next door. No science grant follows launch.

The science run settles. Separate payers then close the books of the two outputs and two shutters with one receipt each. Observer 167 reads a science payment from 160 before its close from 162, or only the close. Observer 1601 makes the same comparison before its close from 1606. At the shutters, 2014 closes 2011 and 2022 closes 2019. These positive clocks distinguish no contact from a stopped unit. Every surviving prefix through capture agrees word for word with its earlier 1940 flight under the same sector and sense. All eight source-off controls give four marker receipts and no science payments. [Original flights](../angular_aperture/README.md) · [Native acquisition](acquire.py)

### What the dark counts resolve

Call 167 bright and 1601 dark. The table gives unconditional rates per source launch. In the balanced output setting, an independent selector chooses each physical output direction equally often. The source population and choice of detector remain fixed across the shutter comparisons.

| Preparation | Both transparent, bright / dark / stopped | Either one opaque, bright / dark / stopped |
| --- | --- | --- |
| Native, 160 always faces bright | 1 / 0 / 0 | ½ / 0 / ½ |
| Native, balanced output setting | ½ / ½ / 0 | ¼ / ¼ / ½ |
| Native, 160 always faces dark | 0 / 1 / 0 | 0 / ½ / ½ |
| Balanced coherent interferometer, aligned bright | 1 / 0 / 0 | ¼ / ¼ / ½ |

For the optical comparison, a single excitation enters two equal coherent paths. With both open they recombine in the bright output. An ideal absorber in one arm stops half of the emissions. The surviving arm alone sends half of its flux to each output. This predicts a dark count on a quarter of the original trials with no absorption. It requires an independently calibrated coherent preparation, matched paths, relative phase and balanced recombination at fixed detection efficiency. The native sector selector prepares one route per trial. [Experimental interaction-free measurement and optical assumptions](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.74.4763)

For any common detector on these matched routed histories, let $D_A,D_B$ be its dark-output probabilities per original enrollment when only A or B is open. A stopped unit cannot pay an output. Every survivor and all later records available in this experiment are unchanged if the unvisited arm is opened. Partition the transparent trials by their actual route. This gives **$D_{AB}=D_A+D_B$**, even for route-dependent efficiencies, missed outputs and independent readout noise that does not report stopped or dark trials as surviving emissions. More generally, for a local opaque intervention alone and any matched common downstream rule, the probability of a dark report *without contact* is at most its transparent false-positive probability. A separate signal of the shutter setting or an inquiry reaching the shutter changes that premise.

The aligned optical target violates the sum rule by ½. If all three measured rates are within an absolute error $e$ of that target, $3e\ge½$. The bound **$e=1/6$** is attainable on all bright, dark and stopped rates together by choosing the physical dark output on an independent ⅙ of trials. Conversely, pointing 160 at bright for the transparent setting and dark when one shutter is opaque produces an apparent **½ dark excess without contact**. Matching that receiver to a transparent control gives a dark rate of one. This electronics-free control shows why the output mounting must be independent of the object. [Exact scoring](read.py)

**Which optical degree remains unresolved?** The balanced native row also fits a fully coherent optical input $(|A\rangle+i|B\rangle)/\sqrt2$ on a balanced combiner, as well as a dephased mixture. Their relative interference is invisible in this one basis. A calibrated additional quarter-turn on one arm would make this coherent input fully bright or fully dark while the mixture would stay balanced. A change in the physically selected terminal door is already accounted for by the false-positive control. No independent quarter-wave action on the counted 1940 excitation has been measured. These results separate a conditional optical field prediction from stored detector direction; they do not determine electromagnetic or photon identity.

For a fixed, lossless, balanced two-arm source and analyzer, use the measured excess $I=D_{AB}-D_A-D_B$. At two independently calibrated relative phases a quarter-turn apart, the two excesses are projections of the same coherence in orthogonal directions. The fringe visibility is $2\sqrt{I_0^2+I_{\pi/2}^2}$. This comparison would resolve the unknown launch phase using output counts. It still requires verifying the phase step and the isolated-arm gains on the same excitation.

Run `python3 -IBS read.py` for the standard-library replay. With the law’s dependencies `python3 -IB acquire.py` reproduces 32 funded cases and eight blanks on physical collars of radii 15 and 16. All source and detector settings, absorptions and misses are retained.

A separate six-station chamber tests a physically enrolled four-step change before emission and compares the predicted fourth count to a held measurement. [Calibrated chamber and source control](../../joint/exit_charge/cyclic/quarter/README.md)

On an already emitted unit, a paid gate on one arm let three counters read all three settings. [Post-emission gate, direct-loading control and phase bound](../in_flight_phase/README.md)
