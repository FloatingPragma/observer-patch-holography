# What reaches a receiver in a single paid signal?

**At its first receipt, station 27 can tell which of three clock readings Ada made upstream.** The same 12→27 ticket arrives at the same local credit and carries the same compact byte in all three preparations. The actual clock report suffices in one reading. This excludes identifying everything the signal carries with the polarization alone of one photon in a fixed mode.

On a separate preparation, stations 4 and 13 both read which way a released unit first circulated around a six-station face, even when their received contacts, clocks and source masks agree. The shared first-pair page retains the sign through a common outlet. [A carried direction and its co-located marker control](../direction/README.md)

## One freely released unit

Use the unchanged v0.1 service on the bounded Level 202 patch. Every working station starts with one resident. Station 8 has one extra. The preparation sets some initial ready doors and the choice of two clock reporters. Nothing is added after release. Between launch and detection a debit uses the only available surplus, and each working recipient records the matching issue. This identifies the causal chain even if an incoming unit stays in the station and one locally held unit pays onward.

| Matched reading | Direct receiver 5 | Indirect receiver 27 |
| --- | --- | --- |
| Transfers from the launch at 8 | 15 on each arm | 17 on each arm |
| Last transfer | 0→5, side 1, ordinal 1 | 12→27, side 0, ordinal 1 |
| Receiver entry, credit, compact byte | 1, 1, 3 | 1, 1, 3 |
| Delivered mark of Ada's receipt clock | 1, 2, 3 | 1, 2, 3 |
| Best equal-prior identification with the clock report covered | 3/3 | 1/3 |

On each of the three indirect arms the unit traverses 0→5→12→27 at the end. The upstream route causes Ada to receive exactly once, twice or three times before her first payment to 5. The native maximum of delivered clock marks conveys her latest receipt count to 27. No other word has reached 27 since opening. Covering just that mark makes its entire local record through that receipt identical across arms. Repeating one physical preparation under all three labels gives the same mark 1 each time. The results repeat on seed 1501 with the same selected sides and fresh unprescribed hands. The two seeds verify the local inference on matched inputs. They are not a survey of ordinary openings. All five standard source labels remain at their ordinary homes.

**A failed control at 5 motivated the indirect instrument.** Blinding just the timestamp at 5 was predicted to erase the distinction. Its direct frame also delivers Ada’s first gateway, respectively 1, 0 and 7. Reading that field alone identifies the same three preparations. The compact word alone is identical. Station 27 receives via ordinary 12, so its native frame has no first-gateway report from Ada. [First protocol and amendment](PLAN.md) · [Native frames and every matched transfer](readings.json)

## The measured premise and its implication

Let three preparations be equally enrolled. Suppose the only information about the choice reaching the receiver is a two-dimensional polarization system. This assumes a fixed other optical mode, a receiver initially independent of the choice, a common measurement, and no preshared entanglement used as an additional resource. Denote the three possible density operators by ρᵢ. Merge all receiver outcomes used to guess i into the positive measurement effect Eᵢ. The sum of the effects is at most the identity, including the possibility of an inconclusive outcome. Since each ρᵢ ≤ I,

    average correct probability = (1/3) Σ Tr(Eᵢρᵢ)
                                ≤ (1/3) Σ Tr(Eᵢ)
                                ≤ 2/3.

The native observer obtains 1 under equal enrollment. This is an exact comparison of three deterministic preparations. The same argument in dimension d gives d/3, so perfectly encoding the whole delivered reading requires at least three distinguishable states in an unassisted quantum description of the message. A three-valued classical clock report accounts for it. The measured clocks run in local receipts. Equal path counts supply neither physical distance nor duration. Source tags, the native clock-copy rule, funding and chosen initial hands are parts of this instrument.

**Scope of the photon comparison.** The witness tests the capacity of the whole registered signal. A photon can encode other information in time, frequency or spatial modes. An independent polarization measurement would require a calibrated transverse preparation and a rotated receiver. A species identification also needs an energy, momentum and propagation comparison on the same excitation. A laboratory demonstration using both polarization and spatial modes illustrates why a general single-photon interpretation survives this dimension test. [Photonic modes in a laboratory experiment](https://www.nature.com/articles/s41467-017-00580-x) · [OPH photon criterion](../../../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1440)

Run `python3 -B check.py` to reconstruct the shortest matching routes within the registered search and reacquire both native exposures and controls. The ordinary Python and NumPy dependencies and a C compiler are required. Run `python3 -I -S -B score.py` to check every ticket, the source clocks and the three readouts from the saved records using only the standard library.
