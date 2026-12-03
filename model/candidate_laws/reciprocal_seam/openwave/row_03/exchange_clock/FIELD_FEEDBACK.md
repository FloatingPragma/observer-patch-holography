# Can the seam field set a phase rate on the tagged lepton?

We compared the Level 202 lower weak stock received at **1431127787, port 1**, on footprint **4293383343**. The existing custody replay delivers this stock to observer **1431127699**, port 0. Its booked matter aperture is port 0–1. The electric comparison also uses the native face 0–1–5. The balancing charge at port 5 is the same in the three charged trials. Adding circulation changes the signed link readings and leaves all enclosed charges fixed. [Candidate provenance](LEPTON_CANDIDATE.md) · [Clock clicks, terminal signs and electric readings](field-feedback-readout.json) · [Replay](field_feedback.py)

## Time one crossing two ways

On matched copies of the stock, the two alternatives cross at the start or after a wait, with a compensating wait on the other side. Both finish with the same stock, same link receipt and same elapsed observer time when the field is held during the wait. The existing booked swap shifts the raw outward flux by $+e$ on both arms. The completed quiet return preserves the flux and the local stock labels.

The finite worldline theorem gives an action difference $qhE$ for delaying a crossing one slot while holding the prescribed field fixed. The time difference along the comparison paths is zero. The experimental arm supplies the corresponding phase factor $\exp(i\Delta S/\hbar)$. With the stated orientation, the field in that theorem is the negative of the native outward reading $F$, so a lower charge $q=-1$ has predicted phase slope $F$ in the declared units with $\hbar=1$. The adopted rule supplies the field receipts and has no such phase term. [Finite action theorem](../../../../../../Lean/Geometry/TimelikeClassForceLaw.lean#L613) · [Orientation and field calibration](../../row_21/README.md#the-field-action-on-the-same-fixed-law) · [Electric seam operations](../../../electric.py)

Measure both quadratures relative to the early arm at 17 appointments. The receiving apparatus uses two independent modes of the observer's local clock. The decoder reads elapsed time from the clock counts and checks the phase between endpoints against the 15 interior comparisons. Each quadrature uses 1,048,576 simulated replicas. No fitted phase rate sets the field or clock calibration.

| Prepared outward flux on seam 0–1 | Adopted-rule phase rate | Action-phase control |
| --- | ---: | ---: |
| $-e$ | +0.00026 | −0.99934 |
| $0$ | +0.00030 | −0.00033 |
| $+e$ | +0.00039 | +0.99972 |
| $+e$, neutral stock | −0.00005 | −0.00005 |

All rates use the observer's clock in the declared exchange-time units. The results distinguish a signed slope from an offset. Reversing the flux reverses the slope when the supplied reciprocal phase operates. The neutral and zero-flux controls keep the phase flat.

## Test the electric energy of the stock's own field

In a second controlled aperture we include the electric energy $U=\tfrac12\sum_e E_e^2$ in the generator. This uses the common electric-energy scale declared for the replay. The three held link readings give separate energies before and after transferring the stock. Since crossing changes the active link from $F$ to $F+1$ in units of $e$, the energy difference is $F+1/2$. The existing one-unit exchange mixes the two positions. The resulting gap is $\sqrt{1+(F+1/2)^2}$. Terminal phase measurements give **1.1188**, **1.1180**, and **1.8026** at $F=-1,0,+1$, respectively. A separate launch from a sharp position reproduces the predicted click distributions without selecting either energy mode.

The zero-applied-circulation prepared field still gives a gap shift in this held comparison. The actual curl-free fields supported by the charge at port 0 or port 1 tell a different story. The observers read oriented electric triples $(-1,-1,2)/3$ and $(1,-2,1)/3$ respectively. Both have field energy **1/3**. Any other field with the same charges adds a common circulation to all three links and increases the energy by three times half the squared circulation. The two equilibrium self-energy readings therefore give an exact zero difference on this symmetric face. The frozen-aperture shift depends on how the field is held during relocation.

## Let the field keep its own records

With the adopted reversible face step running at $h=1/3$, an early or late crossing still ends with the same lower stock at the peer and the same enclosed charges. The final signed electric readings differ by **128/81 in units of $e/3$** on each of the three oriented seams after four steps. The neutral control gives zero. This difference follows from propagating the same native current kick for four steps or one step. It is a divergence-free circulation, so the enclosed charge read cannot distinguish the arms. The link read can.

The held comparisons establish that a reciprocal field term can produce a measurable phase slope and shift an exchange gap. The symmetric equilibrium comparison establishes equal self-energy at the two tested locations. The freely evolving comparison identifies the missing observer operation: to detect interference of the two histories, the receiver must coherently match or recombine their different field records as well as the matter records. These results leave characteristic rest frequency open. [Row 3 filing audit](../CLAUSE_AUDIT.md)

## Replay

From the RER root with the sibling LDC checkout:

```sh
OPENBLAS_NUM_THREADS=1 python -B -m model.candidate_laws.reciprocal_seam.openwave.row_03.exchange_clock.field_feedback
```

Add `--material /path/to/l202 --cache /path/to/catalogue-cache` to reauthenticate the original lower receipt.
