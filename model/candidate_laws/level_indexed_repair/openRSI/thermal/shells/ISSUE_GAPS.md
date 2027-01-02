# Opposite changes between two marked issues

**2a and 2b · [The passive listener trials](LISTENER.md).** On blank and 4650, let each of 4224 and 4228 watch its first **outgoing** payment carrying bit 8, then its first outgoing payment carrying bit 16. Use the same run and initial purchase as the listener trials. Begin just after the first issue. End just after the second. This comparison uses no pilot calibration. It changes the endpoints. In particular the last issue on blank at 4228 is at posting **48**, before the issue at 53 following the selected intake from 4437.

[Check on the archived books](issue_gaps.py) · [Alternative using the original endpoints](PHASE_GUARD.md)

| Observer | Blank | One extra at 4650 |
|---|---|---|
| 4224 | 26 to 41 | 23 to 41 |
| 4228 | 24 to 48 | 29 to 41 |

These are one-based posting ordinals after launch. The [raw words](listener.json.bz2) give the same cuts at each budget and priority. Delete only the second marker bit from the comparison alphabet, retaining every posting, direction, contact and all other bits. On the companion copies with that marker silenced, the resulting **complete** words agree with the measured words on those copies. Locate the cuts on the marked trial.

* At 4224 the 15 postings on blank are exactly the suffix of the 18 with 4650.
* At 4228 the 12 postings with 4650 are a proper ordered subsequence of the 24 on blank.

Any real reading of these intervals strictly increasing under insertion of a posting therefore changes in opposite directions. A concrete class starts the same register at each first issue and updates $t$ to $F_b(t)$ on each subsequent symbol $b$. The maps may differ between observers and need not commute. If each is strictly increasing and $F_b(t)>t$, inserting a symbol strictly raises the register at that step and every common continuation preserves the inequality. A strictly increasing function of the final register works too. Thus neither constant posting prices nor a linear calendar is needed. Ordinary posting count is one such measured reading.

A change only of a common scalar spacing through fixed nondecreasing responses to that spacing cannot predict both interval readings in this class. The requirement concerns an interval read from a common local reset. It does not apply to subtraction of two dates on an arbitrarily phase-shifted nonlinear clock. Routing, feedback and the reaction of the listeners are included in the measurement. These postings establish no propagation duration.

**Control.** The erased bit matters to the general statement. If clock updates can see the second marker, charge 14 for raw byte 194 and one for every other posting. This means an issue through door index 2 with the two markers present costs more. At 4228 the blank interval has none and the 4650 interval has one. Its counts become 24 and 25. At 4224 both intervals remain unchanged. The two orders now agree. This control uses the same endpoints and books. Erasure specifies which bits the reader can use.

The test was chosen after inspection. Run **python3 -IBS issue_gaps.py** beside [listener.py](listener.py).
