# Why the two returning units give opposite thirds

**Two measured properties fix the relative signs and gains of this detector.** Its entire signed reading follows the single extra unit on each of two returns. Paying all six exterior catchers equally gives zero signed response while saving six units of work. With these premises, observers using the calibrated eighteen-task meter must assign equal and opposite readings to the two returns. Their magnitude is exactly one third of a full signed saving at a diverted catcher. Which arm is called positive is conventional. [Priced returns and diversion](README.md) · [Six-deposit control](common/README.md) · [Finite replay](wiring.py)

**The instrument.** Each of eighteen distinct terminal tasks receives one fixed sign throughout the experiment. Each catcher has three tasks with equal weight. Direct deposits save one grant on each aimed copy, so its mean signed gain can be −1, −⅓, +⅓ or +1. To calibrate an interior source, average these gains over the exits of the 320 enrolled chamber openings. The archived bilateral tickets give a balanced count on the three doors of each ring station and hence the relation between the six interior gains and the six exterior gains. The local inventory uses the calibrated gain for one additional holding and an offset for the ready door, measured against the matched blank. [Task prices, enrolment and inventory](../README.md)

**The implication.** Write the interior gains in cyclic order. On the first return, the sole extra holding goes from 0 to 1 to 2, back to 1 and into catcher 1. The second return goes from 3 to 4 to 5, back to 4 and into catcher 4. At the first arrival at each new site its ready door has not turned. Its entire increment is therefore its holding gain. If the whole signed reading follows both returns, the gains on ring sites 0, 1 and 2 must have one value A, and those on 3, 4 and 5 one value B. The middle catchers have gains A and B as well.

For each ring site the earlier exit measurements give three times its gain as the sum of its two ring neighbours' gains and its exterior catcher's gain. Consequently the exterior gains in order are

\[
(2A-B,\ A,\ 2A-B,\ 2B-A,\ B,\ 2B-A).
\]

The equal six-deposit response is the sum of these gains, or 3(A+B). Its measured zero forces B = −A even for a real linear meter with arbitrary terminal gains on the same calibration. The exterior pattern then has gains 3A and A on the first arm, −3A and −A on the second. In the binary task instrument A belongs to {−1, −⅓, +⅓, +1}, and its neighbouring catcher must be able to read 3A on the same scale. Only A = ±⅓ works. Turning the tip toward that catcher therefore delivers three times the incoming signed reading and leaves minus twice that reading at the tip. Both diversions give those values on the paid panels.

**Which assumptions do the work?** All 262,144 ways of assigning signs to the eighteen tasks were checked using the 1,920 earlier exits and the two measured return routes. Exactly 1,478 keep the whole reading with the traveller on both. Of these, 1,460 give identical gains everywhere and fail the six-deposit null. The other 18 give the stated opposite gains, nine choices of individual task labels for either orientation. Any excluded set of exterior gains that fails whole transport has a difference of at least 7/60 of a task unit between the calibrated gains of some adjacent pair on the measured paths. The test applies to each handoff through capture, including both ends of the return.

Simply labelling the two halves according to location would also give opposite signs on the returns and cancel on six deposits. Assigning the same thirds to the three exterior catchers on each side tests that rival directly. The actual source means are (2,3,2,−2,−3,−2)/15 instead of constant thirds on each half. This is why the independently enrolled exit calibration matters. The experiment fixes two relative responses of this apparatus. Its relation to the generator of electromagnetism, to spin and to rest mass requires independent measurements on the same releases.

Run `python3 -IBS wiring.py` to repeat the classification from the archive.
