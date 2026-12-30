# Which polarization measurements can share one qubit?

**The six pooled preparations fix three half-efficient Pauli measurements in any common qubit description. Each pair can come from one joint qubit measurement. All three together cannot.** The eight individual source preparations give an additional test. Their three answers across separately repeated settings distinguish all eight exactly. A common quantum encoding that explains those fine records without any other preparation information needs dimension at least eight. Eight classical labels suffice. [Original experiment](README.md) · [Catcher books](books.json.gz) · [Exact reader](compatibility.py)

### What one catcher measures

At bounded Level 202 catcher 33360898 reports the mark count on credit 2 of the original single-grant flight. On complete Level 1 catcher 55 reports the same answers. Take AB, AC and AD as the positive settings for Z, X and Y, respectively. Each enrolled pole is the equal mixture of its four matching sources. The measured fractions of positive, negative and unresolved answers are (½, 0, ½) for the matched pole, (0, ½, ½) for its opposite and (¼, ¼, ½) for each of the four poles on other axes. The opposite physical mounting gives the same pooled probabilities after reversing the answer signs. Every individual answer was included. Both independent terminal references give the same tables. These are exact fractions of the finite registered cohort.

### The geometry a qubit would require

Suppose a common two-dimensional quantum system describes the six prepared ensembles and each fixed setting has one positive-operator-valued measurement (POVM). No initial alignment of the axes is needed. Each pole has zero probability for an outcome that occurs on its opposite. A full-rank qubit density matrix would give positive probability to every nonzero positive effect, so all six pole states are pure.

Let the three Bloch-vector differences between opposite preparations be the columns of a matrix. Taking the three positive effects' expectation contrasts on these columns gives a diagonal matrix with entries ½, from the observed tables. Hence both the three difference vectors and the three effects' Bloch vectors span three dimensions. Each pair of opposite poles has the same midpoint probabilities (¼, ¼, ¼) on the three positive effects, so their Bloch midpoints coincide. The common midpoint is perpendicular to each difference vector because both endpoints have unit length. It must be zero. The opposite preparations are therefore antipodal.

The positive effect at axis i vanishes on its negative pole. Its support can only be the opposite ray, where its measured value is ½. The quarter probability on each cross-axis pole then implies that the corresponding Bloch axes are perpendicular. Thus, up to the orientation of the Bloch frame, the effects are

$$ E_{i,+}=(I+\sigma_i)/4,\qquad E_{i,-}=(I-\sigma_i)/4,\qquad E_{i,?}=I/2. $$

This fixes the probabilities a qubit model assigns in its own frame. Physical handedness, helicity and the state after measurement require other observations.

### Why two settings can share a measurement

For any two axes, choose one with equal probability and measure it sharply, reporting unresolved on the other. Its joint POVM elements are the four rank-one conclusive effects above and zero for all other outcomes. Summing over either answer gives the measured probabilities for the other. This is an existence proof for the marginals. The flight used one physical setting per release.

In a prospective three-axis joint POVM, any effect conclusive for two axes would be bounded by a rank-one effect on each of two distinct rays. Their supports have zero intersection, hence that joint effect must vanish. All six one-axis conclusive effects would then need disjoint outcome slots. They already sum to 3I/2. No positive all-unresolved effect can normalize the sum to I. This reasoning also covers randomized readouts of one underlying measurement by further splitting its outcomes. Keeping “unresolved” distinct from either sign matters.

### What the fine preparations require

| Source | AB | AC | AD |
| --- | :---: | :---: | :---: |
| A | + | + | + |
| B | + | ? | ? |
| C | ? | + | ? |
| D | ? | ? | + |
| BCD | − | − | − |
| ACD | − | ? | ? |
| ABD | ? | − | ? |
| ABC | ? | ? | − |

Every column used its own real mounting after the identical launch prefix for that source. Each of the 28 source pairs has a setting that distinguishes it with certainty. Under a common quantum encoding of the exact fine responses, the two encoded states in such a pair must have orthogonal supports. The certain outcome's effect has eigenvalue one on the first state's support and zero on the second's. The eight mutually orthogonal nonempty supports require dimension at least eight. Encoding each mark in its own basis state and grouping the diagonal projectors by their observed answers attains eight, also for the opposite mountings. A three-bit classical register implements that construction. In particular A and BCD resolve all three separate questions on their respective repeats, while each remaining source resolves exactly one.

The bound concerns the preparation information accessible to the apparatus across the cut before commissioning, under a common setting operation independent of the source. It assumes the exact deterministic source responses for the registered flights. The experiment cannot assign all eight distinctions to the travelling grant alone. Source-dependent guide memory, inherited pages or a preparation-dependent controller expand the accessible system. Pooling hides those distinctions. Under the eight-label account each pooled pole mixes four orthogonal labels; under the qubit account it is a pure state. The shared pooled tables admit both descriptions. They establish neither a joint three-way measurement performed on one flight nor a physical helicity axis.

Run `python3 -IBS compatibility.py` in this directory for the two references on both levels.
