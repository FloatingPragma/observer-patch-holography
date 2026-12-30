# How much can observer 1841 learn about a mass spread?

**Three mass coefficients have a measurable spread if the total guide recoil and exit proper velocities can be calibrated on these flights. Only lengths of vector differences are needed. The two existing witnesses at 1873 and 2025 pass a permutation test and fail a stronger test of that calibration.** In 80 targeted Level 202 exposures, five live payload labels rule out every fixed decoding of their first tickets into a nonzero, encoding-independent recoil spread in three dimensions. The same donors still reach the same inlets in each recoding.

## 2a · A length-only inertia measurement

Use the [four-flight controls](../README.md) at the same receiver 1841. Two identified donors exchange final entrances between joint and serial releases. The detector receives the same two payments in the selected joint and serial runs. Take two differences of these comparisons, the long-guide contrast $L$ and the short-guide contrast $S$. Each cancels all additive contributions that depend on a single station’s or neighbouring pair’s ordinary books. A reaction spanning separate forks can survive. An independent instrument must measure the **total** guide impulse on the incidents, including that surviving reaction and any reaction of the measuring device.

In one stationary frame, let $m_0,m_2,m_4$ be the donor coefficients and $u_0,u_2,u_4$ the three exit proper-velocity vectors. Assume that each donor keeps its coefficient, its incident momentum agrees between schedules, and the exit velocities transfer between the two mountings. Write $a=m_0-m_2$, $b=m_2-m_4$, $x=u_2-u_0$ and $y=u_4-u_2$. Following the individual funding histories to their exchanged entrances gives

$$L=ax-by,\qquad S=(a+b)x+ay.$$

Let $I^2=\lVert L\rVert^2+\lVert S\rVert^2+\lVert L-S\rVert^2$ and $U^2=\sum_{i<j}\lVert u_i-u_j\rVert^2$. Expanding one Cartesian component and summing gives the exact identity

$$2I^2= U^2\sum_{i<j}(m_i-m_j)^2.$$

The two sets of length readings can use independently oriented axes with calibrated units. The velocity differences are proper-velocity differences in the same physical frame. If $U>0$, three squared mass differences are determined **in sum**. Let $D$ be the largest minus the smallest mass. Then

$$I/U\;\le D\le (2/\sqrt3)I/U.$$

Both bounds are sharp. The lower one is attained when two masses coincide, the upper when the middle mass lies halfway between the others. Thus an upper limit on total recoil and a lower limit on velocity separation would bound the mass spread even with no measured angle between the two instruments. A zero contrast with separated velocities would force equal coefficients on the stated premises. The absolute mass and the labels of the extreme donors require additional observations. [Finite proof](Spread.lean)

## 2a and 2b · What the recoil witnesses actually read

On the short guide 2025 reads its first credit from 1960. On the long guide 1873 reads its first credit from 1896. Three independently labelled gates feed the six original donors. For all eight choices of one donor per gate, the two four-flight differences of first-credit readings are exactly $L=f(C)-f(A)$ and $S=f(B)-f(A)$ when the gate masks are $A,B,C$ and both witnesses apply the same readout $f$. The [independent ticket replay](read.py) matches sender and receiver on every transfer, tracks each donor to its inlet, and checks the unchanged unmarked books against the [original capture archive](../../../books.json.gz).

For a scalar or vector readout, define the squared spread of the witness readings as $I^2/2$. It is half the sum of the three squared distances between the decoded gate masks. This explains why interchanging labels can preserve the spread even when it reverses an individual signed contrast.

| Gate masks at inlets 0, 2, 4 | Read bit 1 on the first ticket | Read all five bits as equal-weight Cartesian components |
|---|---:|---:|
| Blank (0, 0, 0) | 0 | 0 |
| Original (1, 2, 4) | 1 | 3 |
| Rotated (2, 4, 1) | 1 | 3 |
| Nested (1, 3, 7), held | 0 | 2 |
| Separated (3, 12, 16), held | 1 | 5 |

All three gates in each held setting have distinct live marks. All 172 captures reproduce their original mechanical tickets. On the five-bit meter each differing bit contributes one to a squared pair distance. [Held forecast](PLAN.md) · [Capture books](books.json.gz)

**Could a better mapping of the marks to momentum save the witness?** Keep one physical donor per inlet and select every triple from the five nonzero labels 1, 2, 3, 5 and 7. The eight releases for each triple give the three pair distances of its decoded triangle in the spread formula. The equations for these ten triangle sums have a nonsingular ten-by-ten matrix on the ten squared pair distances, verified by exact elimination. If every recoding gives the same sum, all pair distances must have the same value. For five distinct equidistant points at separation $d>0$, the four displacement vectors from the first point have Gram matrix $d^2(I+\mathbf1\mathbf1^T)/2$, of rank four. A scalar or three-component momentum readout cannot realize it. Any fixed common mapping into physical three-space with encoding-independent spread on these flights gives **zero**. [Five-code test](PENTAD.md) · [80 capture records](pentad.json.gz)

This exclusion concerns the two specified first-ticket readers. An instrument coupled to mechanical recoil during passage could produce a different reading in the same comparisons. The observed inlet exchange, end work and tag-induced response still give neither the physical $I$ nor a measured positive $U$. No electron mass or lepton gap follows from assigning a scale to these marks.

Run `python3 -IBS read.py` for both new archives and the original controls. In the project environment, `python -IB acquire.py` regenerates all 252 new records. [Native acquisition](acquire.py)
