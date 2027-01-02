# Six answers on P's local clock

**2a · Level-indexed repair v0.1, bounded Level 202 · PC-005056 and OW-03.** P records 010100 at six consecutive contacts with H. A time-independent three-level quantum device gives this exact sequence probability above 35.62 percent. Even a four-state autonomous classical device gives at most 32.768 percent. The same three-level device then favors the wrong next answer.

The comparison concerns the resources of proposed predictors. The actual payment process receives new information at each intake. The quantum instruments are supplied examples, chosen using the six-bit word. These histories alone do not distinguish quantum generation from a driven classical process.

## Which answers?

Use [the two placements, three preparations and six signed books](../four_states/RECORDS.md#what-p-measures). Count H receipts at P starting from one. Write a 1 if S also pays during that intake and a 0 otherwise. Each intake ends with the local run of three payments. Membership in the intake is sufficient. Keep the original phase difference between placements.

| P | H | S | First contact in a window | First six | Next two |
|---:|---:|---:|---|---|---|
| 662994 | 662999 | 662829 | $35+8j$ | 010100 | 10 |
| 1728332 | 1728345 | 1727676 | $36+8j$ | 010100 | 10 |

Take $0\le j<6$ and the free opening or the two-unit grant to F or Y at contact 16. [Replay](records.py) checks all 36 windows within the archived books. The placement-dependent start uses the [earlier phase calibration](../four_states/RECORDS.md). These are repeated windows of six deterministic trials. Do not read them as independent sampling or multiply probabilities across windows.

## A common test for the predictors

Start a device once at the first contact of a specified window. Ask for one bit per contact with no reset or external information through the eighth answer. The [classical bounds](README.md) apply to the first six since the word has deterministic complexity five. At two states the bound is attained on this word by always emitting 0 on odd uses and emitting 1 with probability $2/3$ on even uses, alternating states. With five states the entire six-bit target is possible with certainty.

For the quantum device start at the first coordinate vector. Apply the same isometry into two copies of the memory on each use. Read the copy label as the output and retain the corresponding memory. Write the two blocks as $K_0,K_1$. On word w multiply the indicated blocks in chronological order on a column vector. The squared norm of the result gives the joint probability, including all intermediate measurement probabilities.

For example the three-level certificate is
$$
\begin{pmatrix}K_0\\ K_1\end{pmatrix}=
\frac1{48139}
\begin{pmatrix}
-1879&12690&15732\\
39906&-11905&-14076\\
-24984&-20340&-30337\\
6468&-29694&5796\\
-6210&-14628&15870\\
-4092&-22476&25806
\end{pmatrix}.
$$

The [checker](records.py) gives all three matrices as integer arrays over a common denominator per device. It verifies $K_0^*K_0+K_1^*K_1=I$ and compares exact rational probabilities. A numerical search for real isometries using the first six answers suggested the matrices. The inequalities require no numerical optimum.

## Results and controls

All columns except the classical ceiling give probabilities for the indicated example, rounded to five decimal places.

| Memory size | Classical ceiling for 010100 | Quantum example | Dephased example | Probability of 1 next given 010100 | Probability of all eight |
|---:|---:|---:|---:|---:|---:|
| 2 | $4/27$ | 0.15342 | 0.11976 | 0.86272 | 0.13111 |
| 3 | $1/4$ | 0.35629 | 0.07313 | 0.21847 | 0.07563 |
| 4 | $1024/3125$ | 0.48026 | 0.09984 | 0.46190 | 0.19883 |

For the dephased control, measure the memory in its coordinate basis after each output and discard this extra answer. The effective transition and emission weights are squared entries of the original blocks. All three lose the advantage. Allowing the classical device to consult a fresh record of the payer removes the memory comparison as well.

The seventh answer is 1 in every window. Only the two-level example favors that answer. The six-bit advantage does not imply a better extrapolation or a physical phase recurrence at a calibrated energy. Both would need separate evidence.
