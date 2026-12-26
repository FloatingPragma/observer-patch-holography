# Can the same books identify a response to a changed source?

**Yes, on all 41 independent ring differences and four lags.** The 160 calibration books separated 83 launch coordinates from 41 source coordinates. A linear map learned without the wave equation predicted all 13,440 held totals. The response alone recovered the 120 connections between the 42 named rings, under a zero diagonal convention. The active source changes later angular answers.

This is a controlled extension of the [ring experiment](README.md) in Janus Interval. Janus remains the reference law and the final law is open. The measured response is retarded. Its shape agrees with the sine term of the field calculation. The active comparison requires an apparatus. Commuting records do not thereby acquire a quantum commutator.

[Plan](SOURCE_PLAN.md) · [Local switches and inference](source.py) · [Records](source.json) · [Checks](test_ring.py)

The [positivity test](ORDER.md) rules out using the compensated response as the commutator with one earlier source, even at arbitrarily small nonzero gain.

## 1 · Substrate

### One author and two contacts

Name one home and one of its three corners $f$. Across the two sides of that corner lie rings $g$ and $l$, in forward and backward cyclic order. For example, at home zero with slot zero these are the rings starting along contacts 3 and 8. Read the sign of the dot product of the author's first requests at two and three. The two adjacent homes can also read that sign at receipt four. It is fair given the first two launch columns under the ideal independent draws.

At four add twice this sign to the outgoing report from $f$ towards $g$ and subtract it towards $l$. Choose the controller locations and the withdrawal policy in advance. Both copies of each affected report are updated using the actual sign, with no second simulation. The total is unchanged. For opposite increments $a,-a$ and resulting reports $u,v$, the change in the sum of squares is $2a(u-v)-2a^2$. The [check](source.py) compares that number to the change over the entire chart and verifies both copies of every seam report.

Of 320 initial kicks, 238 increased this quantity and 82 left it unchanged. Of 240 later corrections, 204 decreased it and 36 increased it. There is no identification of these units with physical work. Allowing the two inputs changes the bound on integer magnitudes to $2\cdot45^k$ after $k$ exchanges. Relative to the original bound they add at most $2/3+1/27$. The digit widths stay the same through the last transmission. The extra pulse count remains 54,720 per settlement.

### Why withdraw a report?

The [split memory](MEMORY.md) affects the detector's response to a source too. To remove the extra echoes, split the original kick in the same way, absorbing each part on its first return to bin zero. On that comparison subtract the absorbed portion from the applied input. Only the half returning two comparisons later, at eight, fits before this settlement. The other arm applies just the initial kick.

Write $H(z)$ for the series of all returns, including the initial value one. Write $F(z)$ for the series of first returns. Each later visit has a unique first return followed by an unrestricted walk. Thus $H=1+FH$ and $(1-F)H=1$. The compensation is causal and unique among scalar linear filters applied to the source with leading coefficient one. This identity holds at every available coefficient even during startup. The [path enumeration](test_ring.py) checks the first forty coefficients by removing paths as soon as they return.

## 2a · Observer measurements and effective fields

### Learning a response without a reference run

The input row consists of outgoing and incoming launch totals, then the signed source difference $d=\pm(e_g-e_l)$. The two launch totals have the same grand sum. The source sums to zero. Drop the last entry in the second and third blocks. The outputs are the stored readings multiplied by their ring sizes at comparisons two through five. All participants at a ring must agree before one value enters the table.

Use each of the 80 authors first at slot zero and then at slot one. Exact rank 124 establishes uniqueness among linear maps of these inputs. The implementation uses least squares to propose coefficients in units of $1/(8\cdot15^4)$. Integer multiplication then checks the entire system. Rounding has no role in the certificate. No time evolution or sparsity constraint enters the fit. Inferring a separate effect requires linearity and this family of preparations. An affine law outside these preparations could still give the same finite table.

### What propagation predicts

Put $D=\operatorname{diag}(n_f)$, $A=D/6$ and $J$ equal to ring adjacency. For the unfiltered totals a kick first contributes $2d$ and then $4JD^{-1}d$. This follows by summing the outgoing reports. At later lags the same homogeneous recurrence applies because both kicks sum to zero at their origin. By the return identity the stored totals have exactly this impulse response in the withdrawal arm. Without withdrawal the third and fourth lags acquire half of the first and second respectively.

The inferred columns give differences from the last column. A zero diagonal at lag two fixes the missing constant in each row. This convention tests transmission between distinct neighbouring rings with no self contact. Every positive element of the resulting matrix gives a neighbour. Its column sums are four and its nonzero entries are equal within each column. The recovered undirected connections agree with the chart supplied to the apparatus. The inference knows the ring membership and the addresses of the two ends of each intervention. It does not infer a surface from unlabelled readings.

For lag $r=1,\ldots,4$ the recovered effect on totals is exactly the restriction to differences of

$$
G_r=2U_{r-1}(JD^{-1}),\qquad
U_{r-1}(\cos\theta)=\frac{\sin(r\theta)}{\sin\theta}.
$$

The [independent calculation](source.py) verifies the restriction and the symmetry of $G_rD$. Consequently $D^{-1}G_r$ is symmetric. Two oriented differences have the same cross response when source and detector are exchanged. This implication uses the inferred map on a spanning set. It does not require the same random background in two runs.

### What this gives for the field question

For $e^TAe=1$ and $D^{-1}Je=\cos\theta\,e$, the change in $e^TAy$ is

$$
\frac13\,\frac{\sin(r\theta)}{\sin\theta}\ e^Td .
$$

Together with the [long-history calculation](MEMORY.md) this gives a testable relation. In the chosen amplitude units the sine response per projected dipole would be $-4$ times the imaginary part of the quiet two-point function with the normalization from the split memory. The factor depends on the specified pulse and the readout gain. The real part still fails on these short books. The sine response is a difference between two operations, whereas the product of two readings in one book is real and independent of their order. An operational derivation of the ordered two-point function and its action scale remains open.

## 2b · Shared predictions

Keep all slot-two launches out of the fit. The 80 new withdrawal trials and 80 one-kick controls use different seeds. For each predict four columns of 42 stored totals. Compare the readings of the participants at each ring. For the control add the two predicted extra terms above. All totals agree on both arms. The difference made by withdrawal affects 860 totals per arm.

At reply ten use only the inferred totals, the known source convention and the [ordinary hand calibration](README.md). Each row contains 6,400 first answers. Entries count contradictions followed by the number of proposed offsets differing from the executed offset.

| Executed | Withdrawal | One kick | No source | Reversed |
| --- | ---: | ---: | ---: | ---: |
| Withdrawal | 0 / 0 | 10 / 92 | 23 / 251 | 39 / 520 |
| One kick | 6 / 110 | 0 / 0 | 19 / 157 | 32 / 294 |

Thus only 92 of 6,400 held offsets distinguish the two policies in the withdrawal arm. Of those, 82 replies remain compatible with both. Each exclusion uses exact support under the supplied directions and detector. Shared inputs preclude treating the counts as independent evidence of a universal mechanism.

The [replay](README.md#replay) includes the source tests. To print the receipt run the following command at the repository root.

~~~sh
python -B -m model.candidate_laws.janus_interval.ring.source
~~~
