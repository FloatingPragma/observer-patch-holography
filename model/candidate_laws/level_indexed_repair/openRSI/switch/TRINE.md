# How much information do two entries and a final reading need?

**2a and 2b · Two bounded Level 202 placements.** N (33358336) keeps the first two entries after a registered cut. W (32670721), P (33363969) and Z (33358343) keep the next pair of signed currents. How small an input could reproduce their joint report? For the independent drive a quantum model needs only **15 dimensions**. A classical model needs **18 distinguishable states**. The paired drive needs 18 in either model. Keeping one more bit of N's record removes the difference on both drives.

| Report required from one command | Independent, classical | Independent, quantum | Paired, classical | Paired, quantum |
|---|---:|---:|---:|---:|
| First two entries and final address | 18 | 15 | 18 | 18 |
| Also the next tail bit | 18 | 18 | 18 | 18 |

## The comparison

Use the [18 inputs and two drives](MEMORY.md) from the [same tours](FORECAST.md). Each input consists of the current address $x=(A,B)$ and a bit that N can recover before the cut. A short tail has one issue outstanding from the current command after that cut. A long tail has more than one. The clock is N's own count of receipts, starting from commissioning. Cuts are fourteen receipts apart. The two **entries** can both be issues.

Take the second interval in each two-command window. Call the two entries $w$ and the next address $y$. W, P and Z find $y$ from [their own words](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/circulation/README.md). Match by window number. The extra bit in the second test says whether the tail at the next cut is long. N can infer it from its local book through that cut. These are retrospective comparisons on the funded commands.

Fix one drive. The task is to reproduce the exact conditional distribution of the specified report for each of the 18 inputs. All information about the input must reach the detector through the proposed encoding. A separate copy of the preparation label, or a shared random variable correlating the encoder and the detector outside the encoding, would change the problem. The detector can use its own randomness. Ask for a single joint report. Reproducing a longer history or answering extra questions imposes further conditions.

A classical model assigns each input a probability distribution over $d$ alternatives with one fixed response law per alternative. A quantum model assigns any density matrix $\rho_i$ in dimension $d$ to input $i$, with fixed positive effects $F_o$ summing to identity. It gives outcome $o$ probability $\mathrm{tr}(\rho_i F_o)$. This includes a fixed sequence of measurements with later actions depending on earlier results. Classical encodings are a special case with diagonal matrices. Both models can always use 18 dimensions by giving each input a separate coordinate and reading the table there.

## What forces the dimensions

For each of the nine short inputs there is a report $(w,y)$ seen only on that input. By [positivity](PATHS.md#all-nine-inputs) its effect kills the supports of all the other preparations. Select a vector in each short support on which its exclusive effect is nonzero. These nine vectors are independent even modulo the span of all long supports. Applying each exclusive effect to a proposed dependence gives zero for its own coefficient.

For a long input both entries of $w$ are fixed. They give three groups, with addresses listed in order of increasing $A$.

| Two outgoing slots at N | Address with $A=0$ | $A=1$ | $A=2$ |
|---|---|---|---|
| 01 | (0,2) | (1,1) | (2,2) |
| 12 | (0,1) | (1,0) | (2,1) |
| 20 | (0,0) | (1,2) | (2,0) |

The three spans are mutually orthogonal. For a fixed word the sum of its effects is identity on its own group and zero on the other two. Thus their dimensions add. Each group's three inputs give the following probabilities on the three terminal addresses of its row, in the same order.
$$
 P_{\rm independent}=\frac1{16}
 \begin{pmatrix}4&1&1\\1&4&1\\1&1&4\end{pmatrix},
 \qquad
 P_{\rm paired}=\frac1{48}
 \begin{pmatrix}16&4&1\\4&16&4\\1&4&16\end{pmatrix}.
$$
Rows index inputs. The six omitted terminal addresses also occur. The [exact check](trine.py) obtains the matrices from the [command table](memory.py) and verifies the complete laws using the two [donor distributions](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/half_step/README.md).

Both matrices have rank three by strict diagonal dominance. A classical model using $m$ coordinates in a group factors that matrix through $m$ columns, so it needs at least three. Together with the nine short inputs this gives 18.

## A test that also covers mixed quantum inputs

Within a group project the effects onto its span. Keep only the three terminal addresses in the table. Call their effects $F_j$ and put $G=\sum_j F_j$. On runs passing this selection, the normalized preparations and measurement on the support of $G$ can be written
$$
 \sigma_i=\frac{\sqrt G\,\rho_i\sqrt G}{\mathrm{tr}(\rho_i G)},
 \qquad M_j=G^{-1/2}F_jG^{-1/2}.
$$
Take the inverse on the support. Every row has positive acceptance and $\sum M_j=I$ there. Guess the input by the accepted terminal index. The sum of the three conditional success probabilities satisfies
$$
 \sum_i\mathrm{tr}(\sigma_i M_i)\le\sum_i\mathrm{tr}(M_i)
 =\mathrm{rank}(G).
$$
This follows from $\sigma_i\le I$ and does not assume pure preparations or equal acceptance.

On the paired drive the sum is $16/21+16/24+16/21=46/21>2$. Each group needs at least three dimensions. This group test alone tolerates a total variation error below $2/69$ in each complete row. With error $\epsilon$ the correct mass falls by at most $\epsilon$ and the accepted wrong mass rises by at most $\epsilon$. Thus replace each numerator 16 by $16-48\epsilon$ in the lower bound. At $2/69$ the sum reaches two. The addition of dimensions across groups and the short-input test above still use exact zeros.

On the independent drive the sum is $3\cdot4/6=2$. Each group needs at least two dimensions. **Equality in two dimensions forces a trine on the accepted trials.** This means three pure states with squared overlap $1/4$ for every different pair. Indeed each nonzero $M_i$ must lie on the eigenvalue-one subspace of $\sigma_i$. This forces $\sigma_i$ to be pure and $M_i=(2/3)\sigma_i$. Each off-diagonal probability is $1/6$, so $\mathrm{tr}(\sigma_i\sigma_j)=1/4$ for $i\ne j$. This conclusion concerns the normalized, selected preparations.

## A two-dimensional realization including the other six addresses

Choose three coplanar unit vectors $n_0,n_1,n_2$ separated by 120 degrees. With Pauli matrices $\boldsymbol\sigma$, prepare $(I+n_i\cdot\boldsymbol\sigma)/2$ on the input with $A=i$. Always output the group's fixed word. For each terminal $y$ with first coordinate $j$, set $l=1/16$. Set $h=4/16$ if $y$ is the group's own address with $A=j$ and $h=3/16$ otherwise. Use the effect
$$
 F_y=\frac{h+2l}{3}I+\frac{2(h-l)}3 n_j\cdot\boldsymbol\sigma .
$$
Its smaller eigenvalue is $(4l-h)/3\ge0$. For each $j$ one value of $h$ is high and two are low. The scalar parts sum to one and the vector parts cancel since the three directions sum to zero. The probabilities are $h$ on input $j$ and $l$ on each other input because $n_i\cdot n_j=-1/2$ when $i\ne j$. This gives all nine probabilities per input. Use separate two-dimensional spaces for the three groups and a separate coordinate for each short input. The total is $3\cdot2+9=15$.

### What is still free before selection?

Even in dimension two the original inputs need not be a trine. In the selected coordinates let $Z$ be the Pauli matrix normal to the trine plane and put $H=(8/3)I+\gamma Z$ with $|\gamma|\le1$. Keep the three selected effects $M_i=(2/3)\sigma_i$. Give each other terminal with first coordinate $j$ the operator
$$
 B_j=\tfrac5{18}I+\tfrac29 n_j\cdot\boldsymbol\sigma+\tfrac{\gamma}{6}Z.
$$
Its smaller eigenvalue is nonnegative and the nine operators together sum to $H$. Sandwich each operator by $H^{-1/2}$ to obtain a measurement. Prepare $(3/8)H^{1/2}\sigma_i H^{1/2}$, which has trace one. The factors cancel in every probability. The squared overlaps of these original inputs are $(1+3(3\gamma/8)^2)/4$, varying from $1/4$ to $91/256$. Thus the data fix a geometry **after** selection while leaving a continuous ambiguity before it.

## A bit the smaller model loses

Require the joint report $(w,y,b_{\rm next})$. On each drive, fifteen inputs have exclusive reports. Remove the nine short inputs using their original exclusive reports. Every long input has a report exclusive among the long inputs. For the three long inputs with word 01, examples in row order are $((0,0),1)$, $((1,0),1)$ and $((2,0),0)$ for the address and bit. The same independence argument gives 18 dimensions. This explains why the reduction on one reading cannot be used as a memory bound for the whole observer history.

Run **python3 -IBS trine.py** for the exact counts and dimension checks and **python3 -IBS memory.py** for the comparison with both placements. The command funding and weights are supplied. These dimensions concern descriptions of the specified reports. The experiment alone establishes no preparation of coherent qubits by the repair law.
