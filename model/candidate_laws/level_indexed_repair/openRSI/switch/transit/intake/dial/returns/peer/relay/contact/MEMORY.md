# What must 170 remember about a clock comparison?

**2a and 2b · observer 170, bounded Level 202, q97, seed 1477.** Predict whether the longest payment chain from the third to the eighth receipt from 135 will contain **24 or 26 payments**. Use 1 for 24 and 0 for 26. The [test of the reference law](README.md) provides the inputs and correct answers. The memory restrictions below are experiments one could pose on those records. No quantum memory was installed.

## Four fixed entries suffice and are necessary

Number signed entries at 170 from one after the local purchase boundary. Read four bits.

| Bit | Entry | Is it this operation? |
|---|---:|---|
| $u$ | 16 | Receipt from 135 |
| $v$ | 20 | Issue to 215 |
| $x$ | 29 | Receipt from 215 |
| $y$ | 31 | Receipt from 135 |

The forecast is $(u\land v)\lor(x\land y)$. The [earlier test](../pendulum/LOCAL.md) used $x,y$ alone. The [archived path check](paths.py) shows that $u\land v$ never occurs on the first 2,712 purchases. The [new controls](check.py) include cases where the first clause is needed.

Fix positions in the first 31 entries before learning the purchase. Allow the full signed partner at every selected position. No remote report, other input or purchase label is given. On opening A, each of the following pairs gives opposite answers. Their complete difference sets through 31 are disjoint.

| First purchase | Second purchase | Entries where the signed prefixes differ |
|---|---|---|
| 0-71 | 77 loaded | 15, 16, 17 |
| 0-12 | 77 loaded | 20, 21, 22, 23 |
| 50-71 | 44-50-71 | 25, 26, 27, 28, 29 |
| 0-71 | 44-50-71 | 31 |

Here “77 loaded” uses 0-14-29-31-44-46-50-71 plus one unit at 77. All other entries name ordinary grants. The [replay](memory.py) checks the signed differences and the payment lengths. A fixed selection must meet all four sets. The last pair even rules out deciding through entry 30 from the entire signed prefix. The four-position minimum does not address adaptive selection.

## One message before the last answer

After entry 30 the encoder knows only the three bits $u,v,x$. It keeps one message. At 31 the decoder gets that message and $y$. It must answer the requested column. The following six cases all occur.

| Earlier bits | If $y=0$ | If $y=1$ | Answers |
|---|---:|---:|---|
| 010 | 0 | 0 | 00 |
| 011 | 0 | 1 | 01 |
| 111 | 1 | 1 | 11 |

Other triples reduce to these rows by the forecast formula. The cases occur across preparations. This test does not require freely choosing a later receipt. It restricts what the encoder and decoder can see. In particular, equal earlier bits need not mean identical complete histories.

Three distinguishable messages suffice for certainty. They are necessary even in quantum theory. Any two rows give opposite answers to at least one question. A binary measurement giving those answers with certainty puts the two preparations on orthogonal supports. Thus all three supports are mutually orthogonal.

## The best smaller memory

Maximize the least success probability across the input cells. Only the message goes from encoder to decoder. Allow private randomness and arbitrary binary readout. The second column of results also allows common randomness independent of both inputs. Neither test allows prior entanglement, postselection or a second retained report.

| Message | Private randomness only | [Shared randomness](SHARED.md) |
|---|---:|---:|
| One classical bit | $2/3$ | $4/5$ |
| One qubit | $(1+1/\sqrt{2})/2$ | $0.8548883363\ldots$ |

**Classical bit with private randomness.** The pairs of probabilities of answering 1 lie on the segment between the decoder’s responses to the two possible messages. To guarantee success $s>1/2$, both coordinates increase from row 00 to row 11. Row 01 must lie between them since its first probability is below that of 11 and its second exceeds that of 00. The second minus the first is at most $1-s$ on the two outer rows, hence also on 01. But 01 requires at least $2s-1$, giving $s\le2/3$. Use $(0,1/3)$ and $(2/3,1)$ as decoder responses. The outer rows each send their corresponding bit. The middle row mixes them equally.

**Qubit with private randomness.** Represent answers 0 and 1 by signs $+1,-1$. Write the two binary observables in Bloch form $bI+r\cdot\sigma$ and $cI+s\cdot\sigma$. To guarantee correct bias $t=2\Pr(\mathrm{correct})-1$ on every cell, each sign must be achievable with at least this bias on each question. Thus $x=|b|$ and $z=|c|$ are at most $1-t$ and the vector norms are bounded by $1-x,1-z$.

The two outer rows have opposite signs on both questions. Subtract their summed expectations and use that two Bloch vectors differ by at most two in norm. This gives $\|r+s\|\ge 2t$. The middle row requires $\|r-s\|\ge2t-x-z$. For $t\ge1/\sqrt2$ this lower bound is positive. Squaring and applying the parallelogram identity gives

$$
0\ge 8t^2-4+4(1-t)(x+z)-(x-z)^2
\ge 8t^2-4+3(1-t)(x+z).
$$

Hence $t\le1/\sqrt2$. Use orthogonal unit axes $r,s$ and no offsets. For a row whose requested signs are $i,j$, prepare the Bloch vector $(ir+js)/\sqrt2$. This attains the bound in every cell.

Run `python3 -IBS memory.py` and `python3 -IBS shared.py`. The [shared-choice proof](SHARED.md) gives the exact last entry. A measured advantage would require an actual preparation, a controlled restriction on all retained information and the two readouts. The signed records establish the prediction task alone.
