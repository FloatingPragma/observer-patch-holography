# Which reference can an observer use to predict area?

On opening 1525, observer 0 can learn how many exterior completions are possible for its interior record under the original sixteen settings. In a [paid survey](counter/README.md), 5 and 18 counted their own earlier receipts. Observer 0 read the two counts between two receipts from 3 on its own clock. They distinguish all three widths on every trial. On copies where a relay was held, two different widths produced identical reports.

A physical reference matters even when the observer reads the counts exactly. Sorting the same trials three ways gives three independent entropy responses. Two fixed mean readings, such as area and volume, cannot explain all three. This tests whether every counted list of preparations can represent a full physical boundary for one instrument. The original sixteen-setting laboratory reference remains eligible for an independent geometric test.

## Three comparisons on the same four histories

Exactly one of 0 and 3 is funded. Each of 9, 4 and 6 can receive one additional unit. Label a setting by twice its three-bit optional-funding mask, plus one when 3 is the donor. Net payments confirm the funding at each site. At the smallest cut, observer 4's delivered answers distinguish every exterior history still compatible with the complete interior. When counting each joint history once, an interior book having $d$ completions occurs with probability $d/n$ in a menu of $n$ settings. [Original enrollments and books](../parity/fresh/README.md)

Each row below uses a subset chosen after inspecting the archive. Every pair of funding choices has the same joint distribution across the three subsets. The total grant-count distributions also agree. Start with ten equally frequent preparations. Move a small probability from one of three settings to 11, keeping the other weights fixed. If source and destination books have $d_s$ and $d_t$ completions, the entropy slope is $\ln(d_s/d_t)$ per unit of probability transferred.

| Equally weighted settings | 4 to 11 | 5 to 11 | 10 to 11 |
|---|---:|---:|---:|
| 0, 3, 4, 5, 7, 9, 10, 11, 13, 14 | ln 2 | ln 2 | ln 2 |
| 1, 2, 4, 5, 7, 9, 10, 11, 12, 15 | 0 | ln 2 | 0 |
| 1, 3, 4, 5, 6, 8, 10, 11, 13, 15 | ln 2 | 0 | 0 |

In a [second test](SPLIT.md), sorting the 1502 preparations by one grant flag gives two zero conditional slopes even though the pooled slope is nonzero. [Replay of both three-menu witnesses](read.py)

## Why two geometric readings cannot explain the table

Suppose a common blind survey on each preparation supplies a proper ball volume $V_i$ and boundary area $A_i$, or their conditional means for a noisy instrument. Each trial gives the same pair wherever it appears. Geometry uses the ensemble means. A smooth function of these two means also has a derivative in the span of their two derivative vectors.

Write $v,a$ for the three volume and area differences on the transfers in the header. These vectors are common to the three subsets. If the full-boundary first law holds at a given reference for every admissible fixed-volume mixture, the entropy gradient $s$ obeys $(s+\eta a)\cdot w=0$ whenever $v\cdot w=0$. All three transfers can be varied in either direction near each of the three baseline distributions. Thus $s=-\eta a+\lambda v$, including when $v=0$. Even allowing a separate gain and volume coefficient in every row, a table of such rows has rank at most two. The measured table has determinant $-(\ln2)^3$. This conclusion needs neither a flat reference nor an assigned radius. [Fixed-volume theorem in the gravity paper](../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) · [Checked finite implication](Reference.lean)

At least one predicted entry must miss by **ln 2 / 5** or more in nats per unit probability transferred. Take a nonzero vector $(x,y,z)$ in the null space of the proposed two-reader table and normalize its absolute sum to one. If the largest entry error is $e$, the measured rows imply $|x+y+z|,|y|,|x|\leq e/\ln2$. Then $|z|\leq 3e/\ln2$, giving the bound. Joint measurement uncertainties and an independently established physical entropy residual enter the allowance for an actual survey.

The first two transfers in the table change total grant work. A second control uses transfers 4 to 2, 5 to 3 and 10 to 6, each preserving both the donor and the total funding. For the three nine-setting subsets in the replay, the slope rows in units of ln 2 are (1,1,0), (1,0,0) and (0,1,1). Again the determinant is nonzero. These subsets match every single funding marginal and the total grant distribution. Grant locations can change along the transfers. Additional physical constraints such as fixed active stress would need to be established on these preparations.

## Keeping one reference fixed

For the complete sixteen-setting reference, write $p_i^*=d_i/16$ for the probability of interior book $i$. The mean of its assigned reading $L_i=-\ln p_i^*$ on any distribution $q$ is
$$\langle L\rangle_q=S(q)+D(q\Vert p^*),\qquad D(q\Vert p^*)=\sum_{i:q_i>0}q_i\ln(q_i/p_i^*).$$
At the full reference the relative entropy has zero first variation. Away from it, the relative entropy accounts for the change. Including it gives **ln 3, ln 2, ln 2** for the three transfers in every subset above. The paid counter at 0 supplies the needed $d_i$ from the original sixteen-history calibration. This is a classical log-probability reading of the journal classes. Its connection to physical area and the modular flow of an observer's full algebra requires separate evidence.

The physical preparation may select a particular reference and only certain variations around it. Alternatively an actual message about the selected preparation may change what observers subsequently record. Or the reconstruction may depend on more of the record distribution than the means of area and volume. To test the common-geometry account, register the source before taking data, keep the menu hidden until after the independent geometry survey, and compare the identical source arms. A physical interpretation of a zero contrast also needs a positive control or an independently bounded nonzero amplitude.

## Which selection actually reaches the source?

In a [clock-driven preparation](preparation/README.md), observer 12's earlier receipts determine a message at 27 before the laboratory switches the source funding on a matched copy. Across 64 starts, only three of the sixteen settings occurred, 22, 21 and 21 times. A one-receipt shift changed which occurred 22 times. Independent source journals confirm all 192 funded selections and all 64 withheld-message blanks. This is a concrete laboratory reference generated by a recorded clock sequence under a supplied coupling.

A [prospective full-support experiment](blocks/README.md) supplied three different schedules and physically completed all 936 enrollments. It retains every setting and controls both the distribution of every pair of funding choices and the entire joint optional-grant distribution, even along the tested variations. Again there are three independent entropy gradients. All three baseline preparations fall below the original distinct-record counting ceiling. This experiment tests a proposed equilibrium assignment using actual, differently weighted preparations. A physical criterion selecting the gravity reference is still required.

The [full counted reference was also physically mounted](blocks/FULL.md). All 304 baseline and control slots settled. In three exposure directions the source measurements predict a positive inner-band ratio of 3.819 to 1 to 1 and a zero outer response on the calibrated weak spherical branch. The paid-echo survey has yet to measure those physical means.

Run `python3 -ISB read.py` and `python3 -ISB split.py`. A [three-choice preparation selected on an observer’s clock](sector/README.md) closes one directional entropy balance without imposing equal weights on all sixteen settings. It also gives a [two-band gravity test and a competing ordinary-source prediction](sector/SHELLS.md).
