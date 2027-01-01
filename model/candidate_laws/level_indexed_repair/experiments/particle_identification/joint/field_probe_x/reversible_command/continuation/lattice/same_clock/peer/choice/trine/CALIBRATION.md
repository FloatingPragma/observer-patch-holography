# Which part of a phase clock can the readers calibrate?

**2a and 2b · Two exterior first receipts per trial.** On the [fixed preparations](README.md), the readers can determine how often the two relays took opposite orders without dating either operation. They can also fix a dimensionless modular rate **if** the reference is the maximum entropy mixture at the observed population. These are separate inferences.

## Recover the orders

Let $a,b$ say which of the two instructions was used in groups A and B. These bits specify local choices. Agreement means the choices match, with no condition on simultaneity. Both gates receive, pay, then receive in either order. On copies of one ticket the four comparisons change as follows.

| Choice $ab$ | Z | L | R | D |
|---|---|---|---|---|
| 00 | Z | L | R | D |
| 01 | Z | R | R | Z |
| 10 | Z | L | L | Z |
| 11 | Z | R | L | D |

Each changed column follows from the two [split instructions](device.py). For example, if just B changes then both second signs differ from their first signs by the same factor. Their product is Z. The table describes alternative settings on copies. No reader obtains all four signs from one preparation.

Use complete eight-ticket blocks with each order, in the same proportions for every setting and source. For the positive L source the first row has means $(-1/2,1,-1/2,0)$. Thus exterior means alone determine

$$
p_A=\Pr(a=1)=(2\langle R\rangle+1)/3,\quad
p_B=\Pr(b=1)=2(1-\langle L\rangle)/3,\quad
m=\Pr(a\ne b)=-2\langle D\rangle.
$$

The fraction of 11 is $(p_A+p_B-m)/2$. Subtract it from each marginal to find 10 and 01, then recover 00 by normalization. Without using positive Z to calibrate, predict its four means $(1,-1/2,-1/2,m)$. Both negative preparations reverse the corresponding means.

All **165** ways of allocating eight blocks to the four orders pass. These are exact recombinations of the same records. A control breaks independence. Use 00 except on the two tickets ending in 11, where only B changes. Both instructions coincide on those tickets. Even the individual exterior signs remain unchanged across all settings and sources, so a quarter of the commands can disagree invisibly. The calibration is conditional on how the trials are enrolled.

## A conditional rate from the same population

Return to matching choices. In the [positive representation of the six preparations](PROOF.md), the common mixture of either sign of any one axis is $I_2/2\otimes\tau$. Its modular flow fixes all three readouts, despite their failure to commute.

Instead retain the measured Z population $p=2/8$ of the positive L preparation. Average the two matching orders equally. This gives

$$
B=(\rho_{L,+}+\rho_{R,+})/2
=\operatorname{diag}(p,1-p)\otimes\tau.
$$

On the forced two-dimensional factor this is the unique entropy maximum at that population. Dephasing preserves the diagonal and increases entropy strictly unless the state is diagonal already. Equivalently the two eigenvalues move farther apart with any nonzero off-diagonal entry. The measured ensembles all have the same spectator factor $\tau$.

In a complex extension, conjugation by $B^{is}$ multiplies the upper off-diagonal by $e^{-is\log 3}$. The angular rate is exactly the slope of binary entropy in nats, $H'(p)=\log((1-p)/p)=\log 3$. **If** the physical operation follows this flow, a positive L input gives

$$
\Pr(L+\mid s)=p^2+(1-p)^2+2p(1-p)\cos(s\log 3)
=\tfrac58+\tfrac38\cos(s\log 3).
$$

The two measured endpoints are 1 and 1/4. Every odd multiple of $\pi/\log 3$ fits the exchange. A second admissible reference, $2B/5+3\rho_{Z,-}/5$, has population $1/10$. Its rate is $\log 9$ and it would predict **1** at every one of those same parameters. Fixing the population removes that choice only if we independently justify which reference to use.

The experiment completes a preparation by selecting preloaded instructions. It provides no continuous trajectory, physical elapsed time, or energy unit. Indeed a continuous reversible affine action confined to the convex hull of the six measured preparations is trivial. It would continuously permute finitely many vertices and so fix each one. A clock interpretation requires more physical operations or preparations. Even an intermediate L frequency of 5/8 is reproduced by a fair mixture of the endpoints. A useful next measurement would distinguish that mixture from the quarter turn, which requires access to the missing imaginary direction.

The [second population test](share/RATE.md) makes this distinction measurable. When the reference follows the population of each input, even a shared distribution of modular times misses at least one switched frequency by 12.9 percentage points.

## Checks

Run `python3 -IBS calibrate.py` for the [exact audit](calibrate.py). The disjoint groups have no cross traffic. Their two stored halves give every book for a mixed order. We checked that prediction in 768 additional native trials with `python3 -IB acquire.py --opposite` on the original three mounts. The [single observer delivery](share/README.md) is a separate test of the matching orders.
