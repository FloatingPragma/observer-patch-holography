# A small frequency that moves one negative charge

Observer 2661 and the owners at the opposite end of the guide can compare which half contains the charge. **A strict birth and four colour transfers give a switching frequency as low as $2.45827\times10^{-38}$ radians per comparison.** Every exchange has unit gain. A change of one third on one path cut raises the frequency above 0.05. This calculation tests whether the microscopic tick precludes slow charged motion.

## Preparing the comparison

Use the [Level 4 path](ALTERNATING_SOURCE.md) starting at 2661 and 2663 on replicas of `20261203-electric-seams-v1`, seed 2026120113. Run manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`, journal SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. The archive supplies the enrollment and strict entrance. The trees, stocks, transport, dwell and continuing clock are commissioned. [Source and detector](clock_barrier.py) · [Independent checks](test_clock_barrier.py)

Test **every prefix** of length $N=2,\ldots,66$, indexing sites from zero. Set $c=\lfloor N/2\rfloor$. Retain the path, the following branches and the neutral store 2661–2682–2685. Shutter all other field and material links. Start at zero c5 field on this tree. Use the [vacancy entrance and custody operations](NATIVE_ARM.md). The initial double is at site 1. Within each equally probable collar keep both strict terms. Coherently align the lower at site 1, evacuate the uppers and make four deliveries. Restore the initial choice of 0 or 1 and clear the control.

- Donors 2662, 3737 and 3742 lie on the branch at site 1. Take a fourth donor at site $c$. The first two recipients are 2669 and 2666 at site zero. The other two lie on the branch at the last site.
- Give donors colours 1, 2, 3, 1 respectively. Transpose each with its upper recipient through the tree, restoring all intermediate stock labels. When $c=1$ the fourth donor is 3730. When $c=N-1$ omit that delivery. At $N=2$ only the first two are needed.

Let $F_i$ include the donors, recipients and the removal of the initial double through site $i$. It equals 2 before $c$ and 1 thereafter. With the lower at $k$, the path reading towards site $i+1$ is $F_i-3\mathbf1_{i\ge k}$. The left and right enclosures each see **minus three thirds** on receiving the lower relative to its absence. An observer comparing the departed side sees the inverse change. These are reciprocal records of one moving charge. The total change over the tree is zero.

## What makes the splitting small?

Each right step changes the squared field sum $C$ by $6F_i-9$. With $h=1/3$, $\kappa=18$ and the same released half-exchange generator as on the [open guide](EMPTY_ARM.md), the generator $G$ in radians per comparison obeys

$$
36(G-C_0 I/108)=6L_{\rm path}+\operatorname{diag}\min(k,2c-k)=A.
$$

Here $L_{\rm path}$ is the path Laplacian. For $N=2d+1$ the low modes concentrate at both ends. The positive ground vector $f$ is even. The first excited vector is odd by interlacing the even tridiagonal matrix with its last principal deletion. This deletes the centre and gives the odd matrix. Irreducibility makes the interlacing strict.

For $d\ge3$ the ground value $\mu$ of $A$ is at most 2 by the trial word $(1,1,1/2,0,\ldots)$. The centre equation gives $f_d/f_{d-1}\le r_d=12/(d+10)$. Recursing towards the entrance bounds $f_i/f_{i-1}$ by $r_i=6/(10+i-6r_{i+1})<1$ down to $i=3$. Thus $f_d\le B=\prod_{i=3}^d r_i$ for unit norm. Set the centre to zero and reverse the sign on one half. This odd trial vector has Rayleigh excess $(12+d-\mu)f_d^2/(1-f_d^2)$. Consequently the first gap $\Delta$ in $G$ is at most $(12+d)B^2/[36(1-B^2)]$, below $3\times10^{-36}$ at 65 sites.

The [full grid](clock_barrier.py) counts sign variations of integer leading minors of $A-xI$, skipping zeros. Each level has bracket width $1/(36\cdot2^{180})$ in radians per comparison. The gap numerator printed for each panel has uncertainty at most one over that denominator. The tests separately check both parity determinants.

| Sites | Last owner | Gap per comparison | Doubled gain |
| ---: | ---: | ---: | ---: |
| 17 | 4874 | $6.08792\times10^{-6}$ | $2.03776\times10^{-4}$ |
| 43 | 1330 | $3.21269\times10^{-21}$ | $2.03960\times10^{-15}$ |
| 45 | 1329 | $1.20525\times10^{-22}$ | $1.82945\times10^{-16}$ |
| 47 | 1307 | $4.23316\times10^{-24}$ | $1.55477\times10^{-17}$ |
| 65 | 325 | $2.45827\times10^{-38}$ | $4.04538\times10^{-28}$ |

## Local prediction without resolving the fast phases

Pay $-C/108$ after each control step. The integrated squared readings for launch at 0 exceed those at 1 by six. Hold for 115 more field steps. The relative amplitude $-\exp(i113/36)$ puts the normalized launch within 0.002 of the positive two-site word. Release every path exchange together and keep branch stocks pinned.

For odd $N\ge17$, let $y_L,y_R$ be the two positive, normalized half restrictions of the odd mode, with zero centre. Each has Rayleigh value $\lambda_1$ in $G$. So does their even sum divided by $\sqrt2$, since the halves have no direct contact. Its squared weight outside the even ground is at most $\eta=\Delta/(\lambda_2-\lambda_0)<1/125^2$ by the certified brackets. The odd difference is exact. Consequently at $\Delta T=\pi$ the evolved $y_L$ lies within $2\sqrt\eta$ of $y_R$ up to phase. At $2T$ it returns within the same bound. The integer $T$ in the replay misses the target angle by less than $10^{-5}$.

The odd half recurrence started at amplitude one and evaluated with directed integer bounds gives squared overlap above $4/5$ with the positive launch. Thus the probability on the right at $T$ and on the left at $2T$ exceeds $(\sqrt{4/5}-0.002-2/125-0.00002)^2>0.76$. At 65 sites this requires about $1.28\times10^{38}$ continuing records for the first check. This is a finite implication. No such trace was acquired.

## Breaking the symmetry

Shifting the fourth donor one site to the right changes one path cut by a single third. Up to a common scalar the perturbation is $+\Pi_R/18$ per comparison, the projector on the right half divided by 18. Shifting left gives $+\Pi_L/18$. The cheaper half trial has Rayleigh value $\lambda_1$. Thus the perturbed ground has costly-side probability at most $18\Delta$. Its probability above the original doublet is at most $\eta$. The original odd mode vanishes at the centre, and the even ground has centre weight at most $\eta$ by comparison with the even sum. Hence the biased ground has centre weight at most $4\eta$. The two signs select opposite halves with probability above 0.9996 for odd $N\ge17$. The actual charge stays negative. All shifted odd gaps tested exceed 0.05 and every even-length gap exceeds 0.027.

At 17 sites, count on fresh copies at 516,037 and 1,032,074 comparisons of 2661's clock. The clocks compare equal counts under c3. Each row gives seeded counts out of 32,768 per delay. The replay retains centre events. Simultaneous 99% Hoeffding error over all 30 frequencies is below 0.012.

| Preparation | Right at first delay | Left at second |
| --- | ---: | ---: |
| Symmetric | 32037 | 30805 |
| Skip the 115 holds | 20120 | 22484 |
| Double mobile gain | 15071 | 3603 |
| Move donor right | 1777 | 31624 |
| Move donor left | 1836 | 30455 |

With one Planck time per committed comparison the [tabulated electron energy and nominal clock](../observer_mass_units.py) give about $4.19\times10^{-23}$ radians per tick. The adjacent 45 and 47 site tests straddle that value. No length in the unit-gain grid reproduces it. Both levels have one lower on the same support. Their relative frequency measures a transfer between halves. A rest-energy assignment would need a separate charge and vacuum comparison and a physical reason for that specific support and its symmetry.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.clock_barrier
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_clock_barrier.py
~~~
