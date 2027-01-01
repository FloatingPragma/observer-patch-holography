# Which record returns after two pulses?

**2a and 2b · Level 202 · [two registered receivers](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/live/outside/README.md).** At fixed opening, the second pulse restores the click total. It changes the underlying sequence. The receiver can reconstruct **both commands and all eight opening values** from four preselected advances or three adaptively selected advances. The distinction matters if somebody later chooses which measurement to make.

## The reader

Use the [64 releases](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/live/outside/books.json.gz) with the two unit grants at F admitted after its 32nd and 64th groups when the corresponding command bit is 1. Defer unused grants until after 104. F uses its own incoming P count. The opening extra stock is $q=0,\dots,7$. On V receipt $n$, W reads the last delivered count $R_n$ from U. W measures $X_t=R_{t+2}-R_{t+1}$. There is no common date or command channel to W.

| W | U | V | F |
|---:|---:|---:|---:|
| 663001 | 662994 | 663006 | 663005 |
| 1728335 | 1727676 | 1728332 | 1727667 |

Let $B_t(j)$ denote the advance calibrated on command 00, opening $j$, separately per placement. For the three strips of 16 comparisons beginning at 13, 45 and 77 the entire table obeys

$$X_t=B_t\big((q+m)\bmod 8\big),\qquad m=0,\ c_1,\ c_1+c_2$$

respectively, for command $c_1 c_2$. Each strip distinguishes all eight residues. The [replay](choice.py) checks the formula from W's marked receipts including all 48 active releases. This is a retrospective finite equality. A classical counter explains it. Nothing here establishes eight coherent quantum alternatives.

* **One strip.** The last strip alone has exactly the same distribution under every command for uniform $q$. At fixed $q$, 00 and 11 give **different** final strips. The two one-pulse commands agree there.
* **One bit per strip.** Write 1 for three clicks and 0 for one in the first four comparisons, using the original thresholds. If W retains $a,b,c$, then $a\oplus b=c_1$ and $b\oplus c=c_2$ even with unknown $q$. The bit $c$ returns to $a$ after 11. W can still compare $a$ and $b$ by its 50th receipt from V and read $c$ by its 82nd. This uses retained entries in W's book. No delivery of an extra copy has been assumed.
* **Full label.** Use the formula to tabulate possible answers at 13, 14, 45 and 78. All 32 tuples are distinct on each placement. Among all $\binom{48}3=17\,296$ triples the best distinguishes 31. With adaptive observation start at 13. In the first four dates of the next strip try each date in order, keeping the first whose every possible answer admits a separating date in the first four of the last strip. Choose that final date after reading the middle answer. The replay constructs the tree from 00 alone given the shift rule and verifies its leaves against all commands. No two chronological choices among the 48 dates suffice, by exhaustive partition on the first answer and all possible second dates. These minima count individual $X_t$ queries in these strips. Each uses two consecutive marks.

## Did W reverse a record?

No. The [reference law](../../../SPEC.md#observer-notebooks-and-agreement) appends payments. A later payment can bring a derived reading back to an earlier value. It cannot remove the intervening entries from W's book. This concerns one continuing history. Restarting a saved preparation gives a separate trial.

For example, W at 663001 with opening $q=0$ can compute the following readings by its 18th, 50th and 82nd receipts from V at 663006. Each tuple gives the four advances used for that click count.

| Command | By 18 | By 50 | By 82 | Click counts |
|---|---|---|---|---|
| Neither pulse | (0,5,2,1) | (0,5,2,1) | (0,5,2,1) | 1, 1, 1 |
| Both pulses | (0,5,2,1) | (2,0,4,2) | (5,3,1,0) | 1, 3, 1 |

Keeping only the last click count loses the distinction. W can still point to the three clicks in the middle. Even the last four raw advances distinguish the two releases at this opening. The experiment makes no claim that a physical operation can erase an original receipt.

## Does a late choice avoid the phase bound?

[The exact argument](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/live/outside/COUNTS.md) asks for a joint question. Here is the quantitative version with a separate recipient. Suppose a recipient gets a durable bit distinguishing two phase settings **before** a later observer can choose an arm detector or a recombiner. If the bit remains readable on the arm choice, the common data are the recipient's bit and the arm reply on that choice. No joint access to the recombiner and the arm detector is needed.

For this test assume the only preparation difference at a specified input is $T=P+e^{i\theta}(I-P)$. All subsequent operations, including copying, are common on the chosen setting. Require equal prior label error $\epsilon$ (mean over the two labels) on the archived bit. Calibrate the arm reply on the normalized diagonal branches of that same input, through the **same** operations. Let its mean error with equal branch priors be $\delta\le1/2$. For branch weight $0<p<1$,

$$
 1-2\epsilon \ \le\ 2\sqrt{p(1-p)}\,|\sin(\theta/2)|\,
                         2\sqrt{\delta(1-\delta)} .
$$

Purify the input and write it as $\sqrt p\,x+\sqrt{1-p}\,y$ with unit orthogonal branch vectors. Extend all effects by the identity on the purifier. Let $A$ be the signed archived answer and $G_{av}$ the joint effects for that answer $a=\pm1$ and arm $v$. For the arm distributions $r_x,r_y$, positivity and Cauchy–Schwarz give

$$
 |\langle x|A|y\rangle|
 \le\sum_{a,v}\sqrt{\langle x|G_{av}|x\rangle\langle y|G_{av}|y\rangle}
 \le\sum_v\sqrt{r_x(v)r_y(v)}
 \le 2\sqrt{\delta(1-\delta)}.
$$

The last step groups the two correct probabilities against the two errors. Half the difference of signed answer means comes only from the off-diagonal term and gives the claim. The endpoints $p=0,1$ carry no phase contrast. The bound is tight for a joint qubit test with effects $(I+a\alpha X+v\beta Z)/4$, $\beta=1-2\delta$, $\alpha=\sqrt{1-\beta^2}$ and input relative phase $(\pi-\theta)/2$ for $0\le\theta\le\pi$. The joint test can be made first and the arm answer stored for later release.

**Control.** With no surviving bit required on the arm choice, the two balanced states of opposite phase are perfectly distinguished in the X basis. The two arms are perfectly distinguished in the Z basis on separate trials. If a bit distinguishes the phases perfectly and remains available on the arm choice, the arm answer can do no better than chance under the stated calibration. An input label leaked outside the phase channel also evades the bound.

The releases establish the retained comparison at W. They supply neither a freely chosen arm measurement nor a copy delivered to an independent observer before that choice. A test would need that delivery, matched branch preparations and a control with the recipient disconnected. Restoring a later display does not withdraw an earlier fact from a reader with its book.

Run `python3 -IBS choice.py` here. The phase calculation is a check on supplied quantum instruments, separate from the archive.
