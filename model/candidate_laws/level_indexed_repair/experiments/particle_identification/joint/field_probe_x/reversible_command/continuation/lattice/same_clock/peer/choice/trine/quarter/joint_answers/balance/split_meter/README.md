# The junction can count which pairs disagree

**2a and 2b · Level-indexed repair v0.1.** Observer 1028 on complete Level 4 and 32674306 on two bounded Level 202 patches can calibrate the [three pairs](../../../README.md) without receiving either partner's private book. On separate copies they ask for three positive signs. They get all three on **22 of 32** Z trials, **17 of 32** L trials and **33 of 64** T trials, as [predicted](PLAN.md). Both poles of each preparation give these same counts.

[New payment records](books.json.gz) · [Native collection](acquire.py) · [Independent replay](verify.py) · [Source test](../splits/all_weights/README.md)

## What each observer does

Use the straight writer. A split means the two signs of a pair differ. Give each first partner a requested sign. It gets two units to spend immediately if its own first receipt matches that sign. Its first payment reaches the partner, the next an outlet. When the gate pays the second partner, that partner takes and spends the two units only if this was its first receipt. The local order settles the choice. The apparatus supplies the requests, funding, permissions, gate sequence and copies with the same input frequencies. Repair delivers the messages. There is no timed wait for a missing payment.

The junction reads the sign at each [door](../ORIENTATIONS.md#what-to-record) upon its third arrival. Call a minus one and a plus zero in the binary labels. For a request $c$, initial signs $x$ and split pattern $v$, each recorded bit is

$$
y_i=\begin{cases}c_i & v_i=1,\\ x_i & v_i=0.\end{cases}
$$

On a split the matching partner always pays the outlet. On an unsplit pair either partner gives the same answer. The [reader](read.py) checks this on every combination of eight requests and 64 instructions per mount. Both enumeration orders gave identical books for every combination. The independent replay accounts for **117,504 payments** in the 1,536 distinct trials, counting each order pair once. No simulator step serves as a duration.

## Counting every split, even with biased signs

Average the product of agreements with the request over a subset $h$ of the doors, scoring agreement as $+1$ and disagreement as $-1$. Average equally over all eight requests. This gives $\Pr(h\subseteq v)$. If even one selected pair is unsplit, reversing just its request cancels the product. Otherwise the product is one. Inclusion and exclusion now recover all eight split frequencies. The proof works on arbitrary mixtures. The reader checks all 64 point masses and both poles of ten preparations per mount. Always funding the first member makes the estimate report no splits on every preparation.

**A shortcut using old measurements.** Request all plus and all minus. With $X_i$ the initial sign in units of $\pm1$, write $U_i=(1-v_i)X_i$. The agreement readings are $v_i\pm U_i$. Averaging the two requests gives each marginal. From each pair average subtract $E[U_i U_j]$, measured by averaging the old straight pair product over all eight settings. This leaves the pair containment probability. Check that the probability of neither of the first two pairs splitting is zero. If it is positive, use the full method. Otherwise, whenever $U_i U_j$ is nonzero the third pair splits. Subtract the same three corrections from the averaged triple to obtain the triple containment probability. All 60 tested preparation tables pass the shortcut.

## Seven settings identify the whole preparation on five splits

First verify support on 1, 2, 5, 6 and 7 with the full calibration or establish it independently. The [six orientation settings](../ORIENTATIONS.md) determine every nonconstant sign moment $m_h(v)$ weighted by its split probability. One all-positive request supplies what is missing. Its mean product on $h$ is $\sum_v m_{h\setminus v}(v)$. Subtract all the terms with nonempty index. The remainder is again $\Pr(h\subseteq v)$. Invert as above, then expand in sign products to recover all 40 weights. This needs no sign balance.

The [reconstruction](recover.py) checks every point mass on that support. It recovers the preparations from seven frequency tables and predicts **1,260 of 1,260** reserved answer histograms on the same mounts. These are retrospective checks of 21 unpermuted questions on 60 ensembles, using previously measured single-instruction responses. Two [timing preparations](../../../../../../two_returns/orbit/source/DETECTOR.md) agree on every split request and give the same 8 positives at Z and 24 at L per 32. The reserved [question 010](../README.md#what-the-buyer-learns) gives **8 versus 16**. Thus the phase comparison survives calibration of the whole unsigned distribution. The connection from the timing apparatus to the writer remains supplied.

**Why access matters.** Equal mixtures of the Z poles and the L poles look identical on every ordinary straight question. This instrument separates them. A single qubit description identifying these mixtures cannot cover the calibration operation as another qubit effect. The instrument acts inside the source before release. A classical record of the instructions explains the finite tables. The experiment establishes a measurement on copies, leaving coherent evolution and the origin of the preparation frequencies open.

Run `python3 -IBS read.py` and `python3 -IBS recover.py` here. In the [native environment](../../../README.md) run `python3 -IBu acquire.py` to compare both enumeration orders to the archive.
