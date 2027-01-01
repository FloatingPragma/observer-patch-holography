# Can remembering only part of D restore entropy balance?

**2a and 2b · Level-indexed repair v0.1 · OW-26.** U and W report their last numbered doors before A receives from P. Require that a reader given those reports and a register can recover B's last door. Let the register be **any fixed deterministic function of the four last doors**. It may remember as much of D as it likes, even making a different choice for each triple at U, B and W.

For every such register, one of five tested changes raises its conditional entropy by **at least 0.00000095046 nats** at unchanged work volume and B area. The bound is sharp to the precision given below. Thus if those changes are allowed, no such entropy can saturate a common ceiling at the reference with any correction depending only on this area and volume.

[Two closer settings](PLAN.md) · [Cleared transitions](read.py) · [All partitions](check.py) · [Earlier settings](../README.md) · [Physical premise](../CALIBRATION.md)

## Same contacts, two more drives

Use all twelve reference openings. Prime with the same 81 entrances to A from P as on the earlier [controlled drives](../README.md). A dates each subsequent entrance by its own receipt from P. Before each of 55 ordinary advances take the following total numbers of entrances according to the flags $X$ (U used its spare) and $Z$ (W paid D). Use the previous five supplementary grants after each entrance except the last in a group. The funding, access to the flags and clearance checks are supplied.

| Shape | 00 | 10 | 01 | 11 | Entrances | Selected U,B,W triples | U,W pairs |
|---|---:|---:|---:|---:|---:|---:|---:|
| Reference | 1 | 1 | 1 | 1 | 55 | 3 | 9 |
| Smaller $a$ | 5742 | 5676 | 5829 | 5762 | 315810 | 17226 | 51678 |
| Larger $a$ | 2760 | 2806 | 2700 | 2745 | 151800 | 8280 | 24840 |

Both new rows are **finite predictions by composition**, using the [original books][books] and the checked operations. The reader checks every transition needed, without expanding millions of repeated issues. At clearance all seven workers have one resident. The next numbered doors determine all subsequent payment words under the given grants. The source labels in an ordinary book do not enter the payment decision.

* From every one of the 27 feeder positions a grant at P, repeated with clearance until A hears, reaches A within three grants. From the resulting position one payment back from A cannot make P pay A again. The reader checks both properties directly.
* The four central workers therefore see one input at A. They see the optional batch of five on clearance. Here the reader checks all 660 initial door lists. An ordinary input gives the next list of the archived tour. With the batch, each worker uses every door once over the two stages, sending back exactly one unit to P in total. The original list is restored. This verifies the restriction of at most one return used in the feeder check. If the single return is made during the batch, the feeder's subsequent payments cannot affect the four workers.
* Induction gives every listed count. As a cross-check the same counts by list agree with the expanded payment replay on all three earlier drives. Removing one repeat at a doubly flagged group leaves the selected triples unchanged and changes the volume on both new drives.

Let $m$ be the first column and $m_X,m_Z,m_{XZ}$ the next three counts. The identity $m_Xm_Z=mm_{XZ}$ holds on each row. Hence in the [work chart](../README.md#what-fixes-the-response) we have
$$
 a=2+m_X/m,\qquad c=2+2m_Z/(3m),\qquad 3ac-a-c=55/3.
$$
The two pairs are $(260/87,265/99)$ and $(181/60,61/23)$. The triple and pair frequencies give $(6V)^2=\Delta=3/55$ and $64A_B^2=9/55$ each time.

## Counting the information retained

Write $N$ for the two neighbouring doors, $O$ for the register and B for B's door. Because B is recoverable,
$$
 H(O\mid N)=H(B\mid N)+H(O\mid N,B).
$$
For each fixed central triple the compatible D doors are uniform. At $Z=0$ there are three. The register can forget them, split off one, or distinguish all three. Its extra entropy is respectively $0,\ln3-\tfrac23\ln2,\ln3$. At $Z=1$ there are two and it can add zero or $\ln2$.

| $XZ$ | Central triples | Probability per triple | Sum of extra entropies over these triples |
|---|---:|---|---|
| 00 | 8 | $\Delta$ | cancels |
| 10 | 5 | $\Delta(a-2)$ | $A=n\ln3-(2j/3)\ln2$ |
| 01 | 5 | $\Delta(c-2)$ | $K=k\ln2$ |
| 11 | 3 | $\Delta(a-2)(c-2)$ | $T=z\ln2$ |

Here $0\le j\le n\le5$ count split and nonconstant triples, $0\le k\le5$ and $0\le z\le3$ count binary distinctions. These are integers. Every choice is realizable by reporting B and the selected class of D. Thus the 800,000 partitions outside the first row reduce to 504 index tuples.

By the [uniform menu counts](../CALIBRATION.md), the variable part of $H(B\mid N)/\Delta$ is $2(a+c)\ln(2/3)$. Also $(a-2)(c-2)$ equals a constant minus $5(a+c)/3$. It follows that the change in $H(O\mid N)$ is exactly
$$
 \Delta\left[2(\delta a+\delta c)\ln(2/3)+A\delta a+K\delta c
             -\tfrac53 T(\delta a+\delta c)\right].
$$
The [rational certificate](check.py) encloses every difference. Fifteen tuples survive the four-, nine- and 148-sweep drives without an increase. Three increase on the smaller new setting and the other twelve on the larger one. The smallest possible maximum increase over the five settings lies between $9.50467$ and $9.50468$ times $10^{-7}$ nats at $(n,j,k,z)=(2,1,2,3)$.

## Even the local test fails

Allow arbitrarily many funded repeats, so rational shapes approach the reference on either side. The derivative per unit $a$ at $c'=-7/8$, multiplied by $24/\Delta$, is
$$
 6\ln(2/3)+24A-21K-5T.
$$
The coefficient of $\ln3$ is $24n-6$, never zero. The other coefficient is rational. A cancellation would equate nonzero powers of 2 and 3 after clearing denominators. Thus **no such register is stationary**. The minimum absolute derivative lies between 0.000618279 and 0.000618280 nats per unit $a$.

Run `python3 -IBS check.py`. This excludes the stated register class and fixed-volume identification if the variations are admitted. A longer history can add information beyond D's last door. A noisy or nonorthogonal encoding can change these entropy increments. A different ruler or restriction on the physical variations also remains possible. This test does not establish proper area or a response of motion or light.

[books]: ../../../../experiments/tidal_shape/reply_area/four/books.json.gz
