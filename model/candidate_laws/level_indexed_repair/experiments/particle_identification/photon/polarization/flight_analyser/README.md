# A late choice reads three marks on one travelling grant

**Level 202 observer 33360898 distinguished three preparations on its second receipt.** At a fixed reference setting its incoming ticket named A, B or C without error. On separate runs an independently selected reference reached it after the first scientific departure. The catcher wrote a certificate precisely when the two marks differed. Every signal followed the same eleven contacts, bought one onward job and gave the same six-seller work reading during the clocked part of the flight. Observer 33360921 could read the catcher’s certificate on its own first receipt. [Bilateral books](books.json.gz) · [Independent reader](read.py)

| Signal mark on the common inlet | Reference A | Reference B | Reference C |
| --- | --- | --- | --- |
| A | Absent | Present | Present |
| B | Present | Absent | Present |
| C | Present | Present | Absent |

Each entry is one enrolled trial. “Present” means that the catcher authored the certificate on credit 2 and the next observer received it intact. These are deterministic readings on enumerated preparations. With any one reference held fixed, the sum of the three correct one-shot assignment probabilities from the incoming ticket is **3**. Source and reference alone cost the same grants in every entry; the lengths of their respective preparation lines can differ.

## What the two observers can establish

**Observer measurements and shared events (2a, 2b).** Each opening has three distinct, singly marked origin stations, one per letter. Each station has a physical route towards the source’s clock motor and another towards the catcher. The two sets of routes meet only at the three origins. One grant selects the signal origin. Every relay pays an ordinary job to the next station. The independently powered motor receives the selected mark and delivers it to ring station 32670721. On that first motor receipt the laboratory releases one scientific grant at 32670721. Only after its first scientific departure does the laboratory fund one of the three origins for its route towards the catcher. At fixed signal preparation *all* local histories through that departure agree across the three later choices. At fixed reference the catcher’s and witness’s entire ready books, stocks, hands, labels, certificate pages and clock reports agree across signals. The reference always enters through a different door from the science. [Preparation routes](layouts.json) · [Native acquisition](acquire.py)

The catcher begins empty. The reference deposits one resident on credit 1. The single scientific deposit on credit 2 lets it pay exactly one job to the witness, who started with a fourth mark. The ordinary receiving rule writes a dated page when the union first contains exactly two different source marks, and forwards existing pages in subsequent payments. On crossed inputs the witness thus receives the catcher’s dated page. On matched inputs it writes its own different page involving the fourth mark. The independently powered science-off controls deliver the reference and close twelve motor ticks. The catcher cannot pay the onward job and the witness receives nothing. All 36 signal trials and 12 blanks are retained across both mountings and flights. [Native receiving rule](../../../../../service.c) · [Clock mounting and its controls](../../static_response/return_spectrum/independent_clock/README.md)

| Previously clocked flight | Contacts to catcher | Level 202 catcher → witness | Source departure dates on the motor clock | Changes in six sellers’ directional prices |
| --- | ---: | --- | --- | --- |
| 22 | 11 | 33360898 → 33360921 | 1, 4 | (+3, 0, 0, −3, 0, 0) |
| 152 | 12 | 33363973 → 33358338 | 1, 4 | (+3, 0, 0, 0, −3, 0) |

All nine source/reference settings reproduced each price vector. Each seller’s prices were purchased on disposable copies before and after the same six-contact return. After subtracting the separately paid preparation and clock tickets, the incoming and outgoing doors of the entire science flight reproduce the original books. The far ring on complete Level 1 gives the same readings at catchers 55 and 46. The laboratory controls admissions, pauses ordinary service to deliver the reference, and retires the three identified clock deposits on every motor turn. Consequently the three ticks measure the registered excursion on that clock. The one onward job and the six directional work prices measure the specified jobs in grants. A common energy in joules and an optical carrier frequency would require additional calibration. [Clocked spatial work](../../static_response/return_spectrum/independent_clock/spatial_work/README.md)

## A test of a polarization-only explanation

Suppose the only signal-dependent input to this analyzer were a single polarization qubit, with the receiver independently prepared for its chosen setting. Let “equal” have binary effect $E_i$ at reference $i$, and let $\rho_i$ be the three prepared signals. Give equal prior weight to a matching pair and a nonmatching pair, uniform within each class. The excess of the matching acceptance rate over the nonmatching acceptance rate is

$$
\Delta=\tfrac12\sum_i\operatorname{tr}[E_i(\rho_i-\bar\rho)],
\qquad \bar\rho=\tfrac13\sum_i\rho_i.
$$

For Bloch vectors $r_i$, the positive eigenvalue of $\rho_i-\bar\rho$ is $|r_i-\bar r|/2$ (zero when the vectors agree). Thus $\Delta\leq\sum_i|r_i-\bar r|/4\leq 3/4$, by Cauchy–Schwarz and $\sum_i|r_i-\bar r|^2=\sum_i|r_i|^2-3|\bar r|^2\leq3$. Three unit vectors 120 degrees apart and their projectors attain the bound. Balanced classification success is at most **7/8**. The native certificate scores **1**. The simpler fixed-reference three-way decoder also exceeds the qubit’s success bound of $2/3$ for uniform signals. For its three decoding effects $F_i$, $\sum_i\operatorname{tr}(\rho_i F_i)\leq\sum_i\operatorname{tr}(F_i)=2$.

The source marks are physically relayed classical information. Three distinguishable marks on one path do not establish three particle species. A description of a photon can carry information in degrees of freedom besides polarization. A transverse electric identification requires a separate response to a calibrated coherent change of basis, with these provenance marks and other side information fixed. The equality test already has a complete explanation in the ordinary local union rule. [Four native source-clock messages](../clock_carrier/README.md) · [Coherent incoming-mode comparison](../../loss/work/frequency/incoming_mode/README.md)

With [four origins and paired filters](complementary/README.md), the same travelling grant reproduces all three axial polarization tables on uniformly paired preparations. A finer local reading and the oblique-angle bound distinguish this account.

Run `python3 -IBS read.py` to check the bilateral tickets, timing, purchases and both decoders. Run `python -IB acquire.py` in the model environment for a fresh native replay.
