# Can one quantum power the entire receipt predictor?

**2a and 2b · Level-indexed repair v0.1.** P sees the slow answer change six times in one cycle. On **any** strictly increasing dating of those contacts, a closed quantum predictor of the answers needs more than $3h/(2T)$ above its energy floor, where $T$ is the duration assigned to that cycle. Even allowing two percent error at every query excludes a budget of $h/T$. This tests the energy of a device responsible for the entire pattern. A detector powered by incoming payments can use other resources.

## The comparison

Use the [original two branches](../../../../../README.md) at P 662994 and 1728332 on two bounded Level 202 placements. P, H and D start with 321 units each and the two branches with one per station. Compare the free opening with two extra units once at F or at Y after contact 16. Count P's completed intakes by receipts from H and H's replies by receipts from P. Use intakes 25–88. At every intake P asks whether S paid, or separately whether F paid.

| Reading | S and X | F and Y |
|---|---:|---:|
| Repeating answers at P up to rotation | 10010100 | 1110 |
| Changes over one cycle, including return | 6 | 2 |
| New reports from the leaf at H | 8 | 16 |
| Round trip in H's P receipts | 3 | 3 |
| Grants saved at P and D per report | 3 | 6 |

The [check](check.py) counts changes on every complete span with both endpoints actually recorded. It reuses the [replay](../../../../../read.py) of six releases, 144 returns and the purchases. H registers X and Y on separate copies with identical payments. The two neighbouring branches have different report rates but the same round-trip count. The clock at H measures the whole return including waits.

## A bound that allows uneven gaps

Prepare the same closed device afresh for each query on a given release. Give it no time label, additional payment, feedback or other input. Read a fixed binary measurement at the proposed date. Allow arbitrary retained memory and a mixed preparation. Assume time-independent Hamiltonian evolution with mean energy $E$ above its lower bound, and let $h$ denote the action unit.

Two dates with opposite certain answers require orthogonal supports. The [two-date bound](../../../../../../../../../../../../../../collective_current/phase_transport/paired_clock/three_axes/contacts/SPEED.md) gives $E\Delta/h\ge 1/4$ on their gap $\Delta$. On the slow stream sum over the six changes between any intake and the eighth following intake. The other two gaps also take positive time. Hence $ET/h>6/4$. No return of the internal quantum description, uniform contact time, or assignment of H's clock to P enters this argument.

**Allowing error.** Suppose each prediction is correct with probability at least $1-\epsilon$, with $0\le\epsilon\le 1/2$. Purify the preparation, evolving only the device. For opposite answers the overlap of the two purifications has modulus at most $2\sqrt{\epsilon(1-\epsilon)}$. Indeed, insert the two measurement effects in the inner product and apply Cauchy–Schwarz to each. The sum of square roots of products of the outcome probabilities is largest when both errors reach the allowance.

In the prepared energy distribution put $x=2\pi\Delta(H-E_0)/h$ with $E_0$ the lower bound. The overlap up to phase is $\mathbb E e^{ix}$ or its conjugate. For $x\ge 0$,

$$\cos x\ge 1-2(x+\sin x)/\pi.$$

The difference vanishes at zero and $\pi$. Its derivative is $(1+\cos x)(2/\pi-\tan(x/2))$ away from odd multiples of $\pi$, giving one maximum between zero and $\pi$ and an increase from $\pi$ to $2\pi$. Each further turn adds four to the difference. Taking expectations and bounding the cosine and sine combination by the overlap gives

$$
4E\Delta/h \ge 1-2\sqrt{1+4/\pi^2}\sqrt{\epsilon(1-\epsilon)} .
$$

At $\epsilon=1/50$ the right side exceeds $2/3$ (already using $\pi>3.1$). The six gaps alone require $ET/h>1$. The two percent allowance is a tolerance for the proposed description. The archived payment answers are exact.

## Calibrate one branch and hold out the other

Now hypothesize equal contact durations $\delta$ at P. Each separate word of length $d=8$ or $4$ has two different answers at every lag from 1 through $d-1$ somewhere in the record. The [finite uniform bound and its attaining construction](../../../../../../../../../../../../../../collective_current/phase_transport/paired_clock/return_phase/ENERGY.md) give the exact least sharp predictor energy $E_{\min}\delta/h=(d-1)/(2d)$. Thus the slow and fast minima are respectively $7/16$ and $3/8$ in units $h/\delta$. Separate coherent Fourier clocks attain both. These represent 3.5 and 1.5 quanta at their respective repetition frequencies.

On disposable copies P and D each buy 360 issues. The [bill calculation](../../../../../COUNTS.md#work) recovers 24 S deposits at P and 48 F deposits **at each buyer**. Counting all saved grants gives $24/8=3$ and $96/16=6$ per report. This is the two-buyer convention of the [driven test](../README.md), used here without interventions inside the window.

Suppose one coefficient $a$ converts saved grants per report to **least** predictor energy in the units above. Calibrating on S predicts $6a=7/8$ for F, or **7/3 times** its minimum. Calibrating on F instead covers only **3/7** of the S minimum. Even the best common conversion misses at least one minimum by **40 percent** relative to that minimum. The two ratios $3a/(7/16)$ and $6a/(3/8)$ have fixed ratio $7/3$, and $a=7/80$ puts them at $3/5$ and $7/5$.

This exclusion needs the minimum-energy identification and the same price for a saved grant at either buyer. A budget larger than the minimum is allowed. Counting P alone gives three per report on both branches. Neither choice measures the energy of an isolated excitation. An independent source-energy reading and a reason to charge the whole predictor to that source remain open.

Run `python3 -IBS check.py` here. It reads the [original journals](../../../../../books.json.gz) and [intermediate purchases](../../../../../bids.json.gz).
