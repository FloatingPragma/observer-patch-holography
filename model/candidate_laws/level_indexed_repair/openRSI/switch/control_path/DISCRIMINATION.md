# Can B keep the exit sharp and remember the arm?

**2a · Level-indexed repair v0.1.** A dates a comparison by its receipt from P. U and W share their last doors before that entrance. Given those reports, B can have used the exit E, the arm L to U or the arm R to W. At reference entrances 82–136, the [twelve openings](README.md) give **3, 12, 10 and 30** entrances with allowed sets E, LE, ER and LER. Each set has uniform choices given the reports. The [replay](calibration.py) checks those counts and the three changes of drive.

Give B a candidate detector. Can its reader separate E from both arms, see the same conditional entropy on all drives, and guess the arm on a fresh fair pair? **Absolute entropy can distinguish a pure quantum memory from every finite classical register with a sharp exit.** A guess rate alone can miss this distinction.

## What the detector must supply

Use [the same encoding](CALIBRATION.md) on each drive and each neighbour report. Each door selects a fixed distribution or density matrix. $S_J$ is the entropy in nats of the full register for a uniform choice from $J$. Use Shannon entropy for a classical register and von Neumann entropy for a quantum memory. The [records](calibration.py) give the door mixtures. All detector responses and the calibration of register entropy remain hypotheses. A particular measurement of a quantum memory can have a different output entropy.

First assume the exit is sharp. The register reveals E versus either arm without error. This requires disjoint supports classically and orthogonal supports in the quantum case. Write $x=S_E$, $y_L=S_L$, $y_R=S_R$, $z=S_{LR}$, $b=\log 2$, and $h$ for binary entropy. Splitting the spectrum into exit and arm blocks gives
$$
 S_{LE}=b+(x+y_L)/2,\quad S_{ER}=b+(x+y_R)/2,\quad
 S_{LER}=h(1/3)+x/3+2z/3.
$$

## The smallest conditional entropy across drives

By the [three settings](CALIBRATION.md), equal conditional entropy $C$ across the reference, four and nine sweeps forces $S_{LE}=S_{ER}=S_{LER}$. The fourth drive tests the prediction. Put $y=y_L=y_R$, $\Delta=3/55$ and $t=3(b-h(1/3))/2$. Then
$$
 z=t+x/4+3y/4,\qquad C=(1-\Delta)b+[(1+\Delta)x+(1-\Delta)y]/2 .
$$

**Quantum minimum.** $C=(1-\Delta)b$ lies between 0.65533915 and 0.65533916. Equality forces all three outputs pure. The two arm vectors have absolute overlap $s$ with $h((1-s)/2)=t$, since the equal mixture has nonzero eigenvalues $(1\pm s)/2$. These vectors with a separate exit attain the minimum. The [optimal fair guess](CALIBRATION.md) succeeds with probability between 0.62818 and 0.62819.

**Classical minimum.** Let $p$ solve $h(p)+4p b=4t$ on $(0,1/2)$ and put $y_*=h(p)$. The sharp lower bound is
$$
 C\ \ge\ (1-\Delta)(b+y_*/2)\ \in\ (0.74982822,0.74982823).
$$

We use one observation about two classical arms. Suppose both entropies are at most $h(p)$ with $0<p<1/2$ and $z<h((1-p)/2)$. Each arm has a symbol of mass at least $1-p$. Indeed, if the largest mass is $m$, entropy is at least $-\log m$, so $m>1/2$. Grouping all other symbols together proves the claim. If those symbols of largest mass differ, every mixture atom has mass at most $(1+p)/2$, contradicting the bound on $z$ by the same argument.

Thus the arms have a common symbol of mass at least $1-p$ each. Their total variation distance $d$ is at most $p$. Also
$$
 z-(y_L+y_R)/2\le d b .
$$
The left side is the information the register gives about a fair arm. Split off the pointwise minimum of the two laws, of mass $1-d$. Even telling the reader which part was used leaves no arm information on the common part and at most $b$ on the rest.

Suppose $C$ is at most the proposed classical minimum. Then $x+y\le y_*$ and $z\le t+3y_*/4<h((1-p)/2)$. Hence $t+x/4-y/4\le p b$, forcing $y\ge y_*+x$. Equality requires $x=0$, $y=y_*$ and $d=p$. It is attained by an exit on its own symbol and arms $(1-p,p,0)$ and $(1-p,0,p)$ on three other symbols. Their best fair guess succeeds with probability $(1+p)/2$ between 0.52523 and 0.52524, by choosing the more likely arm for each symbol.

## A sharp tolerance on just one drive

At the reference alone, measure all three absolute entropies and set
$$
 \epsilon=\max_{J\in\{LE,ER,LER\}} |S_J-b|.
$$
For every sharp-exit classical register,
$$
 \epsilon\ge \epsilon_* = h(r)/2 \in (0.02273316,0.02273317),
 \qquad 7h(r)+4r b=4t,\qquad 0<r<1/2 .
$$
The pure memory above gives zero. This test needs no equality across drives.

Indeed, assume $\epsilon\le\epsilon_*$. Each arm entropy is at most $2\epsilon-x$. Also $|z+x/2-t|\le 3\epsilon/2$. Since $t+3\epsilon_*/2<h((1-r)/2)$, the common symbol argument gives $z\le 2\epsilon-x+r b$. Combining bounds gives $t\le 7\epsilon/2+r b-x/2$, forcing $\epsilon=\epsilon_*$ and $x=0$. The same three arm symbols with $r$ replacing $p$ attain $S_{LE}=S_{ER}=b+\epsilon_*$ and $S_{LER}=b-\epsilon_*$.

**Imperfect exit.** Allow a classical reader error at most $q\le 1/2$ on E versus arm in each of the three groups. The block formulas overestimate each entropy by the conditional entropy of the exit flag given the register. This is at most $h(q)$ since the guess and the error bit recover the flag. The preceding proof therefore gives $\epsilon+h(q)\ge\epsilon_*$. Use upper error bounds for $q$ and each entropy deviation, including calibration uncertainty. For example $q\le0.001$ and all deviations at most 0.014 nats would exclude this classical model.

## Hold out a fair arm choice

Ask the reader to guess L versus R from the register alone, withholding the entrance and both neighbour reports. Supply independent fair trials and check the guesses against B's book. This choice and the optimal readout require independent justification.

* **A deterministic exit.** With exact equality across drives and a sharp exit on one symbol, $x=0$ and $y\le z\le 4t$ by concavity. Applying the common symbol argument with $h(u)=4t$ and $0<u<1/2$ gives classical success at most $(1+u)/2<0.55341$.
* **A noisy exit.** Sharp separation by itself allows the pure memory's guess rate. Set $d=\sqrt{1-s^2}$. Use two classical arm symbols with probabilities $((1+d)/2,(1-d)/2)$ on L and reversed on R. Then $z=b$. Give E two symbols reserved for exit with entropy $x=4b-4t-3h((1-d)/2)$, between 0.45305 and 0.45306 nats. This realizes equality across drives and the same optimal success, with a larger absolute $C$.

Run `python3 -IBS discrimination.py` for rational bounds and `python3 -IBS calibration.py` for the door counts. These comparisons test detector hypotheses. The repair books establish neither the detector nor the identification of its entropy with the gravity premise.
