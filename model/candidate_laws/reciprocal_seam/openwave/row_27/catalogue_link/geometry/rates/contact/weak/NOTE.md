# Does a smaller delivery still reach the two receivers?

**Yes, through the charged contact.** Across all the weak pulses and all later free ages the first returned component per unit of stored work lies between $5.26\times10^{-11}/171$ and $5.30\times10^{-11}/171$. For the three earlier 722-unit ages the same gain stays below $4.52\times10^{-11}/171$. A response proportional to work at low energy can arise entirely from this material interaction.

[Enclosures](read.py) · [Intervals](readings.json) · [Check](test_return.py) · [Three encounters](../NOTE.md) · [Correction on each trial](../../residual/NOTE.md) · [Work calibration](../../../../../../row_26/catalogue_source/stress/total/retained/ledger/pump/restriction/weak/NOTE.md)

Use release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. These are follow-up calculations on archived contacts. Repeat the weak two-rim delivery and matched blank independently for the source, local and exterior instruments. The random sign and three possible delays are hidden from each receiver. Phase-lock the three contacts 1360241573 to 1360241594 as in the parent experiment. Reverse the pilot on 77347. The two receivers are 1360241374 and 1360241312.

For work $0<W\le 1/27$, write $x'=(x+y)/3$ and $F_{ij}=\mathbb E\cos((i x+j x')/54)$. Put
$$
 R_{ij}=\frac{9(i^2+j^2+4ij/3)}{10\cdot54^2}.
$$
The signed three-delay ensemble fixes the mean square of this angle to $2WR_{ij}$. Its maximum square is $4WR_{ij}$ by Cauchy–Schwarz on $5x^2+(y-x)^2=18W$. Thus
$$
 R_{ij}(1-WR_{ij}/3)\le (1-F_{ij})/W\le R_{ij}.
$$
This follows by keeping the quadratic term of cosine with its fourth-order remainder. Substitute these intervals directly into the three-encounter calculation, using the blank bounds for all completions. The **drop** in the second exchange probability per unit work lies between 38.50 and 38.57 parts per million. The first returned field component is the change in pilot-odd local write divided by 171. At eight waits the component is between $1.56$ and $1.58$ times $10^{-17}$ above the blank. The receipt reports this component in units of $10^{-18}$, and the local probability drop in units of $10^{-12}$. These are calculated means, far below a one-count trial.

This is a check on source identity through an independently priced contact. With the contact absent the confined mode changes neither receiver's free record. With it present the measured order on each trial accounts for the pilot dependence. The sign of a displayed turn still requires bearing calibration. Establishing a gravitational delay or clock change together with bending requires the physical signal and geometry in the [six-frame comparison](../../../six/NOTE.md).

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates.contact.weak
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -m "$m.read" --full --verify
~~~
