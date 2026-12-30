# A photon can return on every recorded cycle

**For any positive target mass, elastic photon scattering can reproduce the finite sequence of outgoing directions and return counts.** Take the target initially at rest. Supply each encounter with a photon of the same lab energy $E>0$ along $+z$. Prescribe any finite sequence of unit outgoing directions, including the return and both side directions on either [measured work ruler](../bearings/README.md). This construction tests momenta; the timing and continued encounters with a recoiling target are separate conditions.

Use $c=1$ and metric $(+---)$. Given the target momentum $P$, incident momentum $k=E(1,\hat z)$ and chosen outgoing direction $n'=(1,\hat d)$, the unique returned or side energy is

$$e'=\frac{P\cdot k}{(P+k)\cdot n'},\qquad P'=P+k-e'n'.$$

Both dot products are positive. The equation gives $P'^2=M^2$, and $P'\cdot n'=(P+k)\cdot n'>0$ selects the future mass shell. Repeat for all 12,288 incidences. The target’s $P^0-P_z$ budget drops by $e'(1-\hat d_z)$ at each encounter and stays positive. The emitted energies can vary across cycles.

At the first exact reversal, $e'=EM/(M+2E)$. As an illustration, a **supplied** 511 keV beam gives about 170.33 keV for an electron-mass target and 506.10 keV for a muon-mass target using the [measured mass ratio](README.md). At encounter $j$, $P^0\le M+(j-1)E$ and $P^0-|\mathbf p|=M^2/(P^0+|\mathbf p|)$. Thus $e'\ge EM^2/[4(M+(j-1)E)(M+jE)]$. A single threshold of **0.0008 eV** would count every return in either example, even at the final incidence.

To exclude the isolated electron-mass account using the returns alone, independently establish $2\sum e'_{\rm back}\ge Mc^2$. For 4,096 exact reversals and $Mc^2=511$ keV this requires a mean of at least **62.3779296875 eV**. The repeated paid job has yet to supply that radiative calibration. [Return-work measurement](../../returned_energy/README.md)
