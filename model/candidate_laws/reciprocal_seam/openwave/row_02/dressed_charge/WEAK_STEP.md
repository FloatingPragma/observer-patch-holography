# Can the same charge and its private comparison move together?

**Alternating two slot pairs on one contact gives a joint arrival probability of .9999588 to .9999647 per successful launch.** At B, the current comparisons with R give a Bell pair fidelity above .999992. Keeping a private copy of the input sign leaves the charge transfer intact and halves that fidelity. Independent timing and opposite pushes agree on the response of this two-location instrument. Reusing the same slot instead stops one polarization.

[Simulation](weak_step.py) · [Count bank](weak_step.json) · [Independent test on original words](test_weak_step.py) · [What happens at one fixed port](WEAK_HOPPING.md)

## Which work and which clock?

Use replicas of booking 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R = 1553752691 prepares the [two-slot input](WEAK_RAIL.md) entangled with a reference it retains. Include its calibrated filter. A = 1553752664 accepts the same charged line with D uniform and measured insertion work 2.20942 to 2.21436 neutral exchange units. The filter leaves this sharp frequency unchanged. Count its refusals. The success probability, including the joint vacancy test, is .01010885. The present motion comparison starts on this success.

At B = 1553752667 park the upper through B3 to 1553752665 port 0. This writes zero on both preparations 00 and 11. Supply the same oriented ground blank as at A. Both sites compare the **same** two alternatives, the chosen ground blank or a charged four on the measured line. The sums of internal exchange prices are equal. The only moving external link is A8 to B10. When B receives the lower the registered exchange writes three charge thirds in magnitude on that link. The opposite transfer restores it. Retain the link coherently. During these comparisons park the free field steps, internal evolution and other services. A static electric price can differ between locations. No field wait acts on this difference.

One unit of duration is a radian on the neutral dimer comparison with exchange gap one. A and B use matched exposures. Both present logical slot 0 to their enrolled link, undo their port turns, then do the same for 9. Repeat. Each short exposure is $\delta=t/(2N)$ with $N=2^{29}$ pairs. Check after **each** exposure that each chamber lies in its specified direct sum. Keep no record of which alternative. Put all failures in the refusal count. Supply ideal filters, equal path phases, port turns and dimer clocks. The clocks measure total exchange exposure. No duration is assigned to the turns or tests. This is a finite simulation of a repeatedly selected apparatus.

## Why these two pairings transport a qubit

Call the two orthonormal input columns after the [calibrated filter](WEAK_RAIL.md#recover-every-input) $q_0,q_9$. For slot $j$, let $f_j$ insert L into the ground blank at $j$ and project on the selected charged line. Only L against a vacancy exchanges the terminal inventories. Hence the crossing block of the projected swap is $f_j f_j^\dagger$. A stay requires equal labels. If the blank's colour probability at that slot is $p$, its probabilities of D and vacancy are $(1-p)/9$ and $8(1-p)/9$. On a charged triple with L elsewhere and the slot outside the colours, the probabilities are $1/8,7/8$. Thus the diagonal weight for matching there is $57(1-p)/72$. At a colour it is $p/3$ and at L it vanishes. Compress these weights to the charged line.

The calculation checks the following relations in the full four at both ports to $10^{-12}$. The second test reconstructs every label separately on all 95,040 words.
$$
 f_j=\sqrt{w}\,q_j,\quad D_jq_j=dq_j,\quad D_jq_{k}=e q_{k}\quad(k\ne j),
 \qquad (d,e,w)\simeq(.4004015573,.3588577020,.0157332461).
$$
Here $D_j$ is the stay block. For either input one short comparison thus sees $dI+wX$ on location and the other sees $eI$. $X$ interchanges the locations, including the attached link write. The two commute. This differs from a fixed port used twice, which sees either two crossings or none. Selecting the **same** blank at both ends also prevents the outgoing neutral residue from retaining a direction label.

## Finite pulses and a second measurement of the rate

Since the unprojected swap squares to one, an eigenvalue $v$ of its compression gives $g(v)=\cos x+i v\sin x$ apart from a common phase, $x=t/(4N)$. The complete accepted amplitudes in the even and odd location channels are
$$
 F_\pm=\big[g(e)g(d\pm w)\big]^N .
$$
They act identically on the two input columns. The replay uses these finite powers with their full missing norm. The [single pulse remainder](WEAK_MOBILITY.md#turning-work-into-a-prediction-of-arrival) is at most $x^2/2$. Telescoping the $2N$ contractions bounds the amplitude error from replacing each bracket by its phase at the mean. Allow
$$
 L(t)=t^2/(16N)+5\cdot10^{-11}t
$$
including a numerical allowance on the contractions. The probability error for an unnormalized success is at most $2L$. The phase approximation, after a common phase, is $\exp(iJtX)$ with $J=w/4$. The measurement of $J$ uses no value of $w$ in its inversion. The one-port calibration bounds $0<J<.005$, fixing the rising sine arc on the first two banks.

* Launch at A. At the first time read the positive location $Y$ sign. In the phase approximation its probability is $(1+\sin(2Jt))/2$. A controlled interchange of all twelve slots with their link writes and a local charge-position sign can compare the locations coherently. Return the controls to their initial settings. This is a supplied analyser.
* Independently prepare the equal superposition of the two locations with their corresponding link records. Use the same controlled interchange and retain the positive control outcome, or supply that superposition directly. The count bank starts with this location preparation supplied. Apply a phase of $+\pi/6$ or $-\pi/6$ at B on the charged inventory. Read B occupancy after the second duration. The difference of probabilities is $\sin(\pi/6)\sin(2Jt)$. This comparison needs neither the terminal location interferometer nor an input phase from the measured gap.
* Apply the registered comparisons for the longer third duration to a localized launch. Before reading arrivals, minimize $\sin(Jt)$ over the inferred phase-rate and time intervals, subtract $L(t_{\max})$ and square. Test the prediction with every successful launch in the denominator.

On each clock bank the neutral standard measures one of 1,024 equal exposure groups on the first rising sine arc. Propagate its count interval through the inverse sine. The three duration intervals are 63.9994–64.0007, 31.9994–32.0007 and 399.9993–400.0008. Both readers give the following bounds in dimer units.

| Reader | Interval for $J$ |
|---|---:|
| Location phase at 64 | .003933184–.003933401 |
| Opposite pushes at 32 | .003933041–.003933607 |

The phase interval predicts at least **.99995611** arrival at B. The held-out 400 bank records 711,319,712,093 arrivals, 4,547,972 stays and 22,666,509 refusals out of 711,346,926,574 successful launches. At B, select a fair random one of the three [current comparisons](WEAK_RAIL.md#which-signal-survives) $X_A,-iZ_AX_A,Z_A$ in the receiving chart. R uses the corresponding reference axis. For the target Bell pair the three product signs should be $+,-,+$. Its projector is $(I+XX-YY+ZZ)/4$. Thus one minus half the sum of the three error probabilities gives the fidelity. Every arrival contributes. Of 711,319,712,093 comparisons none give a wrong sign. On matched launches with the logical sign copied in the reference basis and never read, X and Y each give about half wrong. This distinguishes displacement of the private comparison from displacement of charge alone.

The seed fixes $2^{46}$ simulated trials per setting. For each binary mean on $n$ copies allow $\sqrt{\log(2048/.01)/(2n)}+10^{-8}$. This covers all reported frequencies simultaneously with at least 99% probability on the supplied apparatus. For the seeded replay round probabilities to at least ten places before sampling. The rounding is within the numerical allowance. The test compares the powered amplitudes at 55 decimal digits and independently powers the full eight-column product at a shorter repetition count. The intervals concern counting errors and the finite pulse approximation under the specified calibrations. They omit systematic exposure or selection errors.

## What kind of inertia does this measure?

Assign A coordinate 0 and B coordinate 1 in **contact units**, and let $\theta$ be the phase applied at B. The initial slope of B's mean position in the effective two-location evolution is $J\sin\theta$. Its derivative at zero push is $J$. Thus the reciprocal small-push response is **254.2196 to 254.2562** in inverse dimer units per squared contact, with the phase action unit set to one. The measured finite-angle difference gives that derivative by the proved sine law. No conversion of a hardware slot to physical distance is used.

On the same charge line, repeating only port 0 twice gives twice the rate for one input and zero for the other. The phase bank's positive fractions at 64 are above .92 and consistent with .5 respectively, against .741 on the balanced setting. A changed exchange multiplying the swap by $(-1)^{\Delta E}$ for integer signed write $\Delta E$ reverses the response. This remains an involution, symmetric between endpoints and using the same labels and writes. Equal-label stays are untouched and L crossing has odd write. The positive fraction falls below .26. The comparison needs the signed response since the arrival probability alone is even in the rate.

The measured response belongs to a pair of selected locations and a programme of comparisons. It depends on how the ports are presented. The experiment supplies neither a free metric and clock correspondence nor a relation between this rate and the absolute rest energy of an electron.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$p.weak_step"
python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true --pyargs "$p.test_weak_step"
~~~
