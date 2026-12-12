# A separate writer can measure the missing capacity

**How many messages can a neighbour send through the contact while the ordinary source is operating?** A writer outside the serviced pair places a circulation on a different face. The receiver sees a single 15-bit signed electric reading. As the entropy of the ordinary reading grows, the maximum communication rate falls by exactly the same amount. Neither end of this test needs the history of the ordinary source.

[Writer and rate calculation](channel.py) · [Readings](readings.json) · [Checks](test_channel.py) · [Finite inequalities](Capacity.lean) · [Original contact](../budget/ONE.md) · [Matched material comparison](../total/read.py)

## One separated writer and the same outside observer

Use release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. The contacts are archived. The source preparations and communication trials are calculations on those contacts. Add 1360240000 to each short address. Use the [original and matched preparations](../total/readings.json) on 1572 toward 1575 with the same dilution, voltage mixtures and service decisions. Keep the same c5 fluctuations. At one matched field advance 1594 records the contact toward 1595, whose sign is reciprocal. Use $Y=\lfloor204E\rfloor\bmod32768$, in the orientation of 1594. The pitch, source and detector were known when choosing the writer.

Install a stationary support on **every** copy including blanks. Put a lower single at 1221, a colour single at each of its three neighbours 1223, 1229, 1266 and keep the other sender sites upper singles. The gradient of the potential $-1$ at 1221 and zero elsewhere supplies exactly those charges. It has zero circulation and vanishes on the source and receiver. The sender shares no address with them. The passive copies therefore have exactly the earlier receiver distribution. This instrument adds stocks and work elsewhere.

With the field parked, make the following six booked exchanges on face 77341 in path order, then undo the second through fifth in reverse order.

$$1229\to1226\to1273\to1278\to1266\to1221\to1229.$$

All labels return. [The native swap replay](channel.py) checks a unit circulation with both signs by reversing the entire ten-operation sequence. The writer and receiver border face 77339 of area $114/6=19$ on the field chart. The writer shares one contact with it. The [face step](../../../../../SPEC.md#declared-construction) sends a shift $1/(9\cdot19)=1/171$ to the receiver in the positive order. Its first arrival has the same gain on every ordinary preparation. Halving the field step quarters this shift.

## The alphabet and what it costs

Each circulation moves the receiver by $68/57$ bins. Whole-bin translations first occur at 57 turns. For a message $m$ from $-4096$ to $4095$ use $57|m|$ turns of the corresponding sign before the free advance. The shift is $68m$. Since $\gcd(68,32768)=4$, the messages realize exactly all multiples of four. The finite group, its size and the restriction to whole-bin translations belong to this apparatus.

* The largest letter needs 233,472 turns or 2,334,720 booked exchanges. One may pad shorter programs with an exchange and its inverse. The replay checks each sign once and uses additivity thereafter. These are represented bookings.
* The completed circulation of $n$ turns costs $6n^2/36$ in the field quadratic above the stationary preparation, by orthogonality to the gradient. It also has zero product with the actual source shift on a separate contact. The largest added work is **9,084,862,464**. This calculation covers the field at launch. It omits intermediate controller costs.
* Only the message settings and the receiver's own next reading enter the inference. No intermediate information is sent to the receiver. An independent program and fresh noise on every use are supplied. Rates below are in nats per use. A duration for the full acquisition would require calibrating all the bookings.

## Capacity from actual messages

Write $P$ for the ordinary distribution of $Y$ with the writer quiet, $R=Y\bmod4$ and $Z=Y+68m\bmod32768$. The law of $Z$ given the message is a translation of $P$. A uniform input produces an output uniform within each residue, $Q(z)=P(R=z\bmod4)/8192$. Every input distribution preserves the residue probabilities. Hence the maximum mutual information is

$$
 C=\max_{p(m)} I(m;Z)=\log8192+H(R)-H(Y).
$$

[Lean](Capacity.lean) checks the entropy upper bound at fixed residue masses, equality from the column permutations and cancellation of the frozen score slopes. The group calculation supplies those permutations. Output entropy conditional on a message is constant because each row is a permutation. The rate is attained by the same fixed uniform input in every trial.

This has an operational interpretation with independent copies. Draw each letter of each codeword uniformly. Decode a unique word if its sum of log ratios $\log[P(z-68m)/Q(z)]$ exceeds $n(C-\delta)$ over $n$ uses. On the transmitted word those scores have mean $C$ and finite variance $V$. For an unrelated word the exponential of the sum has mean one. Thus with $M$ words the mean error is at most $V/(n\delta^2)+(M-1)e^{-n(C-\delta)}$. Conversely the mutual information of any block is at most $nC$ by subadditivity and conditional independence. For uniform messages and error $p_e$, recording the error flag and the message on error gives $(1-p_e)\log M\le nC+\log2$. This proves the asymptotic capacity for this finite channel. With strictly positive noise every letter can give every output, so the zero-error rate vanishes.

## Removing the source labels

On each active voltage the ordinary transfer shifts the receiver by $-1/3$, exactly **−68 bins**. Transfer or parking therefore gives the same residue law at fixed voltage. The voltage frequencies are held fixed. Consequently

$$
 H(Y)+C=\log8192+H(R)\quad\text{is constant throughout the family}.
$$

The receiver can estimate capacity from fresh labelled **messages** by reconstructing the translated output histograms and the uniform output. Source tags, including the choice between parking and service, are unavailable. This comparison optimizes over usable signals. The [history score](../budget/NOTE.md) instead assigns probabilities to preparation labels. Its upper bound is saturated at a particular mixture. The throughput identity holds even away from that mixture.

With the [same derivative convention](../blank/NOTE.md), $C'=-H(Y)'$ exactly. Thus $-(5s/2)C'$ predicts the field-work slope to within $0.0001$ for the tested directions and receiver blank variance $3<s<11$. The two comparisons at illustrative variance 8 give

| Cross direction | Work slope | Capacity in nats | Capacity slope | Rate slope using only equiprobable $m=\pm1$ |
|---|---:|---:|---:|---:|
| Original | $35/816$ | 2.620416889 | −0.0021445575 | −0.00002937139 |
| Matched | $25/1224$ | 2.620416403 | −0.0010212168 | −0.00001398610 |

The last column is an achievable rate for a restricted pilot. It shows the sensitivity to launch resources. The [tests](test_channel.py) also average the shifted receiver distributions by successive doublings, differentiate their entropies on opposite mixtures and break residue conservation by changing one shift on a nonuniform control.

## A comparison without a chosen detector range

The sensitivity to a short range suggests an independent check using the **unwrapped** signed quadrature $Y_*$ from the [Gaussian comparison](../blank/NOTE.md). Keep the same writer, now admitting all consecutive circulation counts $0,\ldots,M-1$. One turn shifts the record by $a=1/171$. Write $Y_*=aQ_*+R_*$ with integer $Q_*$ and $0\le R_*<a$. Transfer shifts $Y_*$ by $-57a$, so again the law of $R_*$ is fixed. Let $C_M$ be the maximum mutual information for one use of this instrument.

For a chosen input $X$ independent of the preparation,
$$
 I(X;Y_*+aX)=H(X+Q_*\mid R_*)-H(Q_*\mid R_*).
$$
The first entropy is at least $\log M$ for uniform input by conditioning further on $Q_*$. For any input, compare the output integer to a trial distribution proportional to $\exp[-d(k)/T]$, where $d$ is distance to the integer interval $[0,M-1]$. Its normalizer is $M+2/(e^{1/T}-1)\le M+2T$, and $d(X+Q_*)\le |Q_*|$. Since $s\le11$ and all shifts have magnitude below one, $\mathbb E|Q_*|\le1+171\sqrt{12}<600$. Nonnegative relative entropy therefore gives
$$
 0\le C_M-\log M+H(Q_*\mid R_*)\le 2T/M+600/T.
$$
Take $T=\sqrt{300M}$. The finite remainder vanishes uniformly. Thus the **difference of limiting offsets** between two preparations equals minus the change in differential entropy of $Y_*$, since $h(Y_*)=h(R_*)+H(Q_*\mid R_*)$. Its derivative has the same calibrated interpretation as the continuous score estimate. This argument differentiates the limiting expression only. It removes a detector range by taking a growing alphabet, with unbounded launch work. The absolute communication capacity itself diverges. A finite boundary area cannot be inferred from this unconstrained maximum.

## Which part can represent an area?

The neighbours on 1573→1594, 1594→1595 and 1595→1592 can compare readings. The two middle holders are neutral and degree two. On this charge sector the divergence equations force all three oriented readings equal, including the fluctuations. All three contacts also have identical incident face rows. Thus even two disjoint receiver pairs at the ends give the capacity of a single contact when read together. Counting three independent boundary letters would triple the result incorrectly.

Refining the pitch by any integer factor $k$ and multiplying the number of bins by $k$ preserves the equality for the same messages, now using residue modulo $4k$. The entropy gain across refinements is a conditional entropy. In contrast, **shrinking the range** at fixed pitch by keeping only the low 12 or 10 bits gives matched slopes −0.0010046879 and −0.0000000836 at variance 8. The transfer law and first arrival stay the same. Equal precision does not fix the range, and different capacities can describe the same physical contact.

The fixed choices here are an observer partition, signed aperture, clock comparison, transmission alphabet and detector. They supply a measured information rate. No proper volume has been surveyed. The [tile theorem](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TileCapacity.lean) requires a calibration of distinguishable alternatives with independent spatial area and volume. In particular the vanishing-error capacity above cannot simply replace a log count of exactly distinguishable words. A physical use of [fixed-volume stationarity](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) still needs a regional capacity law at matched proper volume and an explanation of the relevant spatial weights and transmission resources.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.capacity
d=$(printf %s "$m" | tr . /)
python3 -B -m "$m.channel" | diff - "$d/readings.json"
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Capacity.lean")
~~~
