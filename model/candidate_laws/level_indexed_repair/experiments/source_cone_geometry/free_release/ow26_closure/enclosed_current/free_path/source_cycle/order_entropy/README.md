# Two observers measure a change in correlation at fixed funding

Observer 0 reads its prior issue count modulo nine. Observer 7 admits one grant and records the door of its first outgoing payment. If 0 always spends its own grant after 7's flight, its opening record determines 7's answer. If an independent fair choice decides which observer pays first, the two records together gain **half a bit of Shannon entropy**. Each observer's individual distribution stays exactly the same. Their mutual information falls by half a bit. This holds on both hand seeds and both receiver service orders. The first-door reading ends at the first issue after 7's own grant. [Registered experiment](PLAN.md)

Every exposure pays one grant each at 0 and 7, with each flight settling before the next admission. At each of the six starting phases, the two orders return identical total issue counts through **each door**, matching working receipts and clock counts, and identical final stocks and next doors. Both grants eventually drain. The complete notebook entries can retain their different order. The books carry ordinary issue/receipt words with no source or order tag. Observer 0's phase reading comes from its own journal before either grant. The comparison pairs it with 7's journal from the same prepared exposure. A further delivery of these two readings to one local recipient was outside this acquisition. [Matched native exposures](books.json.gz) · [Previously measured six-phase cycle](../README.md)

| Station 7's reading | Seed 1477, joint entropy gain | Seed 2026, joint entropy gain |
|---|---:|---:|
| First outgoing door after its own grant | 1/2 bit | 1/2 bit |
| All its local words during its isolated probe release | 2/3 bit | 1/2 bit |

Uniform starting phases and independent ordering are supplied ensemble choices. Write $q$ for the probability that 0 pays first, $P$ for 0's opening phase and $Y$ for 7's reading. Each phase has a fixed outcome for each order. At $m$ of the six phases the two outcomes differ. Uniform phase gives the same marginal outcome frequencies for each order. Consequently

$$
H(P,Y;q)=\ln 6+\tfrac{m}{6}\big[-q\ln q-(1-q)\ln(1-q)\big].
$$

For the first outgoing door $m=3$ on each seed. At $q=1/3$, the joint entropy therefore increases at rate $(\ln 2)/2$ nats per unit $q$. Any proposed area reading computed solely from the final capacities or total directed purchases has the **same distribution for every $q$**, since each phase has identical values in the two orders. Its mean area slope is zero. A candidate identification of this joint entropy with the entire regional entropy and such a reading with boundary area gives a fixed-volume stationarity residual $|S'+\eta A'|=(\ln2)/2$ per unit $q$, for any area weight $\eta$. It fails every tolerance strictly below that value. If the selected record really supplies the full regional entropy, proper volume is fixed and stationarity is exact with $\eta>0$, observers would instead require $A'=-(\ln2)/(2\eta)$. [Regional entropy and area premises in the gravity theorem](../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean)

Holding this four-station aperture and payment budget fixed establishes a control on the work apparatus. The proper-volume comparison, identification of the complete regional journal algebra, independent area reading and connection to excess gravity remain open. The two-observer mutual information has the opposite signed slope from the joint entropy, so a proposed source must specify which quantity enters its physical balance.

Run `python3 -IBS read.py` for the independent signed-word, count and entropy checks. In the simulator environment `python3 -IB acquire.py` repeats all 48 native two-grant exposures byte for byte. [Native acquisition](acquire.py) · [Exact reader](read.py)
