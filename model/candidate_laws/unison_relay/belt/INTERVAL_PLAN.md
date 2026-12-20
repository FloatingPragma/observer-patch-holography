# A duration with both launch phases hidden

20 December 2026. Written after the [two-bit test](MAIL_PLAN.md)
and before the new runs. Use the same instrument and code except
for the two launch times. The first experiment assumed shared
windows. Here each transmitter independently draws its first
burst start $5+p$ with $p=-1,0,1$ uniform. Its second starts 95 or
97 of its own origin writes later, chosen by an independent fair
bit. An active write uses the local modular reference period
$\pi/(6\ln 3)$. Withhold both remote choices. This randomizes
the transmitter's schedule. The conversion from the local origin
write count to seconds or proper time remains open.

## 1 · Preparation

Use all n=115 through 162 with independent streams, q as in the
[previous preparation](mail_runs.py). Draw both phases then both
intervals from stream 2. Four pulses each time, repeated every
four writes. Both local sequences act on the same L0 sphere,
with no source, phase or noise twins. Check the contacts and
replay to the last seal as before.

## 2a · Test

Keep the same [local channels and templates](mail.py) frozen,
including the receiver sample on closes 5–164 with one subsequent
opening midpoint. The decoder gets its own pulses from the local
words. Compare all six remote messages. For each proposed duration
sum the likelihoods with equal weights over the three unknown
phases. Choose the larger sum. Test each way with the one-sided
binomial tail at 1/2 below 0.005. Keep errors, joint successes
and counts by q. Score the inferred start also, reporting that
accuracy separately. Report the early-only negative control,
where the remote duration has yet to affect a single record and
must give equal likelihoods.

## 2b · Common clock comparison

Only after the decisions are fixed compare to the origins' shared
words. Given their actual durations, score also a systematic extra
or missing write at the second transmission, with the same
unknown start. These hypotheses shift the whole second burst,
keeping pulse widths and cadence fixed. Report likelihoods on
the 16 blank and 32 charged arms. Report changes both ways. Check
the constant 96-write rival. State whether the same sign of delay
can be attributed to the known electrical or timing response.
This is a timing sensitivity test. A physical redshift would
require a law of clock and signal propagation including both
bursts and the apparatus.
