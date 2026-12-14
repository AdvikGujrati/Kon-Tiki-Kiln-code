# The decline rule: pseudocode

Inputs, one reading per second: `x_raw[t]` (TC1, °C).
Constants: `MED_W = 3`, `MEAN_W = 3`, `THETA = 0.15`, `T_REF = 33.25`, `REFRACT = 48`.

```
state:  peak      <- -infinity     # running maximum of the smoothed signal
        last_alert <- -infinity    # time of the last alert

each second t:
    s <- mean( median( x_raw[t-2 .. t] ) over the last 3 medians )     # causal: uses only t and earlier
    if t is the first sample: peak <- s

    # 1. the running maximum is ALWAYS updated, including during the refractory interval
    if s > peak:  peak <- s

    # 2. decline as a fraction of the distance from the running maximum down to the reference
    denom <- peak - T_REF
    decline <- (peak - s) / denom            # only evaluated when denom > 0

    # 3. alert only if the decline is big enough AND the refractory interval has elapsed
    if denom > 0 and decline >= THETA and (t - last_alert) >= REFRACT:
        raise ALERT at time t
        last_alert <- t
        peak <- s                             # the maximum restarts from the current value
```

## What the refractory interval does (reviewer item 4)

* It runs from the **alert**, not from the artisan's addition.
* While it is running the rule keeps tracking the maximum (step 1) but cannot alert.
  If the temperature has already fallen by the threshold when the interval ends, the alert fires at once.
* Because the interval starts at the alert, an alert that fires a few seconds after one addition can still be
  blocking when the next addition happens 49 s later. This happens once in the data (Burn 3, addition at 291 s:
  last alert 266 s, the alert that would have matched fell at 290 s). It is why recall falls from 96.6 % to 95.8 %.

## Scoring (identical for every method in the paper)

* An alert matches an addition if they are within ±W seconds. Matching is one-to-one, taking candidate pairs in
  order of increasing separation (earlier addition wins ties).
* recall = matched / additions. precision = matched / alerts. F1 = harmonic mean.
* Primary definition (pre-specified in v13): every alert in the **whole log** counts. An alert with no recorded
  addition within ±W s is a false alert, wherever it falls, including during quenching.
* Secondary definition (v12): scoring stops at the final addition + W s. This assumes the operator switches the
  device off at the last layer.
* `Δt = t_addition − t_alert`. Δt < 0 means the alert came after the addition.

## Nested leave-one-burn-out (reviewer item 1), per fold

1. Training burns = the other seven. Held-out burn = the one being scored.
2. REFRACT = (shortest interval between consecutive additions in the training burns) − 1 s.
3. W = largest multiple of 5 s not above (shortest training interval − 1) / 2.
4. T_REF = median over the training burns that start cold (< 100 °C) of the lowest TC1 value in their first 10 s.
5. THETA = the value in 2.0 %…40.0 % (step 0.5 %) with the highest pooled F1 on the seven training burns,
   scored with 2–4 above and the same scoring definition (ties go to the smaller value).
6. Score the held-out burn once with those four values. Nothing from the held-out burn is used in 2–5.
