# A2 analysis tables (dev)

Verdict: **NOT A STUDY RESULT (dev)**

Coverage withheld (protocol 10.1 step 3 / 10.2 interim look / STOPPED-FEASIBILITY).


## Availability, integrity, runtime

| k | R | ok=0 | ABORT | TIMEOUT | SW unavail | wrong basin | near tie | RNG unchanged | covImpl | wallMvp mean | wallWb mean | wallCov mean | >900 s |
| --: | --: | --: | --: | --: | --: | --: | --: | --- | --- | --: | --: | --: | --- |
| 1 | 50 | 0 | 0 | 0 | 0 | 0 | 0 | True | [1] | 4.43 | 2.04 | 0.04 | [] |
| 2 | 50 | 0 | 0 | 0 | 0 | 0 | 0 | True | [1] | 0.27 | 0.18 | 0.00 | [] |
| 3 | 50 | 0 | 0 | 0 | 0 | 0 | 0 | True | [1] | 0.47 | 0.26 | 0.00 | [] |
| 4 | 50 | 0 | 0 | 0 | 0 | 0 | 0 | True | [1] | 3.81 | 1.78 | 0.04 | [] |
| 5 | 50 | 0 | 0 | 0 | 0 | 0 | 0 | True | [1] | 6.10 | 2.76 | 0.07 | [] |
| 6 | 50 | 0 | 0 | 0 | 0 | 0 | 0 | True | [1] | 3.45 | 1.59 | 0.04 | [] |
| 7 | 50 | 0 | 0 | 0 | 0 | 0 | 0 | True | [1] | 3.43 | 1.63 | 0.03 | [] |
| 8 | 50 | 0 | 0 | 0 | 0 | 0 | 0 | True | [1] | 3.49 | 1.87 | 0.04 | [] |
| 9 | 50 | 0 | 0 | 0 | 0 | 0 | 0 | True | [1] | 2.87 | 1.34 | 0.03 | [] |
| 10 | 50 | 0 | 0 | 0 | 0 | 0 | 0 | True | [1] | 2.76 | 1.42 | 0.03 | [] |

## Runtime against the 72 h cap (protocol 11.2)

Elapsed wall time from the first job to the end of the last: 0.67 h (summed job time 0.67 h); cap 72.0 h; over the cap: False. the cap is enforced at the interim look only; an overrun after it is reported and does not change the verdict (11.2).

Interim projection rule: projected total hours = 41.5 h x (observed wall seconds per replication of the k = 1 block-1 job, from runlog.csv, harness overhead included) / 12.3 s; 41.5 h = protocol 11.2's 43 h total minus 1.5 h of A2-dev, 12.3 s = 11.2's per-replication estimate at T = 3000. A harness reading of 11.2 (the protocol states no formula); the projection is compared with the 72 h cap.

Interim projection rule review: Accepted by the independent P3 re-review as a faithful reading of protocol 11.2, without a protocol revision: projected hours = 41.5 h x observed s per replication of k = 1 / 12.3 s, against the 72 h cap; feasible iff the observed time is at most 21.3 s per replication.

Integrity log entries: 0
