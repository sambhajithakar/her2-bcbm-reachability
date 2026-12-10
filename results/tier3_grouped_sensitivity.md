# Tier 3: duplicate-structure sensitivity analysis

Usable records 7795, of which 4011 carry a distinct InChIKey skeleton. 10 record(s) matching a query compound were withheld before any split. Under the stratified random split the manuscript reports, 62.3% of held-out records share a skeleton with a record in the training partition.

| split | logistic regression | untrained rule | difference (95% CI) |
|---|---|---|---|
| stratified random, as reported | 0.837 | 0.751 | +0.086 [+0.067, +0.103] |
| grouped by InChIKey skeleton | 0.849 | 0.791 | +0.058 [+0.041, +0.074] |

Grouped split: held-out n = 2400, BBB+ base rate 63.0%, zero skeleton overlap verified.
