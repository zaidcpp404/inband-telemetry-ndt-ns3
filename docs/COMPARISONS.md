# Comparisons fixed before the main runs

Written 23 December 2026, before any run of studies 1 to 7. Changes made after the runs start are listed at the end with their date and reason. Every result is reported, whichever way it falls.

## What was already known
- The earlier work (fluid engine, and ns-3 with the old model) suggested most of the hypotheses below. They are not blind predictions.
- While the new program was tested, about 300 runs of the new model were made, nearly all on NSFNET A, most at 2 samples/s and s = 0.1 or 0.03, with seeds 7 to 9007. They showed load raising the routing cost at both scales (10 of 10 seeds) and both late and lost samples lowering fidelity.
- The main runs use new seeds, 10001 to 10030. The only earlier use of them was a trial of the run script (276 runs, one of every kind, into a temporary folder). It checked only that the runs finish; the results were not looked at.

## The model
ns-3.49, program `src/ndt.cc` with `--model=2`. Four networks (NSFNET A and B, Abilene, GEANT2), 100 devices in three tiers, capacity scales s = 1, 0.3, 0.1, 0.03, and 0.5, 1, 2, 5, 10 samples/s. Runs last 60 s, of which the first 20 s are warm-up.

New in this model, compared with release 2.4.0:
1. Each device samples at its own random phase.
2. Production packets measure the queueing delay of each backbone link they cross. The router where they leave the backbone averages these per link and adds them to the next telemetry sample that passes it. A dropped sample takes its link delays with it. The measurement adds no bytes to production packets.
3. In LOAD, a dropped sample reaches the twin with everything it would have carried, so loss counts as staleness for both consumers.
4. Age and fidelity are read every 10 ms.

## Conditions
| Name | Telemetry bytes in the queues | Samples late | Samples lost |
|---|---|---|---|
| FREE | no | no | no |
| LOAD | yes | no | no |
| LATE | yes | yes | no: a dropped sample arrives after the wait of a full queue |
| IN | yes | yes | yes |
| PROBE | 2 bytes per sample | only the delay that production causes | almost never |
| IN_FZ, FREE_FZ | as IN and FREE, with routing frozen at the split FREE reaches at 2 samples/s | | |

Effects on the routing cost J (harm is positive):
- load = LOAD - FREE
- lateness = LATE - LOAD, loss = IN - LATE, staleness = IN - LOAD = lateness + loss
- closure = (IN - FREE) - (IN_FZ - FREE_FZ)

On fidelity F, harm is the drop. F is the same in LOAD and FREE by construction, so telemetry can harm monitoring only through staleness. The paper will say this and not present it as a finding. What is measured is the size of the harm, how it splits into late and lost samples, and how much of it telemetry's own bytes cause (IN against PROBE).

## Measures
- **J** = D + 20 L + 2e-9 P: mean delay of delivered production packets (s), share of packets lost, telemetry bytes/s. Packets sent after the warm-up count.
- **J_D** = D + D99, without loss.
- **U_k**: share of tier k's packets lost or delivered after the deadline. **J_MC** = (3 U_H + 2 U_I + U_C) / 6.
- **F**, **age**, share of time over the age limit, telemetry delay d, share of samples lost, kappa = tau d.
- **Skill**: as F, but against the deviation from the long-run mean, so a constant estimate scores 0.

With 1,500-byte packets, one packet needs 85 ms to cross the access link at s = 0.03, so nearly every healthcare and industry packet misses its deadline with or without telemetry. U_k and J_MC are therefore used at s >= 0.1 with 1,500 bytes, and at all scales with 256 bytes. The values at s = 0.03 are still reported.

## Statistics
Seeds are paired. Each cell (scale, rate) gets an exact or normal-approximation Wilcoxon signed-rank test, two-sided, with Holm correction over the 20 cells of one network and one effect, at 0.05. Means come with 95% bootstrap intervals over seeds. "Below capacity" means the 17 cells in which the healthcare access link is under 100% load. With 10 seeds, a cell that is not significant is not evidence of no effect.

## Hypotheses and what counts against them
| | Hypothesis | Supported if | Counts against it |
|---|---|---|---|
| H1 | Load is the main cause of the routing harm | On all four networks, the mean load harm below capacity exceeds the mean staleness harm (interval of the difference above 0), and load raises J in more than half of the 17 cells | Fails on any network: the claim is limited to the networks where it holds. Fails on two or more: it is dropped as a headline |
| H2 | Staleness harms monitoring | F drops in at least 15 of 20 cells on all four networks | Fewer cells on any network |
| H3 | kappa orders the monitoring harm | Spearman correlation of at least 0.8 on all networks, and a positive partial correlation given scale and rate | If the partial correlation is not significant, kappa is presented only as the network's share of the age |
| H3b | Lost samples matter where kappa is small | The loss part of the F harm exceeds the late part in most cells with kappa < 0.1 | The late part is larger |
| H4 | Closing the loop does not amplify the harm in general | Closure is significantly positive in at most 3 of 20 cells on every network | More than 3 on any network: the paper says that it depends on the network |
| H5 | Production priority protects routing at the expense of monitoring | Against FIFO with per-class buffers, the in-band J falls and the F loss grows, both significantly in more cells than the reverse | Either part fails |
| H6 | Rates per tier meet the guarantees with fewer bytes than one rate | On at least one scale, the cheapest feasible rate vector sends fewer bytes than the cheapest feasible uniform rate | No saving, or nothing feasible |
| H7 | Telemetry does not always beat no telemetry, and anchoring helps where it loses | At least one network and scale where the best default rate costs more than the information-free twin, and anchoring lowers that gap | Telemetry always wins, or anchoring does not help |
| H8 | Sampling on error eases the trade-off | Against the periodic rate with the nearest bytes, lower F loss at no higher J | Otherwise |

A guarantee of tier k holds if in-band telemetry adds at most one percentage point to U_k over FREE and the age limit is exceeded in at most 1% of the time.

For H4, the closure effect is also split into (LOAD - FREE) - (IN_FZ - FREE_FZ), the part due to routing around the load, and IN - LOAD, the staleness effect. This holds exactly because frozen routing ignores the twin.

## Studies
| | Study | Runs |
|---|---|---|
| 1 | Decomposition, 7 conditions, 4 networks, 30 seeds, 1,500-byte packets | 16,800 |
| 2 | Same with 256-byte packets, 5 conditions, 10 seeds | 4,000 |
| 3 | Queues: production first (per-class and shared buffers), telemetry first, shaper, latest sample | 8,400 |
| 4 | 27 rate vectors under FIFO and production priority | 9,720 |
| 5 | Estimators, anchored controller, information-free twin, oracle | 8,160 |
| 6 | Single changes on NSFNET A: controller step (3), buffers (2), sample size / 8, all devices sampling at once, old link rule, 120 s runs, twin at the edge router, one central twin | 6,600 |
| 7 | Sampling on error (3 thresholds); more traffic at fixed capacity (3 levels) | 1,530 |
| | Total | 55,210 |

In study 7 the sender learns at once whether its sample arrived, which favours sampling on error.

Study 6 asks of each change whether H1 and H2 still hold on NSFNET A. Any that does not is named in the main text.

## Changes after the start
23 December 2026, after the runs. No comparison was changed. Two clarifications:
- H1 did not say which packet size decides. It is reported for both.
- Added, and marked exploratory: J_D and J_MC for the runs of study 6 (`results/exploratory_study6_deadlines.txt`).
