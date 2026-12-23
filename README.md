# What in-band telemetry costs a network digital twin

Code and data for the manuscript *What In-Band Telemetry Costs a Network Digital Twin: Separating Load
from Late and Lost Samples* by Z. H. Berjis, S. Y. Ameen and M. H. AL Jammas, in preparation for the
*Journal of Network and Systems Management*.

In-band telemetry can do harm in two ways: its bytes delay the production traffic, and its samples reach
the twin late or not at all. This study separates the two in packet-level simulation with ns-3. It runs
the same network with telemetry that takes no capacity (`FREE`), telemetry that takes capacity but
arrives on time (`LOAD`), telemetry that arrives late but is never lost (`LATE`), and real in-band
telemetry (`IN`). The archive holds the program, the scenarios, all 55,210 runs of the seven studies,
1,200 later runs for one exploratory check, and the scripts that make the tables and data figures of the
paper.

## Results in short

The hypotheses, and what would count against each, were written down before the main runs
([docs/COMPARISONS_as_fixed.md](docs/COMPARISONS_as_fixed.md)). They were not registered publicly, and
earlier work had suggested most of them.

| | Hypothesis | Outcome |
|---|---|---|
| H1 | Load, not staleness, is the main cause of the added routing cost | **Partly.** Holds on four networks with 1,500-byte packets, fails on all four with 256-byte packets |
| H2 | Staleness lowers the twin's fidelity | **Holds** in all 20 cells, on all networks, with both packet sizes |
| H3 | κ (sampling rate × telemetry delay) orders the loss of fidelity | **Holds** |
| H3b | Where κ < 0.1, lost samples cost more fidelity than late ones | **Fails** on three networks, holds on Abilene |
| H4 | Closing the control loop does not amplify the harm in general | **Fails** on NSFNET B and GÉANT2, holds on NSFNET A and Abilene |
| H5 | Serving production first helps routing and hurts monitoring | **Holds** if each class has its own buffer; fails for routing with a shared buffer |
| H6 | Class-specific rates meet the guarantees with fewer bytes than one rate | **Not supported** |
| H7 | Telemetry can cost more than it gains, and anchoring the controller helps there | **Holds** |
| H8 | Sampling on error eases the trade-off | **Mixed**: better in 3 of 12 settings |

Load raises the delay and the deadline misses of production traffic on every network and with both packet
sizes. These two measures were defined beforehand, but the decision to put them first in the paper was made
after the result for H1 was known.

Most of the added delay arises on slow links. The added delay cost is 1 to 5 ms at full capacity and about
a second at the smallest one, whose three cells supply 72% to 77% of the averages in the paper. Load is
the main cause without them too.

## Contents

| Path | What it holds |
|---|---|
| `src/ndt.cc` | the ns-3.49 program; the paper uses `--model=2` |
| `scenarios/` | the four networks, plus variants with the twin at the edge router or at one central router |
| `results/study1.csv` to `study7.csv` | one row per run |
| `results/cells_study*.csv`, `summary_study*.txt` | effects with intervals and tests for each cell; summaries |
| `results/text_numbers.txt` | numbers quoted in the text that are in no table |
| `results/exploratory_study6_deadlines.txt` | an analysis added after the results were known |
| `results/exploratory_estimator_window.csv`, `.txt` | 1,200 runs, added in version 1.1.0, that show why lost samples can look better than late ones |
| `results/START.txt` | SHA-256 fingerprints of the program, scenarios, comparisons and scripts at the start, and of the runs at the end |
| `docs/COMPARISONS_as_fixed.md` | the comparisons exactly as they stood when the runs started |
| `docs/COMPARISONS.md` | the same file with two clarifications added after the runs |
| `paper/tables/`, `paper/figures/` | the tables and data figures as the scripts write them |

| Study | What it varies | Runs |
|---|---|---|
| 1 | seven conditions, four networks, 30 seeds, 1,500-byte packets | 16,800 |
| 2 | five conditions, 10 seeds, 256-byte packets | 4,000 |
| 3 | queue disciplines | 8,400 |
| 4 | class-specific sampling rates | 9,720 |
| 5 | estimators and controllers | 8,160 |
| 6 | eleven single changes to the model | 6,600 |
| 7 | sampling on error; more production traffic | 1,530 |

## Repeat the analysis

This needs only Python and takes about a minute. The scripts overwrite the files in `results/` and `paper/`
with the same content.

```bash
pip install -r requirements.txt
python tools/analyze.py          # cell tables; prints the summaries
python tools/make_figures.py     # tables and data figures of the paper
python tools/text_numbers.py     # numbers quoted in the text
python tools/estimator_window.py # the exploratory check of the estimator
```

## Repeat the runs

Copy `src/ndt.cc` to `scratch/fbts-ndt-v3/fbts-ndt-v3.cc` in an ns-3.49 source tree and build it there:

```bash
./ns3 configure --build-profile=optimized
./ns3 build scratch/fbts-ndt-v3/fbts-ndt-v3
```

With `BINARY` standing for the program built in `build/scratch/fbts-ndt-v3/`:

```bash
python tools/test_model.py BINARY          # 26 checks of the program's options
python tools/repeat_runs.py BINARY 14      # repeats random runs; every column must match
python tools/estimator_window.py BINARY      # repeats the 1,200 runs of the exploratory check
python tools/run_studies.py BINARY all --count   # number of runs and expected time
python tools/run_studies.py BINARY all     # all runs, about 7 hours with 7 jobs on an Apple laptop
```

An interrupted study continues where it stopped. The archived runs were made on macOS with an Apple
processor. Other platforms were not tested and may differ in the last digits.

`tools/make_scenario.py` writes the scenario files from the network data.

## Changes

- **1.1.0**: adds the exploratory check of the twin's estimator (`tools/estimator_window.py` and its 1,200
  runs) and the numbers quoted in the revised text. The program, the scenarios, the seven studies, the
  tables and the figures are unchanged.
- **1.0.0**: first release.

## Earlier version

An earlier study of the same question used a flow-level simulator and a different telemetry model. Its code
and data (version 2.4.0) are archived at
[10.5281/zenodo.25561909](https://doi.org/10.5281/zenodo.25561909). Some of its results differ from the ones
here. This study replaces it and uses none of its results.

`src/ndt.cc` grew out of the ns-3 program in that archive. With its default options (`--model=1`) it
still repeats those ns-3 runs, which `tools/check_records.py BINARY PATH_TO_THAT_ARCHIVE` tests. Comments
in the program about the fluid engine, `FLUID_MAPPING.md`, run R1 or Online Resource sections refer to that
earlier work.

## Use of AI

The program, the scripts and this documentation were written with Claude, a large language model by
Anthropic, on the instructions of the first author.

## License

MIT, see `LICENSE`. ns-3 is a separate project with its own license and is not included.
