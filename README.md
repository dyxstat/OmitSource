# OmitSource

OmitSource estimates how much of a microbial community came from each sampled source and how much came from sources missing from the reference panel. When two habitats share taxa, reads from an unsampled habitat can be assigned to one that was sampled. OmitSource learns where those reads tend to go by tracing reference specimens whose origin is already known.

![OmitSource workflow. The full panel assigns sink reads to known sources and unknown. Withholding each source reveals the assignments the panel makes in its absence. OmitSource uses those assignments to estimate the sink composition.](assets/overview.png)

## How it works

1. **Trace the sink.** OmitSource fits the sink counts to individual reference specimens, then sums their assignments by source. Reads can also be assigned to unknown.
2. **Withhold each source.** OmitSource removes all specimens of one source and traces each of them against the remaining panel. It averages these assignments within each source, then gives each source equal weight in the overall omission response.
3. **Estimate the mixture.** The share recognized as unknown during withholding helps estimate the total missing contribution. The shares assigned to the other sources indicate how much of that contribution each may have received. OmitSource estimates all fractions together, requiring them to be nonnegative and sum to one.

## Installation

Download or clone this repository and open a terminal in the extracted folder. The estimator runs on a CPU with Python, NumPy and SciPy. We tested the commands below on macOS 26.7.3 (Apple silicon) with Python 3.12.16, NumPy 2.2.6 and SciPy 1.16.3.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Creating the environment and installing both dependencies took about 6 seconds with cached wheels on the test machine. A first installation also needs time to download the packages.

## Run the example

The example contains six reference specimens from three sources and one synthetic sink. Its last feature occurs only in the sink. Run the command from the repository root.

```sh
python run_omitsource.py examples/references.tsv examples/sinks.tsv
```

| Sink | Source | Estimated fraction |
| --- | --- | ---: |
| mixture_1 | A | 0.427855 |
| mixture_1 | B | 0.132945 |
| mixture_1 | C | 0.162496 |
| mixture_1 | Unknown | 0.276704 |

The command also reports the penalty selected from the references, which is 1 for this example. A typical run took about one second after the first import. The last decimals can vary across numerical libraries. [Expected TSV output](examples/expected.tsv)

## Use your own counts

Prepare two tab-separated files. Use one row per specimen or sink and raw integer counts in the feature columns. Every sample needs positive total depth.

| File | First columns | Remaining columns |
| --- | --- | --- |
| [Reference specimens](examples/references.tsv) | `specimen_id`, `source` | One column per taxonomic feature. Use a unique specimen ID and the same source label for replicates of a habitat. |
| [Sinks](examples/sinks.tsv) | `sink_id` | The same feature names. The program aligns columns by name and estimates each sink separately. |

To match the manuscript, sum taxa with an annotated family into that family before preparing the files. Keep each unresolved taxon as a distinct feature. Use the union of features in references and sinks, entering zero where a feature is absent. Supply at least two named sources and reserve `Unknown` for the aggregate missing contribution.

```sh
python run_omitsource.py references.tsv sinks.tsv > estimates.tsv
```

The output has one row per sink and source. Fractions are on a 0–1 scale. By default, OmitSource chooses among penalties of 1, 10, 100 and 1,000 using mixtures constructed from the reference specimens alone. Use `--penalty VALUE` to reproduce a fit with a recorded fixed setting. If withholding the references produces no measurable unknown assignment, the model cannot distinguish the missing fraction and reports an error.

### Python interface

The Python function takes **specimens in rows and features in columns**. The reference count matrix in the mathematical notation of the paper is its transpose. All arrays must already use the same feature order.

```python
from estimate import estimate

fit = estimate(reference_counts, source_labels, specimen_ids, sink_counts)
fractions = dict(zip(fit["labels"], fit["corrected"]))
```

The output includes the full-panel assignments (`initial`), the aggregated omission response (`omission_response`) and the selected `penalty`. All three fraction vectors follow the order of first appearance of the known sources, followed by `Unknown`.

## Reproduce the paper

**Indoor surface swab.** Run `python check_examples.py` to reproduce the Counter 3 estimate in Figure 6 at its recorded penalty of 10. This check reads the supplied counts for the swab and its 180 reference specimens. It compares the full-panel assignments, omission response and final fractions with the archived values. The estimated composition includes 34.326% skin and 63.897% unknown. These are fitted fractions for a field sample. A repeat run took about one second on the test machine. [SourceTracker data release](https://github.com/danknights/sourcetracker/tree/b912180ff6505c0a7acd2f0c7ac88a05aa7d82ab/data) · [Feature identities](examples/counter3_features.csv)

**Figures and tables.** The reproduction guide gives the commands and source data for all six main figures, five supplementary figures and eight supplementary tables. It also identifies the settings used for the reported habitat and lake comparisons. [Reproduction guide](reproduction/README.md)

## Citation and contact

Hanshu Rao and Yuxuan Du. *Learning from withheld sources to trace microbial origins with incomplete reference panels*. Department of Electrical Engineering, The University of Texas at San Antonio. Correspondence to Yuxuan Du at yuxuan.du@utsa.edu. [Software citation](CITATION.cff)

The OmitSource software is licensed under the MIT License. The original studies are credited in the reproduction guide for the data they contributed. [MIT License](LICENSE)
