# Reproducing the manuscript displays

The plotting scripts read the archived source estimates and scores in `figure_source/data/`. The table scripts check the scores against individual source fractions. Run the following from the repository root with the OmitSource environment activated.

```sh
python -m pip install -r reproduction/requirements.txt
python reproduction/figure_source/make_tables.py
python reproduction/figure_source/simulation1_detail.py
python reproduction/figure_source/make_figures.py
python reproduction/figure_source/sourceid_figures.py
```

The output is six main figures and five supplementary figures in PDF and editable SVG in `reproduction/figures/`, and eight LaTeX tables in `reproduction/tables/`. These commands rebuild the displays from the deposited estimates. They do not rerun the four methods from sequencing reads.

| Study | What the files contain | Original data |
| --- | --- | --- |
| Specimen and habitat mixtures, Figures 2–4 | Per-source estimates and true fractions in `source_fractions.csv.gz`, sink-level errors in `target_scores.csv.gz`, and habitat labels and omissions in `habitat_design.json`. | [Earth Microbiome Project release 1](https://earthmicrobiome.org/data-and-code/) |
| Lake Lanier, Figure 5 | Bottle-level cell fractions and estimates in `source_fractions.csv`, errors in `results_31_bottles.csv`, and the comparison of penalty settings in `lake_penalty_sweep.csv`. | [SourceApp supplementary workbook](https://doi.org/10.1021/acs.est.5c03603.s002) |
| Indoor surfaces, Figure 6 | Source fractions in `all_source_estimates.csv`, swab-level family abundances in `indoor_surface_families.csv`, and minimum unexplained fractions in `indoor_abundance_checks.csv`. | [SourceTracker data release](https://github.com/danknights/sourcetracker/tree/b912180ff6505c0a7acd2f0c7ac88a05aa7d82ab/data) |

Figure 1 is a schematic. For Figure 4 the reported fits use a fixed penalty of 1,000 with one reference specimen per habitat and reference-based selection with two to ten. For Figure 5 the paper reports fits with the penalty that minimized whole-mixture MAE on the 31 Lake Lanier bottles with sewage withheld. These details matter when comparing a fresh run of the default estimator with the manuscript.
