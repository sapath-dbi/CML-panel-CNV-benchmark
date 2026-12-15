# CML panel CNV benchmark

Data, scoring code and figure code for the manuscript "Copy Number Variation Detection in Tumour-Only Targeted Sequencing of BCR::ABL1-Positive Leukaemia" (in preparation).

Twelve copy-number variant callers were run on four cell-line libraries of a targeted sequencing panel and scored against copy-number events from whole-genome sequencing of the same cell lines. This repository holds the caller outputs, the truth sets, the scoring and the code that builds every figure, table and number of the manuscript.

## Layout

| Path | Content |
|---|---|
| `RESULTS.xlsx` | all scores, pooled over the four libraries and per library |
| `metrics_by_tool_library.csv` | TP, FN and FP per caller and library, for all events, gains and losses |
| `metrics_pooled_by_tool.csv` | TP, FN and FP per caller summed over the four libraries, with precision, recall and F1 |
| `manuscript_numbers.tsv` | every number the manuscript quotes, with its source file |
| `INPUTS_SHA256SUMS` | checksums of the inputs |
| `MANIFEST.tsv` | checksums of the outputs |
| `DATA_SOURCES.tsv` | origin of every file |
| `truth/` | WGS truth events, SNP array events, panel design and annotation, and the scripts that built them |
| `tools/<caller>/` | for each caller: run scripts and settings, caller output (`raw/`), converter to the standard format (`convert.py`), scoring output (`benchmarking/`), run time and memory (`resources/`) |
| `caller_events/` | standard caller output, one file per caller and library with the columns `library`, `chrom`, `start`, `end` and `type` (gain or loss); GRCh38, 1-based, end inclusive |
| `scoring_truth/` | the truth set as scored |
| `caller_pairs/` | scoring of the 66 caller pairs |
| `sensitivity/` | sensitivity analyses |
| `simulation/` | in silico evaluation of backbone probes (Figure 6): scripts and results; the capture designs are made from the Twist CNV Backbone Spike-in BED files by `simulation/scripts/step2/s10_make_capture_designs.py` and are not included |
| `paper_figures/` | figure, table and document code (`code/`), figure values (`data/`), figures and tables |
| `manuscript/` | written by the build and not part of the repository: the figures-and-tables and supplementary Word documents and the supplementary tables workbook |
| `scripts/` | build, conversion and scoring scripts, the cnv-benchmark package, run scripts (`run/`) and the offline check (`verify/`) |

## Third-party code

| File in `scripts/run/pipeline/` | Source | License |
|---|---|---|
| `CNV-Z.jl`, `cnvz_default_filter.jl`, `header.txt` | CNV-Z, github.com/eol017/CNV-Z, commit 19b69bc | MIT, `CNV-Z_LICENSE` |
| `codex2_segment_targeted.R` | function `segment_targeted` of CODEX2, github.com/yuchaojiang/CODEX2, commit 6fb70da | GPL-2.0, `CODEX2_LICENSE` |
| `delly_human.hg38.excl.tsv` | hg38 exclusion regions of DELLY, github.com/dellytools/delly, release v1.2.6 | BSD-3-Clause, `DELLY_LICENSE` |

The DECoN code is not included; `DATA_SOURCES.tsv` says how to make the two DECoN scripts that the run scripts call.

## License

The authors' code is under the MIT License (`LICENSE`); the result tables, data files and figures are under CC BY 4.0 (`LICENSE-CC-BY-4.0`). Third-party files and the cnv-benchmark package keep their own license files.

## Requirements

Python 3.13 with the packages in `scripts/requirements.lock`, installed with `pip install -r scripts/requirements.lock`. On Windows, keep the folder at a short path such as `C:\src`, because some output paths are long. Docker and bash on Linux, macOS or WSL for the offline check, whose image build downloads `python:3.13-slim` and these packages.

## Rebuild

This copy leaves out the BED files and seven other files that list the capture targets, so neither command below runs on it.

```
python -B scripts/build.py
```

Rebuilds every output from the inputs and writes `MANIFEST.tsv`. Without the capture designs of the simulation, Figure 6 is kept as it is.

```
bash scripts/verify/verify.sh
```

Rebuilds the folder in a container without network access and compares the outputs with those of the folder.
