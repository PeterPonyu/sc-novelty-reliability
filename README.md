# sc-novelty-reliability

Code and records of the article:

> Fu Z<sup>#,*</sup>, Pu X<sup>#</sup>, Yu K<sup>#</sup>, Wang J<sup>*</sup>, Wang S<sup>*</sup>. *A reliability contract for zero-shot novel-cell-type scoring across single-cell atlases*. Array 33 (2027) 101521. [doi:10.1016/j.array.2026.101521](https://doi.org/10.1016/j.array.2026.101521)

The study withholds one cell type at a time from lung, liver and adult-heart atlases and scores its cells as novel. Each result keeps its atlas, the withheld type, the roles of the donors, the calibration and the acceptance rule.

The median AUROC of the 37 withheld types is 0.740. The medians are 0.777 in lung, 0.425 in liver and 0.911 in adult heart. In lung, five scores are compared on 120 tasks from four donors. At a threshold calibrated to retain 80% of known cells, the scaled maximum probability retains a median of 81.7% of the held-out known cells and accepts 58.4% of the targets. The contract reports both numbers beside the AUROC, so that a user sees what a threshold does.

## Reproduce the results

Download [the archive of version 0.2.0](https://github.com/PeterPonyu/sc-novelty-reliability/releases/download/v0.2.0/numerical-reproduction-v0.2.0.zip) (72 MB), which includes the saved predictions, and extract it into a new folder. Run there:

```bash
python tools/verify_prediction_results.py --scores-only
python tools/analyse_evidence.py
python tools/rank_shift_stress.py
python tools/make_figures.py
```

For the figure layout of the article, first apply [the patch](revision/figure-readability.patch) with `patch -p1 < figure-readability.patch`. The [revision folder](revision/) holds the same code and records without the saved predictions; [its text file](revision/README.txt) lists the software and the input of a new fit.

## Python package

```bash
python -m pip install -e '.[test]'
python -m pytest -q
```

`alignment_contract` checks label and donor counts and split roles. `metadata_sequence_contract` checks the order of labels and donors. `expected_calibration_error` and `risk_coverage_curve` summarise binary scores.

## Data, citation and licence

Expression matrices and model weights are available from their providers. Please cite the article. The code and records are archived at [doi:10.5281/zenodo.23436000](https://doi.org/10.5281/zenodo.23436000).

The code is under the MIT License; the documentation and example tables are under CC BY 4.0.
