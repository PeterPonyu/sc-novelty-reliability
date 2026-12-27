SC NOVELTY RELIABILITY 0.2.0

Analysis code and records of the article "A reliability contract for zero-shot
novel-cell-type scoring across single-cell atlases".

The saved predictions are in numerical-reproduction-v0.2.0.zip on the page of
version 0.2.0. Extract it into a new folder and run the commands there.

Recount the saved predictions
  python tools/verify_prediction_results.py --scores-only
Make the tables and figures
  python tools/analyse_evidence.py
  python tools/rank_shift_stress.py
  python tools/make_figures.py
Figure layout of the article (before make_figures.py)
  patch -p1 < figure-readability.patch

New fits from the lung data (GSE130148; the script checks the SHA-256 of the file)
  python tools/reproduce_pulmonary.py --input /path/to/GSE130148_LungHmDev.h5ad --output /path/to/new-folder
Add --limit-fit-groups 1 for a short run. The output folder must be new.

Software: numpy, scipy, pandas, scikit-learn, anndata, scanpy and matplotlib;
Inkscape and pikepdf for joining the vector panels. The versions are in
experiments/SC31/input_inventory.json. The figures were drawn with Arial.

In the records, ${SOURCE_ROOT} stands for the folder of the input files.

The lung analysis uses four donors: 72 fits, 11 controls of the training labels,
120 tasks, five scores, 3,000 operating points, 18,000 prevalence calculations
and 840 score shifts. Tasks share donors and cells. The liver, heart and
frozen-representation results are read from saved records.

Archive: https://doi.org/10.5281/zenodo.23436000
