# Reliability of a transfer score

A transfer score can be read only with the conditions under which it was made. The package keeps them together:

1. the quantity that is measured;
2. the donors of each split;
3. a calibration fitted on the calibration split only;
4. selective risk at stated coverage points;
5. checksums of the source values.

The interface takes an expression representation or saved embeddings of a frozen foundation model. Before a readout is fitted, the alignment helper checks the label and donor counts and the donors of the split. If they do not match, it returns `NOT_COMPARABLE` and no score. The example tables hold six configurations of scGPT, Geneformer, CellPLM, UCE and scFoundation.
