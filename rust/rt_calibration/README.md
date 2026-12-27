# rt_calibration

Predicts when each library peptide elutes in a run, and how far around that time to search.

It takes the best matches from a first pass over the library, many of them wrong, and works out
which ones agree on a single curve from library to observed retention time.

Inspired by [Calib-RT](https://doi.org/10.1093/bioinformatics/btae417). The method has since
changed and no longer follows the paper.
