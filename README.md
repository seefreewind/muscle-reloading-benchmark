# Benchmarking mouse reloading against reversed unloading in cross-species studies of skeletal muscle recovery

Yu Zhang, Yi Zha, Da Lin and Jinfei Zhuang

This repository contains the analysis and verification scripts and 18 aggregate supplementary tables. M1 represents the reversed mouse unloading contrast. M2 represents measured mouse reloading. Delta is the difference in Spearman correlations with a target response (M2 minus M1). A positive value favours reloading for that target. It does not measure functional recovery.

## Check the released data

Run `python3 check.py` in the repository root with Python 3.10 or later. This checks file hashes, reconstructs the two human contrasts from the endpoints of S2 and checks the shared-gene contrasts in S6. It uses only the standard library.

| Tables in results/ | Contents |
| --- | --- |
| S1–S3 | Simulation calibration, model weights and module contrasts |
| S4–S6 | Rodent targets, rabbit comparisons and the common gene set |
| S7–S8 | Gene and module statistics across four species |
| S9–S12 | Target differences, alternative mapping and modules, and resampled intervals |
| S13–S14 | Gene coverage and omitted genes |
| S15–S18 | Rabbit repair time contrasts, sensitivity and histology associations |

The later and early human cohorts use different gene sets. S6 restricts comparisons to 4,377 genes. S12 reports an additional resampling run.

## Replay from processed inputs

See [REPLAY.txt](REPLAY.txt) for dependencies, scope and limitations. Run `python3 check.py --prepare` to stage S4–S8. Supply the remaining files listed in [inputs.tsv](inputs.tsv) with matching hashes, then run `sh run_all.sh`. The public files alone cannot reproduce the full analysis. The input manifest documents the exact processed files, including saved draws. GEO downloads alone do not recreate them.

Source accessions in [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/) include GSE102284, GSE310344, GSE21496, GSE237099, GSE310849, GSE221331 and GSE186320. Rabbit histology comes from [PMC10203179](https://pmc.ncbi.nlm.nih.gov/articles/PMC10203179/), DataSheet5. Gene mapping used Ensembl release 116. Individual-level matrices and third-party source files are excluded.

## Citation and terms

Use CITATION.cff to cite the software. Code is licensed under [MIT](LICENSE). The authors' aggregate tables in results/ are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Credit all four authors, link to the version used and indicate any changes. Third-party sources retain their own terms.
