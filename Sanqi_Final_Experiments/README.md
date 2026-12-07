# Sanqi Final Experiments

- GDCC contains the comparison workbook and report.
- Zeisel_Ablation contains all 12 completed ablation runs.
- TSCGI contains source auditing and published comparisons. Sanqi has 0 of 80 completed TSCGI runs.

SHA256SUMS.txt lists the checksums of the 18 full archive parts.

## Download the complete archive

Download the 18 parts from the [Sanqi Results release](https://github.com/19172786255/myq22/releases/tag/sanqi-results-v1). Save them in the same directory and concatenate in order.

```sh
cat Sanqi_Final_Experiments.zip.part* > Sanqi_Final_Experiments.zip
```

On Windows, open Command Prompt and use `copy /b` with filenames joined by `+`, ordered from part01 through part18.
