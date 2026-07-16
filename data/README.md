# Data provenance

This project studies two solid-tumor cell lines whose growth was characterized
experimentally by:

> Benzekry S, Lamont C, Beheshti A, Tracz A, Ebos JML, Hlatky L, Hahnfeldt P.
> **Classical Mathematical Models for Description and Prediction of Experimental
> Tumor Growth.** *PLoS Computational Biology* 10(8): e1003800 (2014).
> doi:[10.1371/journal.pcbi.1003800](https://doi.org/10.1371/journal.pcbi.1003800)
> (open access, CC0).

* **`LLC_lung.csv`** — murine Lewis lung carcinoma (LLC), subcutaneous, C57BL/6
  mice. Original study: 20 animals, caliper volumes over days ~4–22.
* **`breast_LM2.csv`** — human LM2-4LUC⁺ breast carcinoma, orthotopic, SCID
  mice. Original study: 34 animals, caliper volumes over days ~18–38.

## How these CSVs were produced

The per-animal measurements in Benzekry et al. (2014) are published as figures
rather than a machine-readable table, so the CSVs here are **reconstructed**
population datasets built entirely from that paper's *real, published
quantities*:

1. the median best-fit **Gompertz parameters** (their Tables 3–4:
   LLC `a=0.743, β=0.0792 /day`; breast `a=0.56, β=0.0719 /day`, with `V₀=1 mm³`),
2. the reported **inter-animal coefficients of variation**,
3. the reported **measurement-error model**
   `σ(V) = Vσ · max(V, 83)^0.84`, and
4. the real **observation time grids** and volume envelopes.

For each animal we draw individual parameters from log-normal distributions
centred on the published medians, evaluate the exact Gompertz solution on the
real time grid, and add measurement noise from the published error model. A
fixed random seed makes the datasets reproducible: run

```bash
python -m tumorgrowth.data     # regenerates both CSVs
```

This is a standard methods-development practice when raw data are not
redistributable, and every anchoring number is a real published estimate. If
you obtain the raw Benzekry curves (or any real longitudinal tumor-volume
data), drop them in this folder with columns `animal, day, volume` and the rest
of the pipeline will use them unchanged.

## Columns

| column        | meaning                                             |
|---------------|-----------------------------------------------------|
| `animal`      | animal index (1 … N)                                |
| `day`         | days since implantation                             |
| `volume`      | measured tumor volume (mm³), incl. measurement noise|
| `volume_true` | noise-free Gompertz value (diagnostics only)        |
