[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20148225.svg)](https://doi.org/10.5281/zenodo.20148225)
# Per-Image Decorrelation Efficiency of the BT.601 Fixed Transform

**Measured Against KLT Ceiling Across the Kodak Lossless True Color Image Suite**

Baetzel, J. (2026b)

> **Part 2 of the Kodak Inter-Channel Redundancy Series** — measures BT.601 performance against the per-image KLT baselines established in [Statistical Characterization of Inter-Channel Redundancy Structure](https://github.com/PearsonZero/kodak-pcd0992-statistical-characterization).

-----

## Research status — December 2026

This repository preserves the historical May 2026 records. The manuscript, the 24 per-image PDFs and JSONs, and `suite_summary.json` are unchanged. The reproduction script has been renamed with its contents byte-identical. This README and `docs/methodology.md` have been corrected, and a read-only verification script has been added. See [CORRECTIONS.md](CORRECTIONS.md).

Cb–Cr carries the largest residual in 21 of 24 images (previously stated as 23). The manuscript's per-channel PSNR means, MSE ratio, channel-ordering statement and blue-independence statement are corrected. The 4:2:0 results are the PSNR of a chroma-subsampling reconstruction pipeline, not a JPEG encode. The residual correlations are measured; a downstream coding loss was not measured.

-----

This repository contains a per-image measurement of how much inter-channel decorrelation the JPEG color transform (full-range YCbCr with BT.601-derived coefficients) achieves, relative to the per-image KLT, across all 24 images in the Kodak Lossless True Color Image Suite.

**Key result:** BT.601 YCbCr removes a mean of 55.4% of the inter-channel correlation (Avg |r|) that the per-image KLT removes entirely. The residual is structured: the two chroma channels Cb and Cr remain the most correlated pair in 21 of 24 images, with mean |r| = 0.616.

## Key Findings

|Metric                           |Value                            |
|---------------------------------|---------------------------------|
|Mean decorrelation efficiency (per-image mean)|55.4%               |
|Efficiency computed from suite-mean correlations|56.2%             |
|Efficiency range across images   |31.5% – 82.3%                    |
|Mean RGB Avg \|r\|               |0.848                            |
|Mean YCbCr residual Avg \|r\|    |0.372                            |
|Mean Cb–Cr residual \|r\|        |0.616                            |
|Cb–Cr residual \|r\| range       |0.299 – 0.934                    |
|Cb–Cr is the largest residual in |21 of 24 images                  |
|4:2:0 PSNR mean                  |43.90 dB                         |
|4:2:0 PSNR range                 |39.91 – 47.91 dB (8.00 dB spread; 6.31× MSE ratio)|

Efficiency is the relative reduction in Avg |r| from RGB to YCbCr; the KLT reduces Avg |r| to zero. The first two rows are different aggregations: the mean of the 24 per-image efficiencies, and the efficiency of the suite-mean correlations. The exceptions to Cb–Cr dominance are kodim05 and kodim06 (Y–Cb) and kodim12 (Y–Cr). Within these 24 images, 4:2:0 PSNR shows a modest negative association with Paper I blue independence (Pearson r = −0.36, Spearman ρ = −0.26).

**See the data:** [kodim01](PDF%20and%20JSON/kodim01_gap_analysis.pdf) (near suite mean — Cb–Cr: 0.660, PSNR: 45.07 dB) · [kodim14](PDF%20and%20JSON/kodim14_gap_analysis.pdf) (lowest PSNR — Cb–Cr: 0.630, PSNR: 39.91 dB)

## What’s in This Repo

```
/
├── README.md
├── CORRECTIONS.md
├── baetzel_2026_bt601_decorrelation_gap.pdf    ← Full paper
├── paper2_bt601_decorrelation_gap.py           ← Historical reproduction script
├── docs/
│   └── methodology.md
├── scripts/
│   ├── verify_records.py                        ← Read-only archived-record verification
│   ├── test_verify_records.py                   ← Failure-case tests
│   └── historical_manifest.sha256               ← SHA-256 of the 51 historical files
└── PDF and JSON/
    ├── suite_summary.json                       ← Aggregate metrics
    ├── kodim01_gap_analysis.json                ← Per-image data (×24)
    ├── kodim01_gap_analysis.pdf                 ← Per-image data sheet (×24)
    ├── ...
    ├── kodim24_gap_analysis.json
    └── kodim24_gap_analysis.pdf
```

Each per-image JSON contains RGB channel statistics, the PCA decomposition (agreeing with canonical Paper I within its published precision), YCbCr channel statistics, YCbCr residual correlations, and 4:2:0 chroma-subsampling PSNR (overall and per channel). The JSON field `decorrelation_gap` is the absolute residual Avg |r|. Efficiency, the relative remaining gap (100 − efficiency), the Cb–Cr summary and per-channel means are derived from the stored fields.

## Verifying the Archived Records

```
git clone https://github.com/PearsonZero/kodak-pcd0992-bt601-decorrelation-gap
cd kodak-pcd0992-bt601-decorrelation-gap
python3 scripts/verify_records.py
```

`verify_records.py` needs only the Python 3 standard library and is read-only. It requires the complete population and a manifest of exactly the 51 historical files, and checks:

- **RGB correlations.** The three archived RGB correlations are reconstructed from the archived RGB covariance as Σ_ij / √(Σ_ii Σ_jj).
- **Covariance reconstruction.** For each image, the YCbCr covariance A Σ Aᵀ is formed from the archived RGB covariance and the BT.601 matrix. The three residual correlations and YCbCr standard deviations it implies must match the archived values. All 72 correlations match, with a largest observed deviation of 9.0×10⁻⁷. The acceptance tolerance is the stored precision propagated through the calculation (CORRECTIONS.md §9).
- **Internal consistency.** Avg |r|, YCbCr means, RGB standard deviations, eigenpairs, variance explained, condition number, eigenvalue ratios, blue independence, dominant channel, tier, and overall PSNR against the mean of the three channel MSEs.
- **Suite summary.** The numerical summary statistics in `suite_summary.json` (the suite means, minima and maxima of RGB Avg |r|, residual Avg |r| and overall PSNR, the image count, and each tier's membership, count, mean residual, residual range and mean PSNR) are recomputed from the per-image records.
- **Documentation.** The Key Findings table above and the CORRECTIONS.md tables are read and compared with the records.

This verifies the archived records. It does not read the Kodak images and is not a pixel-level reproduction. Each run writes its report to a new folder under `verification_output/`, or to a new or empty folder given with `--output`. Any failure exits with status 1. `python3 scripts/test_verify_records.py` runs the failure cases on temporary copies.

## Recomputing from the Images

`paper2_bt601_decorrelation_gap.py` is the historical script, kept unchanged. It computes the quantities above from the Kodak PNGs, writing them in its own schema and file names, which differ from the archived records (CORRECTIONS.md §8). It skips missing images, overwrites files in its output folder, and converts the reconstruction to uint8 by truncation.

Requirements: Python 3.8+, NumPy, Pillow.

```
pip install numpy Pillow
python paper2_bt601_decorrelation_gap.py --input-dir ./kodak_images --output-dir ./paper2_rerun_new
```

Download all 24 Kodak PNGs from [r0k.us/graphics/kodak/](http://r0k.us/graphics/kodak/) into `./kodak_images` first, and give `--output-dir` a new, empty folder outside `PDF and JSON/`. Computations are deterministic up to floating-point precision for a given NumPy build.

The transform is the full-range JPEG/JFIF YCbCr with BT.601-derived coefficients, applied in floating point:

```
Y  =  0.299    R + 0.587    G + 0.114    B
Cb = −0.168736 R − 0.331264 G + 0.5      B + 128
Cr =  0.5      R − 0.418688 G − 0.081312 B + 128
```

The 4:2:0 simulation averages each 2×2 block of Cb and Cr, upsamples by nearest-neighbor repetition, applies the inverse transform, clips to [0, 255], converts to uint8 and computes PSNR against the original. The PSNR therefore reflects this whole reconstruction pipeline, including the inverse transform and uint8 conversion. No DCT, DCT-coefficient quantization or entropy coding is applied.

## Related Work

**Baseline paper:** Baetzel, J. (2026a). *Statistical Characterization of Inter-Channel Redundancy Structure in the Kodak Lossless True Color Image Suite.* Per-Image Principal Component Decomposition of PCD0992. Provides the per-image KLT baselines, dimensionality tiers and blue channel independence values used here.

**This paper** measures what BT.601 achieves against those baselines and documents the structure of the residual correlation.

## References

1. Wallace, G.K. “The JPEG still picture compression standard.” *IEEE Transactions on Consumer Electronics* 38(1), 1992.
1. ITU-R Recommendation BT.601, 1982.
1. Watanabe, S. “Karhunen–Loève Expansion and Factor Analysis.” pp. 635–660, 1965.
1. Baetzel, J. (2026a). “Statistical Characterization of Inter-Channel Redundancy Structure in the Kodak Lossless True Color Image Suite.”
1. Gershikov, E. and Porat, M. “Does decorrelation really improve color image compression?” *ICSTSC*, 2005.
1. Gershikov, E., Lavi-Burlak, E. and Porat, M. “Correlation-based approach to color image compression.” *Signal Processing: Image Communication* 22, pp. 719–733, 2007.

## Citation

```
Baetzel, J. (2026b). Per-Image Decorrelation Efficiency of the BT.601
Fixed Transform Measured Against KLT Ceiling Across the Kodak Lossless
True Color Image Suite. Residual Correlation Structure and Chroma
Subsampling Cost in PCD0992.
```

## License

Statistical analysis and data sheets by Jasmine Baetzel (2026). Benchmark images from the Kodak Lossless True Color Image Suite (PCD0992), released by Eastman Kodak Company for unrestricted usage.
