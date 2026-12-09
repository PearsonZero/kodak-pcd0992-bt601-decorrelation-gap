# Research corrections and clarification — December 9, 2026

This document corrects and clarifies the historical BT.601 Decorrelation Gap repository (Paper II). The manuscript (`baetzel_2026_bt601_decorrelation_gap.pdf`), the 24 per-image PDFs, the 24 per-image JSONs and `suite_summary.json` are unchanged. The reproduction script has been renamed with its contents byte-identical (§8). The archived May 2026 version remains available in Git history (commit `43b76ed`) and through its archival record (DOI 10.5281/zenodo.20148225). No archived measurement changes.

## 1. Principal findings

The supported findings are:

- BT.601 YCbCr reduces mean RGB Avg |r| from 0.848 to a residual of 0.372 across the 24 images.
- Mean per-image decorrelation efficiency is 55.4%, ranging from 31.5% (kodim06) to 82.3% (kodim22).
- The Cb–Cr pair carries the largest residual in 21 of 24 images, with mean |r| = 0.616 (range 0.299–0.934).
- The 4:2:0 subsampling simulation gives overall PSNR from 39.91 to 47.91 dB.

## 2. Errata

| # | Location | As published | Corrected |
|---|---|---|---|
| 1 | README Key Findings; manuscript §3.2 | Cb–Cr is the largest residual in 23 of 24 images | **21 of 24**; exceptions in §3 |
| 2 | Manuscript §3.4, per-channel PSNR means | G 48.42, R 43.79, B 41.93 dB | **G 48.46, R 43.94, B 42.06 dB** (§4) |
| 3 | Manuscript §3.4 | The 8.00 dB spread is "nearly four times" the MSE | A **6.31-fold** MSE ratio between the lowest- and highest-PSNR images |
| 4 | Manuscript §3.4 | Channel ordering G > R > B is consistent and "mirrors the BT.601 luminance weights exactly" | G is highest in 24 of 24 images; B exceeds R in 5 (§4). The ordering holds for the means |
| 5 | README, How to Reproduce | Coefficients −0.169, −0.331, −0.419, −0.081 | These were abbreviated approximations. The computation uses the precise matrix in §6 |
| 6 | Abstract, §3.4, Discussion, Conclusion | PSNR "tracks", "correlates with" and "depends on" blue independence | A modest negative association within the 24 images (§4) |

## 3. Largest residual pair

Cb–Cr has the largest absolute residual in 21 of 24 images. The exceptions:

| Image | Largest residual | \|Y–Cb\| | \|Y–Cr\| | \|Cb–Cr\| |
|---|---|---|---|---|
| kodim05 | Y–Cb | 0.385368 | 0.121895 | 0.299333 |
| kodim06 | Y–Cb | 0.850217 | 0.441289 | 0.715758 |
| kodim12 | Y–Cr | 0.100517 | 0.509158 | 0.439553 |

## 4. Per-channel PSNR, ordering and blue independence

Per-channel means are arithmetic means of the 24 archived per-image values:

| Channel | Manuscript | Mean of archived values |
|---|---|---|
| G | 48.42 dB | 48.4554 dB |
| R | 43.79 dB | 43.9425 dB |
| B | 41.93 dB | 42.0571 dB |

| Statistic | Archived records |
|---|---|
| G has the highest channel PSNR | 24 of 24 images |
| B exceeds R | 5 of 24 images (kodim01, kodim02, kodim04, kodim11, kodim15) |
| Pearson r, overall PSNR vs blue independence | −0.36 |
| Spearman ρ, overall PSNR vs blue independence | −0.26 |
| Lowest-to-highest PSNR spread | 8.00 dB; 6.31-fold MSE ratio |

Within these 24 images, overall PSNR shows a modest negative association with Paper I blue independence. It is not a predictive or causal relationship. For example, kodim24, at 3.8% blue independence, has the second-lowest PSNR (40.10 dB).

## 5. Terms

- **Absolute residual correlation** is the YCbCr Avg |r| = (|Y–Cb| + |Y–Cr| + |Cb–Cr|) / 3. The JSON field `decorrelation_gap` and `suite_summary.json` (mean 0.372) report this quantity.
- **Decorrelation efficiency** is the relative reduction in Avg |r|: (RGB Avg |r| − YCbCr Avg |r|) / RGB Avg |r| × 100.
- **Relative remaining gap** is 100 − efficiency. This is the "Gap %" in manuscript Tables 1 and 3 (mean 44.56%).
- **Two aggregations.** The mean of per-image efficiencies is 55.44%. The efficiency computed from the suite-mean correlations (0.848259 and 0.371950) is 56.15%. These are different statistics.
- **KLT reference.** The per-image KLT produces mutually uncorrelated principal components, so its residual Avg |r| is zero. "Percentage of the KLT optimum" therefore refers to linear decorrelation measured by Avg |r|. It does not refer to energy compaction or coding gain.
- **Measured and demonstrated.** The residual correlations are measured second-order dependences. Whether they cause a downstream coding loss in a given encoder was not measured. The claims of a "persistent inefficiency in every JPEG-family pipeline since 1992", and that quantization tables "assume statistical independence", are withdrawn.

## 6. Transform conventions

The computation uses the full-range JPEG/JFIF YCbCr transform with BT.601-derived coefficients, applied in floating point to gamma-encoded 8-bit RGB with no rounding or clipping before correlation:

```
Y  =  0.299    R + 0.587    G + 0.114    B
Cb = −0.168736 R − 0.331264 G + 0.5      B + 128
Cr =  0.5      R − 0.418688 G − 0.081312 B + 128
```

This is not the BT.601 studio-range encoding (Y 16–235, Cb/Cr 16–240). Correlations do not depend on the offsets. The script's inverse uses the coefficients 1.402, 0.344136, 0.714136 and 1.772. Their product with the forward matrix differs from the identity by at most 5.8×10⁻⁷.

## 7. The 4:2:0 simulation

Each PSNR value is the PSNR of the following 4:2:0 reconstruction pipeline, and so includes the effects of the inverse transform and the numerical conversion as well as chroma subsampling:

1. converts RGB to YCbCr with the matrix in §6
2. averages each 2×2 block of Cb and Cr
3. upsamples by nearest-neighbor repetition
4. applies the inverse transform
5. clips to [0, 255] and converts to uint8
6. computes PSNR against the original RGB, both overall and per channel

No DCT, DCT-coefficient quantization or entropy coding is applied, so this is not a JPEG encoding experiment. The uint8 conversion in step 5 is itself a quantization. The overall PSNR equals the PSNR of the mean of the three channel MSEs, which `scripts/verify_records.py` confirms for all 24 images.

## 8. Historical script

The script was published as `paper2_bt601_decorrelation_gap 2.py`. It is now `paper2_bt601_decorrelation_gap.py`, the name its usage line and the README already gave. The contents are byte-identical (Git blob `2d9bfde`).

The script is not the generator of the archived records:

- **File names.** It writes `{id}_bt601_gap.json` and `suite_bt601_gap_summary.json`, whereas the archived files are `{id}_gap_analysis.json` and `suite_summary.json`.
- **Schema.** Its schema (`baseline_context`, `bt601_analysis`, `efficiency_pct`, `gap_pct`, `blue_green_psnr_gap_dB`) differs from the archived one.
- **Derived values.** The archived records store no efficiency, relative gap, Cb–Cr summary, dominance count or channel means. The manuscript and README derive these values from the stored fields.

Behaviors to know before running it:

- **Incomplete population.** A missing image produces a warning and is skipped. The suite summary is still written from the remaining images, with a "/24" label.
- **Overwriting.** The output folder is created if needed and existing files with the same names are overwritten.
- **Truncation.** Reconstruction uses `np.clip(rgb, 0, 255).astype(np.uint8)`, which truncates toward zero rather than rounding. This adds a numerical error component that can affect the reported PSNR. The records do not establish whether the archived PSNR values were produced the same way.

The README gives reproduction instructions that use a new, separate output folder.

## 9. Verification

`scripts/verify_records.py` verifies the archived records without reading the Kodak images. Its principal check reconstructs the YCbCr covariance as A Σ Aᵀ from each archived RGB covariance Σ and the matrix A in §6. The three residual correlations and the YCbCr standard deviations implied by that covariance must match the archived values.

- **Acceptance tolerance.** Covariance entries are stored to four decimal places, so each is exact to ±5×10⁻⁵. The verifier propagates that half-unit through the correlation formula to first order, allows 5% for higher-order terms, and adds the stored correlations' own half-unit (5×10⁻⁷). The resulting approximate first-order tolerances reach 2.3×10⁻⁶.
- **Observed result.** On December 9, 2026, all 72 archived residual correlations matched their reconstruction. The largest observed deviation was 9.0×10⁻⁷.
- **RGB correlations.** The three archived RGB correlations are likewise reconstructed from Σ as Σ_ij / √(Σ_ii Σ_jj). All 72 match, with a largest observed deviation of 4.8×10⁻⁷ against first-order tolerances up to 7.3×10⁻⁷. Together the two checks link the archived RGB covariance, RGB correlations, transformed covariance and residual correlations.
- **What this establishes.** The identity Cov(AX) = A Σ Aᵀ is standard linear algebra. The result shows that every archived residual correlation is consistent with its archived covariance.

The verifier also requires the complete population and a manifest of exactly the 51 historical files. It checks SHA-256 integrity and, using tolerances propagated from the published precision in the same way, the following per-image fields: the RGB correlations against the RGB covariance (r_ij = Σ_ij / √(Σ_ii Σ_jj)), RGB and YCbCr Avg |r|, the `decorrelation_gap` block, RGB standard deviations, YCbCr means and standard deviations, eigenpairs, variance explained, condition number, eigenvalue ratios, blue independence, dominant channel, tier, and overall PSNR. Channel means, minima and maxima are not checked. In `suite_summary.json` it recomputes the suite means, minima and maxima of RGB Avg |r|, residual Avg |r| and overall PSNR, the image count, and each tier's membership, count, mean residual, residual range and mean PSNR. It also reads the README Key Findings table and the tables in §3–§4 of this document and compares them with the records. It writes only to a new or empty folder and exits with status 1 on any failure.

On December 9, 2026, it passed on the canonical files. `scripts/test_verify_records.py` confirmed that it fails as intended on temporary copies with missing, unexpected or modified files, manifest faults, malformed or altered records, an altered suite summary, and altered documentation tables. The canonical files were not modified.

## 10. Agreement with Paper I

The PCA block of each Paper II JSON was compared with the canonical Paper I records at commit `0deeacc112d300ca737bc2a42cff2ea63deb04c9`. The comparison covered pairwise correlations, Avg |r|, covariance, eigenvalues, eigenvectors, variance explained, condition number, eigenvalue ratios, blue independence, dimensionality tier and PC1 dominant channel. Eigenvectors were compared sign-invariantly, because each eigenvector's sign is arbitrary.

All 744 comparisons agree within Paper I's published precision, and all 24 tier assignments match. kodim20's PC1 red loading is −0.56645 at six decimal places here and 0.5664 at four in Paper I. A value stored as −0.56645 can lie on either side of the four-decimal rounding boundary, so the two records are consistent. This is a double-rounding ambiguity, not a disagreement. The comparison is documented here, and the verifier does not depend on the Paper I repository.

## 11. Inherited interpretation and priority

- The claims of being the "first" per-image measurement (README, Abstract) and of the "first per-image PCA decomposition" (Introduction) are withdrawn from the README.
- The inherited statement that the Kodak suite was "curated to span the full range" (README, Discussion) is Paper I's historical interpretation and is not established by the measurements (Paper I CORRECTIONS.md §9).
- The tier names are Paper I's historical names for PC1 variance concentration.

## 12. Not changed and deferred

- **Historical materials.** The manuscript, the 24 PDFs, the 24 JSONs, `suite_summary.json` and the script contents are unchanged. Their SHA-256 values are recorded in `scripts/historical_manifest.sha256`.
- **Deferred.** The repository About text, Zenodo versions, citation title and series navigation are deferred to a consolidated final review.
