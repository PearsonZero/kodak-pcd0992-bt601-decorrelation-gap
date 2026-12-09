#!/usr/bin/env python3
"""
Read-only verification of the archived Paper II records.

This script verifies the published numerical records in `PDF and JSON/`
and the historical files listed in `scripts/historical_manifest.sha256`.
It does not read the Kodak images, so it is not a pixel-level
reproduction. It checks:

  1. Population: exactly 24 per-image JSONs, 24 per-image PDFs and
     suite_summary.json, with nothing missing and nothing unexpected.
  2. Integrity: the manifest lists exactly the 51 historical files (no
     missing, duplicate, unexpected or malformed entries), and each
     file's SHA-256 matches the recorded value.
  3. Covariance reconstruction: for each image, the YCbCr covariance
     A Σ Aᵀ is formed from the archived RGB covariance Σ and the BT.601
     matrix A used by the historical script. The three YCbCr residual
     correlations and the YCbCr standard deviations it implies must
     match the archived values within a tolerance propagated from the
     published precision (see TOLERANCES below).
  4. Internal consistency: RGB correlations against the RGB covariance
     (r_ij = Σ_ij / √(Σ_ii Σ_jj)), RGB and YCbCr Avg |r|, the duplicated
     decorrelation-gap block, RGB standard deviations, YCbCr means,
     eigenpairs (Σv = λv, orthonormality, trace), variance explained,
     condition number, eigenvalue ratios, blue independence, PC1
     dominant channel, dimensionality tier, and overall 4:2:0 PSNR
     against the three channel PSNRs.
  5. Suite summary: the suite means, minima and maxima of RGB Avg |r|,
     residual Avg |r| and overall PSNR, the image count, and each tier's
     membership, count, mean residual, residual range and mean PSNR,
     recomputed from the per-image records.
  6. Documentation: the README Key Findings table and the CORRECTIONS.md
     tables are read from the documents and compared with values
     derived from the records.

TOLERANCES. A stored value with d decimal places is exact to within
half a unit in its last place (h = 0.5 × 10⁻ᵈ). Covariance entries are
stored to 4 dp (h = 5×10⁻⁵), correlations and eigenvectors to 6 dp
(h = 5×10⁻⁷), eigenvalues to 4 dp, and percentages, PSNR and
statistics to the decimal places shown. For a value derived from
stored inputs, the tolerance is the first-order propagation of the
input half-units (sum of |∂f/∂xᵢ| × hᵢ, with partial derivatives
evaluated numerically and enlarged by 5% for second-order terms) plus
the half-unit of the stored output. A check passes when the archived
value lies within that tolerance of the recomputed value.

The report is written only to a new or empty folder outside the record
folder. Any missing, unexpected, invalid or mismatched value fails the
run with exit status 1.

Usage: python3 scripts/verify_records.py [--records DIR] [--output DIR]
"""

import argparse
import datetime
import hashlib
import json
import math
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
RECORDS = "PDF and JSON"
IDS = [f"kodim{i:02d}" for i in range(1, 25)]

# BT.601 matrix as implemented in paper2_bt601_decorrelation_gap.py
# (full-range JPEG/JFIF YCbCr with BT.601-derived coefficients).
A = [[0.299, 0.587, 0.114],
     [-0.168736, -0.331264, 0.5],
     [0.5, -0.418688, -0.081312]]
OFFSET = [0.0, 128.0, 128.0]

H = {dp: 0.5 * 10 ** -dp for dp in range(10)}  # half-unit in the last place
SAFETY = 1.05   # allowance for second-order terms in first-order propagation
EPS = 1e-9      # floating-point allowance

TIERS = [(75, "Three-dimensional"), (85, "Two-dimensional"),
         (93, "Weakly one-dimensional"), (97, "Strongly one-dimensional"),
         (math.inf, "Near-degenerate")]
PAIRS = ("Y_Cb", "Y_Cr", "Cb_Cr")
RGB_PAIRS = ("R_G", "R_B", "G_B")


class Report:
    def __init__(self):
        self.failures, self.notes, self.counts = [], [], {}

    def fail(self, check, msg):
        self.failures.append(f"[{check}] {msg}")

    def ok(self, check):
        self.counts[check] = self.counts.get(check, 0) + 1

    def result(self, check, passed, msg):
        if passed:
            self.ok(check)
        else:
            self.fail(check, msg)
        return passed


# ---------------------------------------------------------------------------
# Linear algebra and propagation helpers (standard library only)
# ---------------------------------------------------------------------------
def matmul(X, Y):
    return [[sum(X[i][k] * Y[k][j] for k in range(len(Y))) for j in range(len(Y[0]))]
            for i in range(len(X))]


def transpose(X):
    return [list(r) for r in zip(*X)]


def rgb_corr_from_cov(S):
    """Return the RGB correlations R_G, R_B, G_B implied by S."""
    return [S[a][b] / math.sqrt(S[a][a] * S[b][b]) for a, b in ((0, 1), (0, 2), (1, 2))]


def ycbcr_from_cov(S):
    """Return (correlations Y_Cb, Y_Cr, Cb_Cr, standard deviations Y, Cb, Cr)
    of A S Aᵀ."""
    T = matmul(matmul(A, S), transpose(A))
    sd = [math.sqrt(T[i][i]) for i in range(3)]
    corr = [T[0][1] / (sd[0] * sd[1]), T[0][2] / (sd[0] * sd[2]), T[1][2] / (sd[1] * sd[2])]
    return corr + sd


COV_ENTRIES = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def propagated(f, S, h):
    """First-order bound on each output of f(S) when every unique entry of
    the symmetric matrix S is uncertain by ±h."""
    base = f(S)
    bound = [0.0] * len(base)
    step = 1e-3
    for i, j in COV_ENTRIES:
        P = [row[:] for row in S]
        P[i][j] += step
        if i != j:
            P[j][i] += step
        out = f(P)
        for k in range(len(base)):
            bound[k] += abs((out[k] - base[k]) / step) * h
    return base, [SAFETY * b for b in bound]


def dp_of(x):
    s = repr(x)
    return len(s.split(".")[1]) if "." in s and "e" not in s else 0


def within(stored, value, tol):
    return abs(stored - value) <= tol + EPS


def mse_from_psnr(p):
    return 255.0 ** 2 * 10 ** (-p / 10)


def psnr_from_mse(m):
    return 10 * math.log10(255.0 ** 2 / m)


def tier_of(pc1):
    for limit, name in TIERS:
        if pc1 < limit:
            return name


def num(d, *path):
    for p in path:
        d = d[p]
    if isinstance(d, bool) or not isinstance(d, (int, float)) or not math.isfinite(d):
        raise ValueError(f"{'.'.join(map(str, path))} is not a finite number")
    return float(d)


def pearson(x, y):
    mx, my = sum(x) / len(x), sum(y) / len(y)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    return sxy / math.sqrt(sum((a - mx) ** 2 for a in x) * sum((b - my) ** 2 for b in y))


def ranks(x):
    order = sorted(range(len(x)), key=lambda i: x[i])
    r = [0.0] * len(x)
    i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and x[order[j + 1]] == x[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


# ---------------------------------------------------------------------------
# Population and integrity
# ---------------------------------------------------------------------------
MANIFEST_LINE = re.compile(r"^([0-9a-f]{64})  (\S(?:.*\S)?)$")


def expected_paths():
    p = {"baetzel_2026_bt601_decorrelation_gap.pdf", "paper2_bt601_decorrelation_gap.py",
         f"{RECORDS}/suite_summary.json"}
    p |= {f"{RECORDS}/{i}_gap_analysis.{e}" for i in IDS for e in ("json", "pdf")}
    return p  # 51 paths


def check_population(rec, rep):
    want = {Path(p).name for p in expected_paths() if p.startswith(RECORDS + "/")}
    have = {p.name for p in rec.iterdir()} - {".gitkeep"}
    for m in sorted(want - have):
        rep.fail("population", f"missing file: {m}")
    for u in sorted(have - want):
        rep.fail("population", f"unexpected file: {u}")
    if want == have:
        rep.ok("population")


def check_manifest(rec, manifest, rep):
    if not manifest.is_file():
        rep.fail("manifest", f"manifest not found: {manifest}")
        return
    entries, valid = {}, True
    for n, line in enumerate(manifest.read_text().splitlines(), 1):
        m = MANIFEST_LINE.match(line)
        if not m:
            rep.fail("manifest", f"line {n}: malformed entry {line!r}")
            valid = False
            continue
        digest, rel = m.groups()
        if rel in entries:
            rep.fail("manifest", f"line {n}: duplicate entry for {rel}")
            valid = False
            continue
        entries[rel] = digest
    want = expected_paths()
    for rel in sorted(want - set(entries)):
        rep.fail("manifest", f"missing entry: {rel}")
        valid = False
    for rel in sorted(set(entries) - want):
        rep.fail("manifest", f"unexpected entry: {rel}")
        valid = False
    if valid:
        rep.ok("manifest")
    for rel in sorted(want & set(entries)):
        path = rec / Path(rel).name if rel.startswith(RECORDS + "/") else REPO / rel
        if not path.is_file():
            rep.fail("integrity", f"missing historical file: {rel}")
        elif hashlib.sha256(path.read_bytes()).hexdigest() != entries[rel]:
            rep.fail("integrity", f"SHA-256 mismatch: {rel}")
        else:
            rep.ok("integrity")


# ---------------------------------------------------------------------------
# Per-image checks
# ---------------------------------------------------------------------------
def check_record(i, d, rep, out, stats):
    try:
        ok_id = d["image_id"] == i and d["filename"] == f"{i}.png"
        N = int(num(d, "pixels"))
        rgb = {k: num(d, "rgb_pairwise_correlations", k) for k in RGB_PAIRS + ("avg_abs_r",)}
        res = {k: num(d, "ycbcr_residual_correlations", k) for k in PAIRS + ("avg_abs_r",)}
        gap = d["decorrelation_gap"]
        pca = d["pca_decomposition"]
        S = [[num(pca, "covariance_matrix", r, c) for c in range(3)] for r in range(3)]
        lam = [num(pca, "eigenvalues", k) for k in range(3)]
        V = [[num(pca, "eigenvectors", k, c) for c in range(3)] for k in range(3)]  # rows = PCs
        vexp = [num(pca, "variance_explained_pct", k) for k in range(3)]
        cond, bi = num(pca, "condition_number"), num(pca, "blue_independence_pct")
        r12, r23 = num(pca, "eigenvalue_ratios", "pc1_pc2"), num(pca, "eigenvalue_ratios", "pc2_pc3")
        dom = pca["pc1_dominant"]
        tier = d["dimensionality_tier"]
        rgbs = {c: (num(d, "rgb_channel_statistics", c, "mean"), num(d, "rgb_channel_statistics", c, "std"))
                for c in "RGB"}
        ycs = {c: (num(d, "ycbcr_channel_statistics", c, "mean"), num(d, "ycbcr_channel_statistics", c, "std"))
               for c in ("Y", "Cb", "Cr")}
        ps = d["chroma_subsampling_420"]
        p_all = num(ps, "psnr_overall_dB")
        p_ch = {c: num(ps, "psnr_per_channel_dB", c) for c in "RGB"}
    except (KeyError, TypeError, ValueError, IndexError) as e:
        rep.fail("schema", f"{i}: {e}")
        return

    rep.result("identity", ok_id, f"{i}: image_id or filename does not match")

    # Avg |r| (6 dp inputs and output)
    for name, block, keys in (("rgb_avg_abs_r", rgb, RGB_PAIRS), ("ycbcr_avg_abs_r", res, PAIRS)):
        v = sum(abs(block[k]) for k in keys) / 3
        rep.result(name, within(block["avg_abs_r"], v, 2 * H[6]),
                   f"{i}: stored {block['avg_abs_r']} vs recomputed {v:.7f}")

    # decorrelation_gap duplicates the residual block
    try:
        same = all(gap[k] == res[k] for k in PAIRS) and gap["avg_abs_gap"] == res["avg_abs_r"]
    except KeyError:
        same = False
    rep.result("gap_block", same, f"{i}: decorrelation_gap differs from ycbcr_residual_correlations")

    # Covariance reconstruction: A Σ Aᵀ
    sym = all(S[a][b] == S[b][a] for a in range(3) for b in range(3))
    if not rep.result("covariance", sym, f"{i}: covariance matrix not symmetric"):
        return
    rb, rt = propagated(rgb_corr_from_cov, S, H[4])
    ok_rgb = True
    for k, p in enumerate(RGB_PAIRS):
        tol = rt[k] + H[6]
        dev = abs(rgb[p] - rb[k])
        stats["rgb_dev"] = max(stats.get("rgb_dev", 0.0), dev)
        stats["rgb_tol"] = max(stats.get("rgb_tol", 0.0), tol)
        if dev > tol + EPS:
            ok_rgb = False
            rep.fail("rgb_correlation", f"{i}: {p} stored {rgb[p]} vs Σ-derived {rb[k]:.7f} (tolerance {tol:.2e})")
    if ok_rgb:
        rep.ok("rgb_correlation")
    base, bnd = propagated(ycbcr_from_cov, S, H[4])
    ok_corr = True
    for k, p in enumerate(PAIRS):
        tol = bnd[k] + H[6]
        dev = abs(res[p] - base[k])
        stats["recon_dev"] = max(stats.get("recon_dev", 0.0), dev)
        stats["recon_tol"] = max(stats.get("recon_tol", 0.0), tol)
        if dev > tol + EPS:
            ok_corr = False
            rep.fail("reconstruction", f"{i}: {p} stored {res[p]} vs AΣAᵀ {base[k]:.7f} (tolerance {tol:.2e})")
    if ok_corr:
        rep.ok("reconstruction")
    # YCbCr standard deviations: sample covariance (N−1) vs population std (N), stored to 2 dp
    ddof = math.sqrt((N - 1) / N)
    ok_sd = True
    for k, c in enumerate(("Y", "Cb", "Cr")):
        sd = base[3 + k]
        tol = bnd[3 + k] + H[2] + sd * (1 - ddof)
        if not within(ycs[c][1], sd, tol):
            ok_sd = False
            rep.fail("ycbcr_std", f"{i}: {c} std stored {ycs[c][1]} vs AΣAᵀ {sd:.4f}")
    if ok_sd:
        rep.ok("ycbcr_std")
    # RGB standard deviations against the covariance diagonal
    ok_rsd = True
    for k, c in enumerate("RGB"):
        sd = math.sqrt(S[k][k])
        tol = H[4] / (2 * sd) + H[2] + sd * (1 - ddof)
        if not within(rgbs[c][1], sd, tol):
            ok_rsd = False
            rep.fail("rgb_std", f"{i}: {c} std stored {rgbs[c][1]} vs √Σ {sd:.4f}")
    if ok_rsd:
        rep.ok("rgb_std")
    # YCbCr means from RGB means (2 dp inputs and outputs)
    ok_m = True
    for k, c in enumerate(("Y", "Cb", "Cr")):
        m = sum(A[k][j] * rgbs["RGB"[j]][0] for j in range(3)) + OFFSET[k]
        tol = sum(abs(a) for a in A[k]) * H[2] + H[2]
        if not within(ycs[c][0], m, tol):
            ok_m = False
            rep.fail("ycbcr_mean", f"{i}: {c} mean stored {ycs[c][0]} vs {m:.4f}")
    if ok_m:
        rep.ok("ycbcr_mean")

    # Eigenpairs
    if not (lam[0] >= lam[1] >= lam[2] > 0):
        rep.fail("eigen", f"{i}: eigenvalues not positive and descending")
        return
    ok_e = True
    for k in range(3):
        for r in range(3):
            lhs = sum(S[r][c] * V[k][c] for c in range(3))
            tol = (sum(abs(S[r][c]) for c in range(3)) * H[6] + sum(abs(V[k][c]) for c in range(3)) * H[4]
                   + lam[k] * H[6] + abs(V[k][r]) * H[4]) * SAFETY
            if abs(lhs - lam[k] * V[k][r]) > tol + EPS:
                ok_e = False
                rep.fail("eigen", f"{i}: Σv ≠ λv for PC{k + 1}")
                break
        n = sum(x * x for x in V[k])
        if abs(n - 1) > 6 * H[6] + EPS:
            ok_e = False
            rep.fail("eigen", f"{i}: PC{k + 1} squared norm {n:.8f}")
    for a, b in ((0, 1), (0, 2), (1, 2)):
        if abs(sum(x * y for x, y in zip(V[a], V[b]))) > 6 * H[6] + EPS:
            ok_e = False
            rep.fail("eigen", f"{i}: PC{a + 1}·PC{b + 1} not orthogonal")
    if abs(sum(lam) - (S[0][0] + S[1][1] + S[2][2])) > 6 * H[4] + EPS:
        ok_e = False
        rep.fail("eigen", f"{i}: eigenvalue sum differs from covariance trace")
    if ok_e:
        rep.ok("eigen")

    tot = sum(lam)
    ok_v = all(within(vexp[k], 100 * lam[k] / tot, H[2] + 100 * 3 * H[4] / tot) for k in range(3))
    rep.result("variance_explained", ok_v, f"{i}: variance explained {vexp} vs eigenvalues")
    for name, stored, a, b in (("condition_number", cond, 0, 2), ("ratio_pc1_pc2", r12, 0, 1),
                               ("ratio_pc2_pc3", r23, 1, 2)):
        v = lam[a] / lam[b]
        tol = H[2] + v * (H[4] / lam[a] + H[4] / lam[b])
        rep.result(name, within(stored, v, tol), f"{i}: stored {stored} vs recomputed {v:.4f}")
    b1 = V[0][2]
    bi_v = 100 * (1 - b1 * b1 * lam[0] / S[2][2])
    bi_tol = H[1] + 100 * (2 * abs(b1) * H[6] * lam[0] / S[2][2] + b1 * b1 * H[4] / S[2][2]
                           + b1 * b1 * lam[0] * H[4] / S[2][2] ** 2) * SAFETY
    rep.result("blue_independence", within(bi, bi_v, bi_tol),
               f"{i}: stored {bi} vs recomputed {bi_v:.3f} (tolerance {bi_tol:.3f})")
    k = max(range(3), key=lambda j: abs(V[0][j]))
    m = re.fullmatch(r"([RGB]) \((\d\.\d\d)\)", str(dom))
    rep.result("dominant_channel",
               bool(m) and m.group(1) == "RGB"[k] and within(float(m.group(2)), abs(V[0][k]), H[2] + H[6]),
               f"{i}: pc1_dominant {dom!r}, loadings give {'RGB'[k]} ({abs(V[0][k]):.6f})")
    pc1 = 100 * lam[0] / tot
    lo, hi = pc1 - 100 * 3 * H[4] / tot, pc1 + 100 * 3 * H[4] / tot
    rep.result("tier", tier_of(lo) == tier_of(hi) == tier, f"{i}: tier {tier!r}, PC1 {pc1:.4f}% gives {tier_of(pc1)!r}")

    # Overall PSNR from channel PSNRs: average the three channel MSEs
    mse = [mse_from_psnr(p_ch[c]) for c in "RGB"]
    p_v = psnr_from_mse(sum(mse) / 3)
    # d(PSNR_all)/d(PSNR_c) = MSE_c / (3 × mean MSE); these weights sum to 1
    p_tol = H[2] + H[2] * sum(m_ / (3 * (sum(mse) / 3)) for m_ in mse)
    rep.result("psnr_overall", within(p_all, p_v, p_tol),
               f"{i}: overall PSNR {p_all} vs channel-MSE mean {p_v:.4f}")

    out[i] = {"rgb": rgb["avg_abs_r"], "res": res["avg_abs_r"], "pairs": {p: res[p] for p in PAIRS},
              "eff": 100 * (rgb["avg_abs_r"] - res["avg_abs_r"]) / rgb["avg_abs_r"],
              "psnr": p_all, "ch": p_ch, "bi": bi, "tier": tier}


# ---------------------------------------------------------------------------
# Suite summary
# ---------------------------------------------------------------------------
def check_suite(s, out, rep):
    if s is None:
        rep.fail("suite_summary", "suite_summary.json unavailable")
        return
    if set(out) != set(IDS):
        rep.fail("suite_summary", f"not checked: per-image checks covered {len(out)} of 24 images")
        return

    def chk(label, stored, vals, fn, in_dp):
        v = fn(vals)
        rep.result("suite_summary", within(stored, v, H[dp_of(stored)] + H[in_dp]),
                   f"{label}: stored {stored} vs recomputed {v:.6f}")

    mean = lambda x: sum(x) / len(x)
    try:
        rep.result("suite_summary", s["images_analyzed"] == 24, "images_analyzed is not 24")
        rgb = [out[i]["rgb"] for i in IDS]
        res = [out[i]["res"] for i in IDS]
        ps = [out[i]["psnr"] for i in IDS]
        for key, vals, dp in (("rgb_correlation", rgb, 6), ("ycbcr_residual_correlation", res, 6)):
            chk(f"{key}.mean", num(s, key, "mean_avg_abs_r"), vals, mean, dp)
            chk(f"{key}.min", num(s, key, "min"), vals, min, dp)
            chk(f"{key}.max", num(s, key, "max"), vals, max, dp)
        for k, fn in (("mean", mean), ("min", min), ("max", max)):
            chk(f"decorrelation_gap.{k}", num(s, "decorrelation_gap", k), res, fn, 6)
        for k, fn in (("mean_dB", mean), ("min_dB", min), ("max_dB", max)):
            chk(f"psnr.{k}", num(s, "chroma_subsampling_420_psnr", k), ps, fn, 2)
        tiers = s["per_tier_summary"]
        want = {}
        for i in IDS:
            want.setdefault(out[i]["tier"], []).append(i)
        rep.result("suite_summary", set(tiers) == set(want),
                   f"per_tier_summary tiers {sorted(tiers)} vs records {sorted(want)}")
        for t, ids in want.items():
            if t not in tiers:
                continue
            b = tiers[t]
            rep.result("suite_summary", b["images"] == ids and b["count"] == len(ids),
                       f"tier {t}: images {b['images']} vs records {ids}")
            g = [out[i]["res"] for i in ids]
            chk(f"tier {t}.mean_gap", num(b, "mean_gap"), g, mean, 6)
            chk(f"tier {t}.gap_range[0]", num(b, "gap_range", 0), g, min, 6)
            chk(f"tier {t}.gap_range[1]", num(b, "gap_range", 1), g, max, 6)
            chk(f"tier {t}.mean_420_psnr_dB", num(b, "mean_420_psnr_dB"), [out[i]["psnr"] for i in ids], mean, 2)
    except (KeyError, TypeError, ValueError, IndexError) as e:
        rep.fail("suite_summary", f"schema: {e}")


# ---------------------------------------------------------------------------
# Documentation tables
# ---------------------------------------------------------------------------
KODIM = re.compile(r"kodim\d{2}")
NUMBER = re.compile(r"[−-]?\d[\d,]*(?:\.\d+)?")


def md_table(text, *tokens):
    lines = text.splitlines()
    for n, line in enumerate(lines):
        if line.startswith("|") and all(t in line for t in tokens):
            rows = []
            for row in lines[n + 1:]:
                if not row.startswith("|"):
                    break
                cells = [c.strip() for c in re.split(r"(?<!\\)\|", row.strip())[1:-1]]
                if all(set(c) <= set("-: ") for c in cells):
                    continue
                rows.append(cells)
            return rows
    return None


def numbers(cell):
    out = []
    for tok in NUMBER.findall(cell.replace("**", "")):
        tok = tok.replace(",", "").replace("−", "-")
        out.append((float(tok), len(tok.split(".")[1]) if "." in tok else 0))
    return out


def derived(out):
    mean = lambda x: sum(x) / len(x)
    eff = [out[i]["eff"] for i in IDS]
    rgb = [out[i]["rgb"] for i in IDS]
    res = [out[i]["res"] for i in IDS]
    cbcr = [abs(out[i]["pairs"]["Cb_Cr"]) for i in IDS]
    ps = [out[i]["psnr"] for i in IDS]
    bi = [out[i]["bi"] for i in IDS]
    largest = {i: max(PAIRS, key=lambda p: abs(out[i]["pairs"][p])) for i in IDS}
    d = {
        "eff_mean": mean(eff), "eff_min": min(eff), "eff_max": max(eff),
        "eff_of_means": 100 * (mean(rgb) - mean(res)) / mean(rgb),
        "rgb_mean": mean(rgb), "res_mean": mean(res),
        "cbcr_mean": mean(cbcr), "cbcr_min": min(cbcr), "cbcr_max": max(cbcr),
        "cbcr_count": sum(largest[i] == "Cb_Cr" for i in IDS),
        "psnr_mean": mean(ps), "psnr_min": min(ps), "psnr_max": max(ps),
        "psnr_spread": max(ps) - min(ps), "mse_ratio": 10 ** ((max(ps) - min(ps)) / 10),
        "ch_mean": {c: mean([out[i]["ch"][c] for i in IDS]) for c in "RGB"},
        "pearson": pearson(ps, bi), "spearman": pearson(ranks(ps), ranks(bi)),
        "exceptions": [(i, largest[i]) for i in IDS if largest[i] != "Cb_Cr"],
        "b_over_r": [i for i in IDS if out[i]["ch"]["B"] > out[i]["ch"]["R"]],
        "g_best": sum(out[i]["ch"]["G"] == max(out[i]["ch"].values()) for i in IDS),
    }
    return d


def check_docs(out, readme, corrections, rep):
    if set(out) != set(IDS):
        rep.fail("docs", f"documentation not checked: per-image checks covered {len(out)} of 24 images")
        return
    d = derived(out)

    def nums_match(where, cell, values):
        got = numbers(cell)
        ok = len(got) == len(values) and all(abs(g - v) <= H[dp] + EPS for (g, dp), v in zip(got, values))
        rep.result("docs", ok, f"{where}: documentation {cell!r} vs records {[round(v, 6) for v in values]}")

    # README Key Findings
    rows = md_table(readme, "Metric", "Value")
    expected = {
        "Mean decorrelation efficiency (per-image mean)": [d["eff_mean"]],
        "Efficiency computed from suite-mean correlations": [d["eff_of_means"]],
        "Efficiency range across images": [d["eff_min"], d["eff_max"]],
        "Mean RGB Avg \\|r\\|": [d["rgb_mean"]],
        "Mean YCbCr residual Avg \\|r\\|": [d["res_mean"]],
        "Mean Cb–Cr residual \\|r\\|": [d["cbcr_mean"]],
        "Cb–Cr residual \\|r\\| range": [d["cbcr_min"], d["cbcr_max"]],
        "Cb–Cr is the largest residual in": [d["cbcr_count"], 24],
        "4:2:0 PSNR mean": [d["psnr_mean"]],
        "4:2:0 PSNR range": [d["psnr_min"], d["psnr_max"], d["psnr_spread"], d["mse_ratio"]],
    }
    if rows is None:
        rep.fail("docs", "README Key Findings table not found")
    else:
        seen = {}
        for cells in rows:
            if len(cells) == 2:
                seen[cells[0]] = cells[1]
        rep.result("docs", sorted(seen) == sorted(expected),
                   f"README Key Findings rows {sorted(seen)} vs expected {sorted(expected)}")
        for label, values in expected.items():
            if label in seen:
                nums_match(f"README Key Findings '{label}'", seen[label], values)

    # CORRECTIONS.md: largest-residual exceptions
    rows = md_table(corrections, "Image", "Largest residual")
    if rows is None:
        rep.fail("docs", "CORRECTIONS.md largest-residual table not found")
    else:
        names = {"Y_Cb": "Y–Cb", "Y_Cr": "Y–Cr", "Cb_Cr": "Cb–Cr"}
        got = [(c[0], c[1]) for c in rows if len(c) == 5]
        rep.result("docs", got == [(i, names[p]) for i, p in d["exceptions"]],
                   f"CORRECTIONS.md exceptions {got} vs records {d['exceptions']}")
        for c in rows:
            if len(c) == 5 and c[0] in out:
                nums_match(f"CORRECTIONS.md exception {c[0]}", " ".join(c[2:]),
                           [abs(out[c[0]]["pairs"][p]) for p in PAIRS])

    # CORRECTIONS.md: channel PSNR means
    rows = md_table(corrections, "Channel", "Manuscript", "Mean of archived values")
    if rows is None:
        rep.fail("docs", "CORRECTIONS.md channel-mean table not found")
    else:
        got = {c[0]: c[2] for c in rows if len(c) == 3}
        rep.result("docs", sorted(got) == ["B", "G", "R"], f"CORRECTIONS.md channel rows {sorted(got)}")
        for ch, cell in got.items():
            if ch in d["ch_mean"]:
                nums_match(f"CORRECTIONS.md channel mean {ch}", cell, [d["ch_mean"][ch]])

    # CORRECTIONS.md: channel ordering and association
    rows = md_table(corrections, "Statistic", "Archived records")
    if rows is None:
        rep.fail("docs", "CORRECTIONS.md statistics table not found")
    else:
        got = {c[0]: c[1] for c in rows if len(c) == 2}
        stat = {
            "G has the highest channel PSNR": [d["g_best"], 24],
            "B exceeds R": [len(d["b_over_r"]), 24],
            "Pearson r, overall PSNR vs blue independence": [d["pearson"]],
            "Spearman ρ, overall PSNR vs blue independence": [d["spearman"]],
            "Lowest-to-highest PSNR spread": [d["psnr_spread"], d["mse_ratio"]],
        }
        rep.result("docs", sorted(got) == sorted(stat), f"CORRECTIONS.md statistics rows {sorted(got)}")
        for label, values in stat.items():
            if label in got:
                cell = got[label]
                if label == "B exceeds R":
                    rep.result("docs", KODIM.findall(cell) == d["b_over_r"],
                               f"CORRECTIONS.md B > R images {KODIM.findall(cell)} vs {d['b_over_r']}")
                    cell = re.sub(r"\(.*\)", "", cell)
                nums_match(f"CORRECTIONS.md '{label}'", cell, values)


# ---------------------------------------------------------------------------
def prepare_output(out, rec):
    out = out.resolve()
    if out == rec or rec in out.parents:
        sys.exit(f"ERROR: output folder must be outside {rec}")
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        sys.exit(f"ERROR: output folder {out} exists and is not empty; choose a new folder")
    out.mkdir(parents=True, exist_ok=True)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--records", default=str(REPO / RECORDS))
    ap.add_argument("--manifest", default=str(REPO / "scripts" / "historical_manifest.sha256"))
    ap.add_argument("--docs", default=str(REPO), help="folder containing README.md and CORRECTIONS.md")
    ap.add_argument("--output", default=None,
                    help="new or empty folder for the report (default: verification_output/run-<UTC timestamp>)")
    a = ap.parse_args()
    rec = Path(a.records).resolve()
    if not rec.is_dir():
        sys.exit(f"ERROR: record folder not found: {rec}")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    out_dir = prepare_output(Path(a.output) if a.output else REPO / "verification_output" / f"run-{stamp}", rec)

    rep = Report()
    check_population(rec, rep)
    check_manifest(rec, Path(a.manifest), rep)
    records = {}
    for i in IDS:
        p = rec / f"{i}_gap_analysis.json"
        if p.is_file():
            try:
                records[i] = json.loads(p.read_text())
            except Exception as e:  # noqa: BLE001
                rep.fail("parse", f"{p.name}: {e}")
    suite = None
    sp = rec / "suite_summary.json"
    if sp.is_file():
        try:
            suite = json.loads(sp.read_text())
        except Exception as e:  # noqa: BLE001
            rep.fail("parse", f"{sp.name}: {e}")

    out, stats = {}, {}
    for i in IDS:
        if i in records:
            check_record(i, records[i], rep, out, stats)
    check_suite(suite, out, rep)
    docs = {}
    for name in ("README.md", "CORRECTIONS.md"):
        p = Path(a.docs) / name
        if p.is_file():
            docs[name] = p.read_text(encoding="utf-8")
        else:
            rep.fail("docs", f"{name} not found")
    if len(docs) == 2:
        check_docs(out, docs["README.md"], docs["CORRECTIONS.md"], rep)

    if "rgb_dev" in stats:
        rep.notes.append(f"RGB correlations from Σ: largest observed deviation {stats['rgb_dev']:.2e}; "
                         f"largest per-value acceptance tolerance (first-order) {stats['rgb_tol']:.2e}")
    if "recon_dev" in stats:
        rep.notes.append(f"AΣAᵀ reconstruction: largest observed deviation {stats['recon_dev']:.2e}; "
                         f"largest per-value acceptance tolerance (first-order) {stats['recon_tol']:.2e}")
    status = "PASS" if not rep.failures else "FAIL"
    lines = [
        "Paper II archived-record verification",
        f"Status: {status}",
        "Scope: archived numerical records and historical file integrity. Not a pixel-level reproduction.",
        f"Records parsed: {len(records)} of 24 per-image JSONs; suite summary "
        f"{'parsed' if suite is not None else 'unavailable'}",
        "",
        "Checks passed:", *[f"  {k}: {v}" for k, v in sorted(rep.counts.items())],
        "",
        "Notes:", *([f"  {n}" for n in rep.notes] or ["  none"]),
        "",
        f"Failures ({len(rep.failures)}):", *([f"  {f}" for f in rep.failures] or ["  none"]),
    ]
    text = "\n".join(lines) + "\n"
    (out_dir / "report.txt").write_text(text)
    (out_dir / "report.json").write_text(json.dumps({
        "status": status, "checks_passed": rep.counts, "notes": rep.notes, "failures": rep.failures,
        "records_parsed": len(records)}, indent=2, ensure_ascii=False) + "\n")
    print(text, end="")
    print(f"Report written to {out_dir}")
    sys.exit(0 if status == "PASS" else 1)


if __name__ == "__main__":
    main()
