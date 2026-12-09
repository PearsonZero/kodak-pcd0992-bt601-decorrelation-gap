#!/usr/bin/env python3
"""
Failure-case tests for scripts/verify_records.py.

Each case copies the repository to a temporary folder, applies one
deliberate defect and requires the verifier to exit with status 1 and
report the expected check. The canonical case must pass. The
repository's own files are never modified.

Usage: python3 scripts/test_verify_records.py
"""

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
REC = "PDF and JSON"
COPY = [REC, "scripts", "baetzel_2026_bt601_decorrelation_gap.pdf",
        "paper2_bt601_decorrelation_gap.py", "README.md", "CORRECTIONS.md"]
MANIFEST = "scripts/historical_manifest.sha256"


def edit_json(name, fn):
    def apply(root):
        p = root / REC / name
        d = json.loads(p.read_text())
        fn(d)
        p.write_text(json.dumps(d, indent=2))
    return apply


def rec(image, fn):
    return edit_json(f"{image}_gap_analysis.json", fn)


def suite(fn):
    return edit_json("suite_summary.json", fn)


def set_path(path, value):
    def fn(d):
        for k in path[:-1]:
            d = d[k]
        d[path[-1]] = value
    return fn


def edit_text(rel, old, new):
    def apply(root):
        p = root / rel
        text = p.read_text(encoding="utf-8")
        assert text.count(old) == 1, f"test fixture not found once in {rel}: {old!r}"
        p.write_text(text.replace(old, new), encoding="utf-8")
    return apply


def manifest_lines(fn):
    def apply(root):
        p = root / MANIFEST
        p.write_text("\n".join(fn(p.read_text().splitlines())) + "\n")
    return apply


def flip_byte(rel):
    def apply(root):
        p = root / rel
        b = bytearray(p.read_bytes())
        b[len(b) // 2] ^= 0x01
        p.write_bytes(bytes(b))
    return apply


def cov_entry(r, c, delta):
    def fn(d):
        m = d["pca_decomposition"]["covariance_matrix"]
        m[r][c] = round(m[r][c] + delta, 4)
        if r != c:
            m[c][r] = m[r][c]
    return fn


CASES = [
    # Population and integrity
    ("missing per-image JSON", lambda r: (r / REC / "kodim07_gap_analysis.json").unlink(), "[population]"),
    ("missing per-image PDF", lambda r: (r / REC / "kodim11_gap_analysis.pdf").unlink(), "[population]"),
    ("unexpected file", lambda r: (r / REC / "kodim25_gap_analysis.json").write_text("{}"), "[population]"),
    ("modified per-image PDF", flip_byte(f"{REC}/kodim05_gap_analysis.pdf"), "[integrity]"),
    ("modified manuscript", flip_byte("baetzel_2026_bt601_decorrelation_gap.pdf"), "[integrity]"),
    ("modified historical script", flip_byte("paper2_bt601_decorrelation_gap.py"), "[integrity]"),
    ("manifest entry missing", manifest_lines(lambda l: l[:-1]), "[manifest]"),
    ("manifest entry duplicated", manifest_lines(lambda l: l + [l[0]]), "[manifest]"),
    ("manifest entry unexpected", manifest_lines(lambda l: l + ["0" * 64 + "  PDF and JSON/extra.json"]), "[manifest]"),
    ("manifest entry malformed", manifest_lines(lambda l: [l[0].replace("  ", " ", 1)] + l[1:]), "[manifest]"),
    ("malformed JSON", lambda r: (r / REC / "kodim09_gap_analysis.json").write_text("{not json"), "[parse]"),
    # Per-image records
    ("image_id mismatch", rec("kodim04", set_path(["image_id"], "kodim40")), "[identity]"),
    ("non-numeric value", rec("kodim08", set_path(["pca_decomposition", "condition_number"], "261.0")), "[schema]"),
    ("missing field", rec("kodim16", lambda d: d["ycbcr_residual_correlations"].pop("Cb_Cr")), "[schema]"),
    ("RGB Avg |r| altered", rec("kodim03", set_path(["rgb_pairwise_correlations", "avg_abs_r"], 0.520317)), "[rgb_avg_abs_r]"),
    ("RGB correlation altered by 2e-6", rec("kodim20", set_path(["rgb_pairwise_correlations", "R_G"], 0.995511)), "[rgb_correlation]"),
    ("decorrelation_gap differs", rec("kodim10", set_path(["decorrelation_gap", "Cb_Cr"], -0.62)), "[gap_block]"),
    ("Cb–Cr residual altered by 2e-6", rec("kodim21", lambda d: (d["ycbcr_residual_correlations"].__setitem__("Cb_Cr", -0.919213), d["decorrelation_gap"].__setitem__("Cb_Cr", -0.919213))), "[reconstruction]"),
    ("covariance entry altered", rec("kodim14", cov_entry(1, 2, 0.5)), "[reconstruction]"),
    ("covariance not symmetric", rec("kodim15", lambda d: d["pca_decomposition"]["covariance_matrix"][0].__setitem__(1, 1.0)), "[covariance]"),
    ("YCbCr std altered", rec("kodim17", set_path(["ycbcr_channel_statistics", "Cb", "std"], 4.5)), "[ycbcr_std]"),
    ("YCbCr mean altered", rec("kodim18", set_path(["ycbcr_channel_statistics", "Y", "mean"], 100.0)), "[ycbcr_mean]"),
    ("RGB std altered", rec("kodim19", set_path(["rgb_channel_statistics", "G", "std"], 50.0)), "[rgb_std]"),
    ("eigenvector altered", rec("kodim22", lambda d: d["pca_decomposition"]["eigenvectors"][1].__setitem__(0, 0.6)), "[eigen]"),
    ("variance explained altered", rec("kodim12", lambda d: d["pca_decomposition"]["variance_explained_pct"].__setitem__(0, 95.2)), "[variance_explained]"),
    ("condition number altered", rec("kodim17", set_path(["pca_decomposition", "condition_number"], 1388.9)), "[condition_number]"),
    ("kodim02 blue independence 27.2%", rec("kodim02", set_path(["pca_decomposition", "blue_independence_pct"], 27.2)), "[blue_independence]"),
    ("dominant channel altered", rec("kodim24", set_path(["pca_decomposition", "pc1_dominant"], "R (0.57)")), "[dominant_channel]"),
    ("tier altered", rec("kodim02", set_path(["dimensionality_tier"], "Two-dimensional")), "[tier]"),
    ("overall PSNR altered", rec("kodim14", set_path(["chroma_subsampling_420", "psnr_overall_dB"], 40.0)), "[psnr_overall]"),
    ("channel PSNR altered", rec("kodim16", set_path(["chroma_subsampling_420", "psnr_per_channel_dB", "B"], 46.0)), "[psnr_overall]"),
    # Suite summary
    ("suite mean altered", suite(set_path(["ycbcr_residual_correlation", "mean_avg_abs_r"], 0.375)), "[suite_summary]"),
    ("suite PSNR max altered", suite(set_path(["chroma_subsampling_420_psnr", "max_dB"], 47.95)), "[suite_summary]"),
    ("suite tier membership altered", suite(lambda d: d["per_tier_summary"]["Three-dimensional"]["images"].pop()), "[suite_summary]"),
    ("suite tier mean gap altered", suite(set_path(["per_tier_summary", "Near-degenerate", "mean_gap"], 0.39)), "[suite_summary]"),
    ("suite images_analyzed altered", suite(set_path(["images_analyzed"], 23)), "[suite_summary]"),
    # Documentation
    ("README efficiency", edit_text("README.md", "|55.4%               |", "|55.9%               |"), "[docs]"),
    ("README dominance count", edit_text("README.md", "|21 of 24 images                  |", "|23 of 24 images                  |"), "[docs]"),
    ("README MSE ratio", edit_text("README.md", "6.31× MSE ratio", "4.00× MSE ratio"), "[docs]"),
    ("README Cb–Cr range", edit_text("README.md", "|0.299 – 0.934 ", "|0.299 – 0.919 "), "[docs]"),
    ("README row missing", edit_text("README.md", "|4:2:0 PSNR mean                  |43.90 dB                         |\n", ""), "[docs]"),
    ("CORRECTIONS exception list", edit_text("CORRECTIONS.md", "| kodim12 | Y–Cr |", "| kodim13 | Y–Cr |"), "[docs]"),
    ("CORRECTIONS channel mean", edit_text("CORRECTIONS.md", "| B | 41.93 dB | 42.0571 dB |", "| B | 41.93 dB | 41.9300 dB |"), "[docs]"),
    ("CORRECTIONS B > R list", edit_text("CORRECTIONS.md", "kodim11, kodim15)", "kodim11, kodim16)"), "[docs]"),
    ("CORRECTIONS Spearman", edit_text("CORRECTIONS.md", "| −0.26 |", "| −0.36 |"), "[docs]"),
    ("CORRECTIONS.md missing", lambda r: (r / "CORRECTIONS.md").unlink(), "[docs]"),
]


def run(root, args):
    return subprocess.run([sys.executable, str(root / "scripts" / "verify_records.py"), *args],
                          capture_output=True, text=True)


def fresh_copy(tmp):
    root = Path(tempfile.mkdtemp(dir=tmp))
    for c in COPY:
        src = REPO / c
        (shutil.copytree if src.is_dir() else shutil.copy2)(src, root / c)
    return root


def main():
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        root = fresh_copy(tmp)
        p = run(root, ["--output", str(tmp / "out-canonical")])
        results.append(("canonical files pass", p.returncode == 0 and "Status: PASS" in p.stdout))

        for n, (name, mutate, tag) in enumerate(CASES):
            root = fresh_copy(tmp)
            mutate(root)
            p = run(root, ["--output", str(tmp / f"out-{n}")])
            results.append((name, p.returncode == 1 and tag in p.stdout))

        # A failed check must not also be counted as passed.
        root = fresh_copy(tmp)
        covfn = cov_entry(1, 2, 0.5)
        rec("kodim14", covfn)(root)
        out = tmp / "out-counts"
        run(root, ["--output", str(out)])
        rj = json.loads((out / "report.json").read_text())
        results.append(("failed check not counted as passed",
                        rj["checks_passed"].get("reconstruction") == 23
                        and any(f.startswith("[reconstruction] kodim14") for f in rj["failures"])))

        root = fresh_copy(tmp)
        used = tmp / "out-reused"
        used.mkdir()
        (used / "report.txt").write_text("earlier run\n")
        p = run(root, ["--output", str(used)])
        results.append(("reused output folder refused",
                        p.returncode == 1 and (used / "report.txt").read_text() == "earlier run\n"))

        p = run(root, ["--output", str(root / REC / "out")])
        results.append(("output folder inside record folder refused",
                        p.returncode == 1 and not (root / REC / "out").exists()))

    for name, ok in results:
        print(f"{'PASS' if ok else 'FAIL'}  {name}")
    failed = sum(not ok for _, ok in results)
    print(f"\n{len(results) - failed} of {len(results)} cases behaved as intended")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
