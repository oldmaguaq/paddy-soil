"""
XES Linear Combination Fitting (LCF) for sulfur speciation — merged-reduced-S version
=======================================================================================

This is a modified version of the original 4-component LCF script
(CuSO4 / Na2SO3 / S / ZnS). Because S0 and S2- have near-degenerate S K-edge
absorption features, fitting them as two independent references is often
unstable (their weights can trade off against each other without changing
the fit quality much). This version instead offers the option to merge S
and ZnS into a single "ReducedS" reference spectrum before fitting, so the
reduced-sulfur pool is reported as one combined fraction rather than split
into two numbers whose individual values are not well constrained.

Because the merged ReducedS component has no single formal oxidation state
(it could be anywhere between 0 and -2 depending on the true S0:S2- ratio),
MOS is reported as a RANGE:
    MOS_low  : assumes 100% of ReducedS is S2- (oxidation state -2)
    MOS_high : assumes 100% of ReducedS is S0  (oxidation state 0)
The true MOS lies somewhere in [MOS_low, MOS_high]. Report both, or their
midpoint with the range noted as an uncertainty bound, rather than a single
point estimate.

You can disable merging with --no-merge to reproduce the original
4-component behavior (independent S and ZnS weights, single-point MOS) for
side-by-side comparison.

Default formal oxidation states used (standard sulfur reference set):
    CuSO4   : +6   (sulfate)
    Na2SO3  : +4   (sulfite)
    S       :  0   (elemental sulfur)   -> merged into ReducedS by default
    ZnS     : -2   (sulfide)            -> merged into ReducedS by default

Method
------
Same non-negative, sum-to-one-constrained LCF as the original script
(scipy.optimize.nnls with a phantom sum-to-1 row). The only change is what
goes into the reference matrix: either the original 4 independent
references, or 2 oxidized references + 1 merged ReducedS reference.

Input
-----
Same tab-delimited layout as the original script (alternating Energy,
Intensity columns per named series).

Usage
-----
    # merged mode (default): CuSO4, Na2SO3, ReducedS(=mean of S & ZnS)
    python XES_LCF_merged.py --input data.txt --output results.csv

    # reproduce original 4-component behavior
    python XES_LCF_merged.py --input data.txt --output results.csv --no-merge

    # merge a different pair of references, or under a different name
    python XES_LCF_merged.py --input data.txt --merge-members S ZnS --merge-name ReducedS
"""

import argparse
import sys
import numpy as np
import pandas as pd
from scipy.optimize import nnls
import matplotlib.pyplot as plt


# ----------------------------------------------------------------------
# 1. Parsing the raw tab-delimited XES file
# ----------------------------------------------------------------------
def load_xes_file(path):
    """
    Parse a tab-delimited file with repeating (Energy, Intensity) column
    pairs, one pair per named series. Returns a dict:
        {series_name: {"x": np.array, "y": np.array}}
    """
    with open(path, "r", encoding="utf-8-sig") as f:
        lines = f.readlines()

    header = lines[0].rstrip("\n").split("\t")
    names = [h for h in header if h.strip() != ""]
    n_series = len(names)

    data = {name: {"x": [], "y": []} for name in names}

    for line in lines[1:]:
        cols = line.rstrip("\n").split("\t")
        if not cols or cols[0].strip() == "" and len(cols) < 2:
            continue
        # pad short rows
        while len(cols) < 2 * n_series:
            cols.append("")
        for i, name in enumerate(names):
            ei, ii = 2 * i, 2 * i + 1
            xs, ys = cols[ei].strip(), cols[ii].strip()
            if xs == "" or ys == "":
                continue
            try:
                data[name]["x"].append(float(xs))
                data[name]["y"].append(float(ys))
            except ValueError:
                continue

    for name in names:
        data[name]["x"] = np.asarray(data[name]["x"], dtype=float)
        data[name]["y"] = np.asarray(data[name]["y"], dtype=float)

    return data, names


# ----------------------------------------------------------------------
# 2. Interpolate every spectrum onto one common energy grid
# ----------------------------------------------------------------------
def build_common_grid(data, series_names, e_min=None, e_max=None, n_points=400):
    """
    Determine a common energy grid spanning the overlap of all requested
    series (or a user-specified window), then interpolate every series
    onto it via linear interpolation. Returns (energy_grid, {name: y_interp}).
    """
    lo = max(data[name]["x"].min() for name in series_names)
    hi = min(data[name]["x"].max() for name in series_names)

    if e_min is not None:
        lo = max(lo, e_min)
    if e_max is not None:
        hi = min(hi, e_max)

    if lo >= hi:
        raise ValueError(
            f"No overlapping energy range found across series {series_names} "
            f"(computed lo={lo}, hi={hi}). Check --emin/--emax or your data."
        )

    grid = np.linspace(lo, hi, n_points)
    interp = {}
    for name in series_names:
        x, y = data[name]["x"], data[name]["y"]
        order = np.argsort(x)
        interp[name] = np.interp(grid, x[order], y[order])

    return grid, interp


# ----------------------------------------------------------------------
# 2b. Merge two or more reference series into one composite reference
# ----------------------------------------------------------------------
def merge_references(data, members, merged_name, n_points=400):
    """
    Build a single composite reference spectrum from several member
    reference series (e.g. S and ZnS -> ReducedS), by interpolating each
    member onto a shared grid spanning their overlap, then averaging them
    with equal weight.

    Rationale: when two references have near-degenerate spectral shapes
    (as S0 and S2- do at the S K-edge), fitting them independently is
    poorly constrained. Averaging them into one reference before the LCF
    fit avoids reporting two individually unreliable numbers, at the cost
    of no longer distinguishing S0 from S2- in the output. The combined
    fraction (and the MOS_low/MOS_high range) is what should be reported
    and interpreted, not the individual S0/S2- fit weights.

    Modifies and returns `data` with a new entry: data[merged_name].
    """
    for m in members:
        if m not in data:
            sys.exit(f"Cannot merge: reference series '{m}' not found in file.")

    lo = max(data[m]["x"].min() for m in members)
    hi = min(data[m]["x"].max() for m in members)
    if lo >= hi:
        raise ValueError(f"No overlapping energy range across merge members {members}.")

    grid = np.linspace(lo, hi, n_points)
    stacked = []
    for m in members:
        x, y = data[m]["x"], data[m]["y"]
        order = np.argsort(x)
        stacked.append(np.interp(grid, x[order], y[order]))

    merged_y = np.mean(np.vstack(stacked), axis=0)
    data[merged_name] = {"x": grid, "y": merged_y}
    return data


# ----------------------------------------------------------------------
# 3. Linear combination fit (non-negative, sum-to-one constrained)
# ----------------------------------------------------------------------
def lcf_fit(sample_y, reference_matrix, sum_weight=1000.0):
    """
    Fit sample_y as a non-negative linear combination of the columns of
    reference_matrix (shape: n_points x n_references), with weights
    constrained to sum to 1.

    The sum-to-1 constraint is enforced by appending one extra "phantom"
    row to both the reference matrix and the data vector:
        sum_weight * sum(w_i)  ==  sum_weight * 1
    A large sum_weight forces NNLS to respect the constraint tightly while
    still allowing a least-squares fit to the spectral shape.

    Returns: weights (n_references,), r_factor (float), fitted_curve (n_points,)
    """
    n_points, n_ref = reference_matrix.shape

    A_aug = np.vstack([reference_matrix, sum_weight * np.ones((1, n_ref))])
    b_aug = np.concatenate([sample_y, [sum_weight * 1.0]])

    weights, _ = nnls(A_aug, b_aug)

    fitted = reference_matrix @ weights
    residual = sample_y - fitted
    r_factor = np.sum(residual**2) / np.sum(sample_y**2)

    return weights, r_factor, fitted


# ----------------------------------------------------------------------
# 4. Main driver
# ----------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(
        description="LCF quantification of sulfur speciation from XES spectra, "
                     "with optional merging of spectrally near-degenerate references."
    )
    parser.add_argument("--input", required=True, help="Path to the tab-delimited data file.")
    parser.add_argument("--output", default="LCF_results.csv", help="Output CSV path for fit results.")

    parser.add_argument(
        "--no-merge",
        action="store_true",
        help="Disable merging: reproduce the original 4-component fit (CuSO4, Na2SO3, S, ZnS "
             "fit independently, single-point MOS). Default is merged mode.",
    )
    parser.add_argument(
        "--merge-members",
        nargs="+",
        default=["S", "ZnS"],
        help="Reference series to merge into one composite reference (default: S ZnS).",
    )
    parser.add_argument(
        "--merge-name",
        default="ReducedS",
        help="Name to give the merged composite reference (default: ReducedS).",
    )
    parser.add_argument(
        "--merge-ox-range",
        nargs=2,
        type=float,
        default=[-2, 0],
        metavar=("LOW", "HIGH"),
        help="Oxidation-state range [low high] spanned by the merged reference, used to "
             "compute MOS_low/MOS_high (default: -2 0, i.e. S2- to S0).",
    )

    parser.add_argument(
        "--oxidized-references",
        nargs="+",
        default=["CuSO4", "Na2SO3"],
        help="Names of the non-merged (oxidized-state) reference columns.",
    )
    parser.add_argument(
        "--oxidized-states",
        nargs="+",
        type=float,
        default=[6, 4],
        help="Formal oxidation state of each oxidized reference, matching --oxidized-references in order.",
    )

    parser.add_argument(
        "--samples",
        nargs="+",
        default=None,
        help="Names of the unknown sample columns to fit. Default: every column not used as a reference.",
    )
    parser.add_argument("--emin", type=float, default=None, help="Lower energy bound (eV) for the fit window.")
    parser.add_argument("--emax", type=float, default=None, help="Upper energy bound (eV) for the fit window.")
    parser.add_argument("--npoints", type=int, default=400, help="Number of points in the common interpolation grid.")
    parser.add_argument("--no-plot", action="store_true", help="Skip generating the fit-quality figure.")
    parser.add_argument("--plot-output", default="LCF_fits.png", help="Path to save the fit-overlay figure.")
    args = parser.parse_args()

    if len(args.oxidized_states) != len(args.oxidized_references):
        sys.exit(
            f"--oxidized-states has {len(args.oxidized_states)} values but "
            f"--oxidized-references has {len(args.oxidized_references)} entries. They must match 1:1 in order."
        )

    print(f"Reading {args.input} ...")
    data, all_names = load_xes_file(args.input)
    print(f"Found series: {all_names}")

    merge_enabled = not args.no_merge

    if merge_enabled:
        print(f"Merging {args.merge_members} -> '{args.merge_name}' (equal-weighted average)")
        data = merge_references(data, args.merge_members, args.merge_name, n_points=args.npoints)
        references = list(args.oxidized_references) + [args.merge_name]
        ox_low = dict(zip(args.oxidized_references, args.oxidized_states))
        ox_high = dict(zip(args.oxidized_references, args.oxidized_states))
        ox_low[args.merge_name] = args.merge_ox_range[0]
        ox_high[args.merge_name] = args.merge_ox_range[1]
        merged_members_used = list(args.merge_members)
    else:
        print("Merging disabled (--no-merge): using original 4-component reference set.")
        references = ["CuSO4", "Na2SO3", "S", "ZnS"]
        ox_low = ox_high = {"CuSO4": 6, "Na2SO3": 4, "S": 0, "ZnS": -2}
        merged_members_used = []

    for r in references:
        if r not in data:
            sys.exit(f"Reference series '{r}' not found in file. Available: {all_names}")

    print(f"References used in fit: {references}")

    exclude = set(references) | set(merged_members_used)
    samples = args.samples
    if samples is None:
        samples = [n for n in all_names if n not in exclude]
    print(f"Samples to fit: {samples}")

    results = []
    fitted_curves = {}

    for sample_name in samples:
        series_for_grid = references + [sample_name]
        grid, interp = build_common_grid(
            data, series_for_grid, e_min=args.emin, e_max=args.emax, n_points=args.npoints
        )

        ref_matrix = np.column_stack([interp[r] for r in references])
        sample_y = interp[sample_name]

        weights, r_factor, fitted = lcf_fit(sample_y, ref_matrix)

        mos_low = sum(w * ox_low[r] for r, w in zip(references, weights))
        mos_high = sum(w * ox_high[r] for r, w in zip(references, weights))

        row = {"sample": sample_name, "R_factor": r_factor}
        for r, w in zip(references, weights):
            row[r] = w
        if merge_enabled:
            row["MOS_low"] = mos_low
            row["MOS_high"] = mos_high
            row["MOS_mid"] = (mos_low + mos_high) / 2.0
        else:
            row["MOS"] = mos_low  # mos_low == mos_high when not merged
        results.append(row)
        fitted_curves[sample_name] = (grid, sample_y, fitted, dict(zip(references, weights)))

        weight_str = ", ".join(f"{r}={w:.3f}" for r, w in zip(references, weights))
        if merge_enabled:
            print(f"  {sample_name:10s}  R={r_factor:.5f}   MOS=[{mos_low:+.3f}, {mos_high:+.3f}]   {weight_str}")
        else:
            print(f"  {sample_name:10s}  R={r_factor:.5f}   MOS={mos_low:+.3f}   {weight_str}")

    df = pd.DataFrame(results)
    if merge_enabled:
        col_order = ["sample"] + references + ["MOS_low", "MOS_high", "MOS_mid", "R_factor"]
    else:
        col_order = ["sample"] + references + ["MOS", "R_factor"]
    df = df[col_order]
    df.to_csv(args.output, index=False, float_format="%.5f")
    print(f"\nResults written to {args.output}")
    if merge_enabled:
        print(
            f"Note: '{args.merge_name}' combines {args.merge_members} into one fraction because "
            f"their S K-edge features are too close to resolve independently. MOS_low/MOS_high "
            f"bracket the true value depending on the (unresolved) S0:S2- split within that pool."
        )

    # ------------------------------------------------------------------
    # Plot: one panel per sample, data vs. fit overlay
    # ------------------------------------------------------------------
    if not args.no_plot:
        n = len(samples)
        ncols = 2
        nrows = int(np.ceil(n / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(11, 2.6 * nrows), sharex=False)
        axes = np.atleast_1d(axes).flatten()

        for ax, sample_name in zip(axes, samples):
            grid, sample_y, fitted, w = fitted_curves[sample_name]
            ax.plot(grid, sample_y, "o", ms=2, color="black", label="data", alpha=0.6)
            ax.plot(grid, fitted, "-", lw=1.5, color="crimson", label="LCF fit")
            ax.set_title(sample_name, fontsize=10)
            ax.tick_params(labelsize=8)
            ax.legend(fontsize=7, loc="upper right")

        for ax in axes[n:]:
            ax.axis("off")

        fig.supxlabel("Energy (eV)", fontsize=10)
        fig.supylabel("Normalized intensity", fontsize=10)
        fig.tight_layout()
        fig.savefig(args.plot_output, dpi=200)
        print(f"Fit-quality figure written to {args.plot_output}")


if __name__ == "__main__":
    main()
