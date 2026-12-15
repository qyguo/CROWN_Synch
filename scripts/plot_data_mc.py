#!/usr/bin/env python3

import argparse
from xs_lumi import LUMI
import os
from collections import OrderedDict

import numpy as np
import pandas as pd
import uproot

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator

try:
    import mplhep as hep
    HAS_MPLHEP = True
except Exception:
    hep = None
    HAS_MPLHEP = False


YEARS = OrderedDict(
    (year, {"input_dir": f"/eos/user/q/qguo/vbfhmm/{year}_Horn/skimmed_ntuples/SRSB_fast/",
            "lumi": LUMI[year]/1000})
    for year in ("2024", "2025", "2026")
)


CATEGORIES = OrderedDict({
    "qqH_hmm": ["VBFHToMuMu_M125.root"],
    "ggH_hmm": ["GluGluHToMuMu_M125.root"],
    "DY": ["DY_105To160_Fil-VBF_passvbffilter.root", "DY_105To160_Inc_failvbffilter.root"],
    #"DY": ["DY_105To160.root"],
    "EWKZ": ["EWK_LLJJ_M105To160.root"],
    "Top": ["ST_tW_antitop.root", "ST_tW_top.root", "TTTo2L2Nu.root"],
    "VV": ["ZZTo2L2Q.root", "ZZTo2L2Nu.root", "ZZTo4L.root", "WZTo3LNu.root", "WZTo2L2Q.root", "WWTo2L2Nu.root"],
    #"data_obs": ["data_simpleHornVeto.root"],
    "data_obs": ["data.root"],
})


BACKGROUND_ORDER = ["VV", "Top", "EWKZ", "DY"]
SIGNAL_ORDER = ["qqH_hmm", "ggH_hmm"]
DATA_CATEGORY = "data_obs"


FEATURES = OrderedDict({
    "diMufsr_kit_BSC_mass": {"label": r"$m_{\mu\mu}$ [GeV]", "bins": (40, 110.0, 150.0)},
    "diMu-mass_resolution_abs": {"label": r"$\sigma(m_{\mu\mu})$ [GeV]", "bins": (40, 0.0, 6.0)},
    "diMu-mass_resolution": {"label": r"$\sigma(m_{\mu\mu})/m_{\mu\mu}$", "bins": (40, 0.0, 0.08)},
    "dijet_mass": {"label": r"$m_{jj}$ [GeV]", "bins": [0, 200, 400, 600, 800, 1000, 1200, 1600, 2000, 3000, 5000]},
    "log_dijet_mass": {"label": r"$\log(m_{jj})$", "bins": (40, 4.5, 9.0)},
    "z_star": {"label": r"$z^*$", "bins": (80, -5.0, 5.0)},
    "R_pT": {"label": r"$R_{p_T}$", "bins": (40, 0.0, 2.0)},
    "delta_eta_jj": {"label": r"$\Delta\eta_{jj}$", "bins": (40, 0.0, 10.0)},
    "SoftActivityJetNjets5": {"label": r"soft activity jets", "bins": np.arange(-0.5, 15.5, 1.0).tolist()},
    "min_delta_eta_dimu_jets": {"label": r"min $\Delta\eta(\mu\mu,j)$", "bins": (40, 0.0, 8.0)},
    "diMufsr_kit_BSC_pt": {"label": r"$p_T^{\mu\mu}$ [GeV]", "bins": (40, 0.0, 400.0)},
    "diMufsr_kit_BSC_eta": {"label": r"$\eta_{\mu\mu}$", "bins": (40, -5.0, 5.0)},
    "log_diMufsr_kit_BSC_pt": {"label": r"$\log(p_T^{\mu\mu})$", "bins": (40, 0.0, 7.0)},
    "jet1_pt": {"label": r"leading jet $p_T$ [GeV]", "bins": (40, 0.0, 500.0)},
    "jet1_eta": {"label": r"leading jet $\eta$", "bins": (40, -5.0, 5.0)},
    "jet1_phi": {"label": r"leading jet $\phi$", "bins": (40, -3.2, 3.2)},
    "jet2_pt": {"label": r"subleading jet $p_T$ [GeV]", "bins": (40, 0.0, 300.0)},
    "jet2_eta": {"label": r"subleading jet $\eta$", "bins": (40, -5.0, 5.0)},
    "jet2_phi": {"label": r"subleading jet $\phi$", "bins": (40, -3.2, 3.2)},
})


COLORS = {
    "DY": "#f4a261",
    "EWKZ": "#2a9d8f",
    "Top": "#457b9d",
    "VV": "#8d99ae",
    "qqH_hmm": "#d62828",
    "ggH_hmm": "#6a4c93",
    "data_obs": "black",
}


def parse_args():
    parser = argparse.ArgumentParser(
        description="Draw CMS-style feature distributions separately for 2024, 2025, and 2026.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--year",
        choices=["2024", "2025", "2026", "both", "all"],
        default=None,
        help=("Convenience option for one year. 'both' keeps the old 2024+2025 "
              "behavior; 'all' plots all three years. Overrides --years when set."),
    )
    parser.add_argument(
        "--years",
        default="2024,2025,2026",
        help="Comma-separated years to plot (for example: 2024,2026).",
    )
    parser.add_argument("--input-dir-2024", default=YEARS["2024"]["input_dir"])
    parser.add_argument("--input-dir-2025", default=YEARS["2025"]["input_dir"])
    parser.add_argument("--input-dir-2026", default=YEARS["2026"]["input_dir"])
    parser.add_argument("--tree", default="data_two_jet_m110To150_VBF")
    parser.add_argument("--output-dir", default="cms_feature_plots")
    parser.add_argument("--weight-branch", default="eventWeight")
    parser.add_argument("--category-index", type=int, default=3,
                        help="Require cate_index to this value. Use -999 to disable.")
    parser.add_argument("--mass-branch", default="diMufsr_kit_BSC_mass")
    parser.add_argument("--mass-min", type=float, default=None)
    parser.add_argument("--mass-max", type=float, default=None)
    parser.add_argument("--variables", default="all",
                        help="Comma-separated variables, or all.")
    parser.add_argument("--multiply-lumi", action="store_true",
                        help="Multiply MC eventWeight by the year luminosity. Leave off if eventWeight is already normalized.")
    parser.add_argument("--normalize-mc-to-data", action="store_true",
                        help="Scale total MC background to data in each plot.")
    parser.add_argument("--signal-scale", type=float, default=1.0,
                        help="Scale signal overlays for visibility.")
    parser.add_argument("--ratio-ymin", type=float, default=0.4)
    parser.add_argument("--ratio-ymax", type=float, default=1.6)
    parser.add_argument("--formats", default="png,pdf")
    parser.add_argument("--skip-missing", action="store_true", default=True)
    return parser.parse_args()


def format_yield(value):
    value = float(value)
    if not np.isfinite(value):
        return "nan"
    abs_value = abs(value)
    if abs_value >= 1.0e6:
        return f"{value:.2e}"
    if abs_value >= 1000.0:
        return f"{value:.0f}"
    if abs_value >= 10.0:
        return f"{value:.1f}"
    return f"{value:.2f}"


def bins_to_edges(bins):
    if isinstance(bins, (list, tuple, np.ndarray)) and len(bins) == 3 and isinstance(bins[0], int):
        n_bins, low, high = bins
        return np.linspace(float(low), float(high), int(n_bins) + 1)
    return np.asarray(bins, dtype=float)


def safe_name(name):
    return name.replace("/", "_").replace(" ", "_").replace("-", "m")


def branches_for_variables(variables, weight_branch, mass_branch, category_index):
    branches = set(variables)
    branches.add(weight_branch)
    branches.add(mass_branch)
    # Always load these branches because they are needed by the 2025-only
    # forward low-pT jet event veto, even when they are not being plotted.
    branches.update({"jet1_pt", "jet1_eta", "jet2_pt", "jet2_eta"})
    if category_index != -999:
        branches.add("cate_index")
    return sorted(branches)


def read_category(input_dir, category, files, tree_name, branches, args):
    required = set(branches)
    if category == DATA_CATEGORY:
        required.discard(args.weight_branch)
    else:
        required.update(weight_columns(category, args))
    frames = []
    for fname in files:
        path = os.path.join(input_dir, fname)
        if not os.path.exists(path):
            print(f"[WARNING] missing {category}: {path}", flush=True)
            continue

        try:
            with uproot.open(path) as root_file:
                if tree_name not in root_file:
                    print(f"[WARNING] tree {tree_name} not found in {path}", flush=True)
                    continue
                tree = root_file[tree_name]
                available = set(tree.keys())
                missing = sorted(required - available)
                if missing:
                    raise KeyError(f"Missing branches: {missing}")
                frame = pd.DataFrame(tree.arrays(sorted(required), library="np", how=dict))
        except Exception as exc:
            raise RuntimeError(f"Failed to read {path}: {exc}") from exc

        frame["category"] = category
        frame["source_file"] = fname
        frames.append(frame)

    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True)


def apply_selection(df, year, args):
    if df.empty:
        return df
    out = df.copy()
    if args.category_index != -999 and "cate_index" in out.columns:
        out = out[out["cate_index"] == args.category_index].copy()
    if args.mass_min is not None and args.mass_branch in out.columns:
        out = out[out[args.mass_branch] >= args.mass_min].copy()
    if args.mass_max is not None and args.mass_branch in out.columns:
        out = out[out[args.mass_branch] <= args.mass_max].copy()

    # For 2025 only, veto the whole event if either of the two leading jets
    # has pT < 50 GeV and lies in the forward region 3 < |eta| < 5.
    if year == "2025":
        required = {"jet1_pt", "jet1_eta", "jet2_pt", "jet2_eta"}
        missing = required.difference(out.columns)
        if missing:
            raise RuntimeError(
                "Cannot apply the 2025 forward low-pT jet veto; "
                f"missing branches: {sorted(missing)}"
            )

        jet1_veto = (
            (out["jet1_pt"] < 50.0)
            & (out["jet1_eta"].abs() > 3.0)
            & (out["jet1_eta"].abs() < 5.0)
        )
        jet2_veto = (
            (out["jet2_pt"] < 50.0)
            & (out["jet2_eta"].abs() > 3.0)
            & (out["jet2_eta"].abs() < 5.0)
        )
        event_veto = jet1_veto | jet2_veto
        n_before = len(out)
        n_vetoed = int(event_veto.sum())
        out = out.loc[~event_veto].copy()
        print(
            f"[INFO] 2025 forward low-pT jet veto: removed "
            f"{n_vetoed}/{n_before} events; {len(out)} remain",
            flush=True,
        )
    return out


def load_year(year, args, variables):
    input_dir = getattr(args, f"input_dir_{year}")
    branches = branches_for_variables(variables, args.weight_branch, args.mass_branch, args.category_index)
    frames = []

    for category, files in CATEGORIES.items():
        frame = read_category(input_dir, category, files, args.tree, branches, args)
        if frame.empty:
            continue
        frame = apply_selection(frame, year, args)
        frames.append(frame)
        print(f"[INFO] {year} {category}: {len(frame)} events", flush=True)

    if not frames:
        raise RuntimeError(f"No events loaded for {year}. Check paths, filenames, and tree name.")
    return pd.concat(frames, ignore_index=True)


def clean_values(values, weights, edges):
    values = np.asarray(values, dtype=float)
    weights = np.asarray(weights, dtype=float)
    good = np.isfinite(values) & np.isfinite(weights)
    values = values[good]
    weights = weights[good]
    if values.size == 0:
        return values, weights

    eps = np.finfo(float).eps
    values = np.clip(values, edges[0] + eps, edges[-1] - eps)
    return values, weights


def weighted_hist(values, weights, edges):
    values, weights = clean_values(values, weights, edges)
    hist, _ = np.histogram(values, bins=edges, weights=weights)
    sumw2, _ = np.histogram(values, bins=edges, weights=weights * weights)
    return hist, sumw2


def weight_columns(category, args):
    columns = [args.weight_branch, "w_perjet"]
    if category == "DY":
        columns.append("w_DY")
    if len(set(columns)) != len(columns):
        raise ValueError("Choose a base weight without the jet corrections")
    return columns


def category_weights(df, category, year, args):
    weights = np.ones(len(df), dtype=float)
    if category == DATA_CATEGORY:
        return weights
    for col in weight_columns(category, args):
        weights *= df[col].to_numpy(dtype=float)
    if args.multiply_lumi:
        weights *= YEARS[year]["lumi"]
    if not np.isfinite(weights).all():
        raise ValueError(f"Nonfinite weights in {category} ({year})")
    return weights


def draw_cms_label(ax, year):
    lumi = YEARS[year]["lumi"]
    if HAS_MPLHEP:
        hep.cms.label("Preliminary", data=True, lumi=lumi, com=13.6, ax=ax)
    else:
        ax.text(0.0, 1.01, "CMS Preliminary", transform=ax.transAxes,
                ha="left", va="bottom", fontsize=15, fontweight="bold")
        ax.text(1.0, 1.01, f"{lumi:.2f} fb$^{{-1}}$ (13.6 TeV)", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=12)


def plot_variable(df, year, variable, cfg, args):
    edges = bins_to_edges(cfg["bins"])
    centers = 0.5 * (edges[:-1] + edges[1:])
    widths = np.diff(edges)
    xlabel = cfg.get("label", variable)

    bkg_hists = []
    bkg_sumw2 = []
    bkg_names = []
    bkg_colors = []

    for category in BACKGROUND_ORDER:
        sub = df[df["category"] == category]
        if sub.empty or variable not in sub.columns:
            hist = np.zeros(len(edges) - 1)
            sumw2 = np.zeros(len(edges) - 1)
        else:
            weights = category_weights(sub, category, year, args)
            hist, sumw2 = weighted_hist(sub[variable].values, weights, edges)
        bkg_hists.append(hist)
        bkg_sumw2.append(sumw2)
        bkg_names.append(category)
        bkg_colors.append(COLORS.get(category, "gray"))

    bkg_hists = np.asarray(bkg_hists)
    bkg_sumw2 = np.asarray(bkg_sumw2)
    total_bkg = np.sum(bkg_hists, axis=0)
    total_bkg_sumw2 = np.sum(bkg_sumw2, axis=0)

    data = df[df["category"] == DATA_CATEGORY]
    if data.empty or variable not in data.columns:
        data_hist = np.zeros(len(edges) - 1)
        data_sumw2 = np.zeros(len(edges) - 1)
    else:
        data_hist, data_sumw2 = weighted_hist(
            data[variable].values,
            np.ones(len(data), dtype=float),
            edges,
        )

    mc_scale = 1.0
    if args.normalize_mc_to_data and total_bkg.sum() > 0:
        mc_scale = data_hist.sum() / total_bkg.sum()
        bkg_hists = bkg_hists * mc_scale
        bkg_sumw2 = bkg_sumw2 * mc_scale * mc_scale
        total_bkg = np.sum(bkg_hists, axis=0)
        total_bkg_sumw2 = np.sum(bkg_sumw2, axis=0)

    if HAS_MPLHEP:
        plt.style.use(hep.style.CMS)

    fig, (ax, rax) = plt.subplots(
        2, 1,
        figsize=(8, 8),
        sharex=True,
        gridspec_kw={"height_ratios": [3.4, 1.0], "hspace": 0.05},
    )

    total_err = np.sqrt(total_bkg_sumw2)
    bottom = np.zeros_like(total_bkg)
    for name, hist, color in zip(bkg_names, bkg_hists, bkg_colors):
        ax.bar(
            edges[:-1],
            hist,
            width=widths,
            bottom=bottom,
            align="edge",
            color=color,
            edgecolor="black",
            linewidth=0.4,
            label=f"{name} ({format_yield(np.sum(hist))})",
            zorder=1,
        )
        bottom = bottom + hist

    bkg_low = np.clip(total_bkg - total_err, 0.0, None)
    bkg_high = total_bkg + total_err
    ax.fill_between(
        edges,
        np.r_[bkg_low, bkg_low[-1]],
        np.r_[bkg_high, bkg_high[-1]],
        step="post",
        facecolor="none",
        edgecolor="black",
        hatch="////",
        linewidth=0.0,
        label=f"Bkg. stat. unc. ({format_yield(np.sum(total_bkg))})",
        zorder=2,
    )

    for category in SIGNAL_ORDER:
        sub = df[df["category"] == category]
        if sub.empty or variable not in sub.columns:
            continue
        weights = category_weights(sub, category, year, args) * args.signal_scale * mc_scale
        hist, _ = weighted_hist(sub[variable].values, weights, edges)
        label = f"{category} ({format_yield(np.sum(hist))})"
        if args.signal_scale != 1.0:
            label = f"{category} x {args.signal_scale:g} ({format_yield(np.sum(hist))})"
        ax.step(
            edges,
            np.r_[hist, hist[-1]],
            where="post",
            linewidth=2.0,
            color=COLORS.get(category, "red"),
            label=label,
            zorder=4,
        )

    data_err = np.sqrt(data_sumw2)
    ax.errorbar(
        centers,
        data_hist,
        yerr=data_err,
        xerr=0.5 * widths,
        fmt="o",
        color="black",
        markersize=4,
        linewidth=1.0,
        label=f"Data ({format_yield(np.sum(data_hist))})",
        zorder=5,
    )

    draw_cms_label(ax, year)
    ax.set_ylabel("Events")
    ax.set_yscale("linear")
    ymax = max(np.max(data_hist + data_err) if len(data_hist) else 0.0,
               np.max(total_bkg + total_err) if len(total_bkg) else 0.0)
    ax.set_ylim(0.0, max(1.0, ymax * 1.55))
    ax.legend(ncol=2, fontsize=10, frameon=False)
    ax.text(0.03, 0.91, f"{year}, VBF category", transform=ax.transAxes,
            ha="left", va="top", fontsize=12)
    if args.normalize_mc_to_data:
        ax.text(0.03, 0.84, f"MC normalized to data, scale={mc_scale:.3g}",
                transform=ax.transAxes, ha="left", va="top", fontsize=10)

    ratio = np.divide(data_hist, total_bkg, out=np.full_like(data_hist, np.nan), where=total_bkg > 0)
    ratio_err = np.divide(data_err, total_bkg, out=np.full_like(data_hist, np.nan), where=total_bkg > 0)
    mc_rel_err = np.divide(total_err, total_bkg, out=np.zeros_like(total_bkg), where=total_bkg > 0)

    rax.fill_between(
        edges,
        np.r_[np.clip(1.0 - mc_rel_err, 0.0, None), np.clip(1.0 - mc_rel_err, 0.0, None)[-1]],
        np.r_[1.0 + mc_rel_err, (1.0 + mc_rel_err)[-1]],
        step="post",
        color="gray",
        alpha=0.35,
        linewidth=0,
        label="Bkg. stat. unc.",
    )
    rax.errorbar(
        centers,
        ratio,
        yerr=ratio_err,
        xerr=0.5 * widths,
        fmt="o",
        color="black",
        markersize=4,
        linewidth=1.0,
    )
    rax.axhline(1.0, color="black", linewidth=1.0)
    rax.set_ylim(args.ratio_ymin, args.ratio_ymax)
    rax.set_ylabel("Data/MC")
    rax.set_xlabel(xlabel)

    for axis in [ax, rax]:
        axis.tick_params(direction="in", top=True, right=True)
        axis.xaxis.set_minor_locator(AutoMinorLocator())
        axis.yaxis.set_minor_locator(AutoMinorLocator())

    output_year_dir = os.path.join(args.output_dir, year)
    os.makedirs(output_year_dir, exist_ok=True)
    for fmt in [x.strip() for x in args.formats.split(",") if x.strip()]:
        outpath = os.path.join(output_year_dir, f"{safe_name(variable)}.{fmt}")
        fig.savefig(outpath, bbox_inches="tight")
        print("[INFO] wrote", outpath, flush=True)
    plt.close(fig)


def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    if args.year == "all":
        years = list(YEARS)
    elif args.year == "both":
        years = ["2024", "2025"]
    elif args.year in YEARS:
        years = [args.year]
    else:
        years = [x.strip() for x in args.years.split(",") if x.strip()]
    variables = list(FEATURES.keys())
    if args.variables.lower() != "all":
        variables = [x.strip() for x in args.variables.split(",") if x.strip()]
        missing = [x for x in variables if x not in FEATURES]
        if missing:
            raise RuntimeError(f"Unknown variables: {missing}")

    for year in years:
        if year not in YEARS:
            raise RuntimeError(f"Unknown year {year}. Known years: {list(YEARS)}")
        YEARS[year]["input_dir"] = getattr(args, f"input_dir_{year}")

        print(f"\n[INFO] Loading year {year} from {YEARS[year]['input_dir']}", flush=True)
        df = load_year(year, args, variables)
        for variable in variables:
            if variable not in df.columns:
                print(f"[WARNING] skip {year} {variable}: branch not loaded", flush=True)
                continue
            plot_variable(df, year, variable, FEATURES[variable], args)


if __name__ == "__main__":
    main()
