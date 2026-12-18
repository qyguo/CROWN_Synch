# VBF DNN templates for Combine

Run from the skim_debug checkout with the same uproot 5 environment as the skim.
Input is the directory containing the scored ROOT files of one era. Check the
filenames in scripts/combine_vbf_2024.json first. In particular, verify the
generator, fiducial cuts, normalization and tune for both shower pairs. Different
Mjj generation cuts can bias the comparison. Do not use an amcatnlo vs powheg
comparison as a pure shower nuisance.

    python3 scripts/combine_vbf.py -i "$DNN_DIR" -o shapes -y 2024 --config scripts/combine_vbf_2024.json

Defaults reproduce the three Domain scripts' process grouping, dnn_t binning,
110–150 GeV window and inclusive 115–135 GeV SR. SB is the complement in the
window. Run once per era. Override --mass or --score for older trees.
Use --no-shifts for nominal trees plus weight and alternative variations.
--jet-weights multiplies eventWeight by w_perjet for MC and also w_DY for DY.
Omit it if these factors are already included. Data always has unit weight.

The files mapping replaces the defaults. List each component once within a
process. Never include a merged file alongside its components. DYJ01 and DYJ2
both read the already stitched fail/pass samples, split at two gen matches.
Shifted DY trees must retain n_jets_matched_genjet. The updated skim carries the
nominal label for each event into its shifted selections. For older files rerun
the DY skim and scoring or use --no-shifts. An event migrating into VBF may be
missing entirely from the nominal DNN tree.

Each region gets a ROOT file and JSON inventory. Inspect warnings and negative
bins before fitting. Rebin sparse or negative distributions. PDFX fits that
cannot be made are reported. Incomplete ratios are omitted for the whole
process, never for just the affected rows. If a process mixes generators or PDF
sets, split it into compatible components before deriving uncertainties.
The code assumes the same member numbering within a process. No PDF set
identification is attempted from vector length.

Use separate shape references for each channel and the usual
$PROCESS and $PROCESS_$SYSTEMATIC patterns. The following nuisance names
are available when the corresponding inputs exist. P denotes the process name.

* Every paired shifted tree keeps its suffix, e.g. jerbarrel and jesAbsolute.
  The shifted tree supplies the score, event selection and weights.
* id_MuonEff, iso_MuonEff, pileup and alphaS use relative weights. A 101-member
  PDF set may lack alphaS. Add pairs of existing relative branch names in
  ratios, e.g. {"trigger":["trg_ratio_up","trg_ratio_down"]} only if provided.
  Nominal SF values alone do not define trigger, b-tag or jet-weight variations.
* ISR and FSR use four PS_weights entries in ISR Up, FSR Up, ISR Down, FSR Down
  order. No four-entry vector means no corresponding pair.
* VBFPS and EWKPS retain the alternative rate and shape. Down is twice
  nominal minus alternative, floored at zero. Do not combine with direct PS
  for the same effect. Set the corresponding alternative to null to disable.
* --no-dy-shifts skips only DY JES/JER. In normal mode the DY gen-match
  label stays fixed while the shifted tree provides the DNN score and selection.
* The 2024 JSON expects the two signal sums in theory_sums/ relative to
  your working directory. Use alphaSAcceptance for acceptance-only alphaS.
  Process_HTXS_code histograms partition the nominal distribution for checks.
  They are not nuisance templates. Supply calibrated stxs tables for THUs.
* Choose QCDscale_P (six-point envelope including nominal) OR LHERenP and
  LHEFacP. The central-normalized 8/9 grid is combined before taking extrema.
* For a verified 100-member error set choose pdf_hessian_P or pdf_replicas_P,
  or the corresponding three PDFP_hessian0/1/2 or PDFP_replicas0/1/2
  nuisances from pdfx.py. PDFX1/2 preserve the regional integral.
  pdf_envelope_P is a diagnostic alternative. Choose the prescription from
  the actual LHA IDs. Do not combine alternative recipes. alphaS is separate.
* For acceptance-only PDF and scale, set sums to a mapping from each input
  filename including .root to its inclusive JSON from lhe_sums.py. This
  replaces full PDF/scale variations for those inputs. With 103 members it
  also provides alphaSAcceptance for the 0.116/0.120 pair rescaled to 0.0015.
  Choose this instead of alphaS when inclusive variations are covered elsewhere.
* stxs maps process to nuisance to HTXS_stage1_2_cat_pTjet30GeV string code
  to [up multiplier, down multiplier]. Supply calibrated coefficients for every
  observed code. HTXS category labels alone do not provide theory variations.
  Leave empty for MC scale/PDF only. Check overlaps with inclusive theory terms.

Example for a card with process columns qqH_hmm EWKZ, choosing alternative
sample shapes. Adjust the file path and columns for the actual card.

    shapes * SR shapes/vbf_ch3_vbfHmm_dnn_t_SR_2024_domain_withSyst_splitDY.root $PROCESS $PROCESS_$SYSTEMATIC
    VBFPS shape 1 -
    EWKPS shape - 1

For direct PS on qqH_hmm replace the VBFPS line with ISR and FSR rows.
Use distinct nuisance names or Combine nuisance edits where different
processes or years must be uncorrelated. Statistical errors on nominal
histograms are sum of squared event weights. Derived theory shapes carry
scaled nominal errors. Use nominal errors for autoMCStats.

HTXS_code_scale0..5 are category-resolved DNN yields for the six coherent
MC scale points in grid order 0,1,3,5,7,8 (nine-member grid). Sum categories
at each common scale point before taking envelopes. These projections are
diagnostics, not independent WG migration nuisances.

## VBF THU

The 2024 config enables vbf_thu. vbf_thu_2020.json contains the signed
[Up, Down] outputs from Bertella and Haddad, DOI 10.5281/zenodo.4354861,
qq2Hqq_uncert_scheme.cpp, vbf_uncert_stage_1_1(source, code, +/-1),
sources 0 through 9, codes 200 through 224. The active MIXED prescription
uses stxs_acc times uncert_deltas divided by hjets_xsec. Only the fine
Stage 1.2 branch is used for these ten sources. This is the supplied 2020
reference applied to 2024, without a new 13.6 TeV calibration. Check overlap
of YIELD with inclusive cross section and migration terms with scale
variations before fitting. This payload covers qqH only.

By default HTXS projections are checked internally and excluded from the ROOT
and JSON inventories. Use --htxs-diagnostics to include them. The 2024 config
enables THU_VBF_* and THU_ggH_* pairs. For ggH, ggh_thu selects CROWN's
qcd_ggF_uncert_2017 nine-source reference using HTXS_stage_1_pTjet30,
HTXS_njets30 and HTXS_Higgs_pt. This is a legacy prescription applied to
2024. VBF3j is included alongside VBF2j. Avoid duplicating scale effects
with independent LHE scale nuisances. Use $PROCESS_$SYSTEMATIC in each
region's shape file.

## Compare old, A and B

Run bash scripts/run_pdf_comparison_2024.sh all from the checkout with theory_sums/.
DY JES/JER are enabled by default for old, A, B and all. Only set DY_SHIFTS=0 for legacy inputs. Override DNN_DIR and OUTPUT_DIR as needed.
Both programs take --pdf-mode old|A|B|all (default old). Use both regions.
Each card uses a separate ROOT file. The unsuffixed card is old. Do not fit
several versions simultaneously. The group definitions follow active nuisances.

A keeps the exact Hessian rate per region. It subtracts the first-order rate
from each signed member response, projects onto yield-centered linear and
quadratic shapes orthogonal under inverse sumw2, and adds the coefficients
in quadrature separately. It assumes shared directions across SR and SB.
It discards correlations between coefficients and residual components.

B uses SVD of the signed member-by-bin matrix across SR and SB. Keep full
rank to reproduce the Hessian covariance before rebinning. Use --pca-components
on combine_vbf.py only to test truncation. The JSON pdf_closure reports
absolute yield sigmas and relative Frobenius covariance residuals. B modes
are year-specific because separately fitted bases cannot be identified by
index across years. For a correlated multi-era fit use a joint decomposition.
