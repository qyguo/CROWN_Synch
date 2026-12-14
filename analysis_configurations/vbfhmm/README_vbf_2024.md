# 2024 leading-jet VBF

Use separate build directories and the vbfhmm scope. Both configurations use
the same selected OS pair for jet cleaning and dimuon observables. The sum of
all good-muon charges is diagnostic only. Choose the highest scalar pT sum opposite-sign
pair before testing the mass window. No other pair is tried after a mass failure.
Trigger selection remains downstream. In both configs is_vbf_leading includes the dijet cuts,
zero extra VHttH muons and electrons, fewer than two loose b jets and zero medium
b jets. Only baseline filters on this flag. Sync retains failing entries.

trg_single_mu24 matches the two Higgs candidates. Above 26 GeV, trigger SFs
use Tight ID/Tight PF isolation below 30 GeV and Medium ID/Medium PF isolation
at or above 30 GeV. Verify both correction names in the Summer24 payload.
The high-pT selection still uses loose newIso.

IsoMu24_event_sf_approx stores the plateau approximation. For two corrected
muons above 26 GeV it is 1 - (1 - sf1)(1 - sf2). For one eligible muon it is
that muon’s SF. For no eligible muons or data it is 1. This diagnostic is
independent of the actual trigger decision and is not multiplied automatically.

| CONFIG | Inclusive mass window (GeV) | Jet acceptance |
|---|---|---|
| vbfhmm_config_run3_SRSB_sync_v8 | 50–200 | No VBF filter, corrected pT >= 25 |
| vbfhmm_config_run3_baseline_vbf_srsb | 110–150 | Corrected pT > 25, leading VBF in nominal or a requested variation |

Run `python3 scripts/check_vbf_2024.py` from the repository root to verify
code generation. A production check also needs the Summer24 MUO and JME
payloads, including the regrouped JES sources and muon nominal/systup/systdown.

## Building templates

Use is_vbf_leading for the nominal template. For each JES/JER template use
is_vbf_leading__SHIFT, jet kinematics and the three independent factors from that same
variation. AnyFilter accepts the union of those complete selections.
dy_g uses the same full is_vbf_leading decision, including vetoes.
JER uses pre-smear corrected pT and absolute eta boundaries 1.3, 2.5, 3.139.
The last two regions split at pT > 50 (high) versus <= 50 (low).
The 2024 horn veto stops at |eta| = 3.0, so the endcap2lowpt region can contribute.

## Recomputing per-jet weights

Both configurations save the MC inputs. No sample flags are needed.
For a replacement payload with the same correction schema and jet definition,
run from the repository root with uproot, awkward, numpy and correctionlib installed.

```bash
python scripts/recompute_perjetweights.py -i mc.root -o weights.root --json data/perjetweights/v2/hmm_perjet_2024.json.gz
```

Baseline saves only nominal good_jet_pt and good_jet_eta, plus good_jet_genmatched
for MC, in descending corrected pT order. The friend script detects this layout.
The precomputed shifted scalar weights remain available, but a new payload
cannot be evaluated on shifted collections without the original full inputs.
Sync retains full jet vectors and indices. Use --shift only for older files
with full shifted collections.
The DY inputs also include dimuon_fsr_kit_bsc_pt and is_vbf_leading.
The number of selected indices gives njet. Reweighting cannot recover events
discarded by the original selection.

Each MC event stores w_perjet (product over selected jets), w_DY (dy_g),
and w_wjets (wjets_g) separately. All three scalars are 1 for data.
The corresponding MC _variations vectors follow data/perjetweights/v2/variation_order.json.
Only nominal jets have variation vectors. Each jet shift re-evaluates the three scalars only. The friend uses scalar
branches like w_DY__stat_rep00_up for the chosen collection.
Choose the applicable factors downstream, using the same replica key.
The fit uses an any-pair flag, whereas this analysis uses the leading pair
and additional vetoes. Validate DY closure and JEC compatibility before production.
For older sync ntuples the script reapplies the vetoes when their counts
are present. With no counts it assumes is_vbf_leading already includes them.

For scale templates use scripts/vbf_theory.py scale_ratios per event, fill
six separate signed-weight histograms, then call scale_up_down on bin sums.
The existing qcd_unc_up/down are event-level diagnostics only. For PDF templates
use LHE_pdf_weights and the sample PDF metadata to identify central, alpha_s
and PDF members. Normalize the members as specified for that sample, histogram
each one and call pdf_up_down with the appropriate prescription. Empty arrays
indicate unavailable weights. Do not infer the set from the vector length.

Both loaders read the original payload and convert only integer njet inputs
in dy_g and wjets_g to real in memory for correctionlib 2.2.2 compatibility.
The C++ loader caches the parsed correction set across jet variations.
