# 2024 leading-jet VBF

Use separate build directories and the vbfhmm scope. Both configurations use
the same selected OS pair for jet cleaning and dimuon observables. The sum of
all good-muon charges is diagnostic only. Choose the highest scalar pT sum opposite-sign
pair before testing the mass window. No other pair is tried after a mass failure.
Trigger selection remains downstream. Only baseline requires zero additional
VHttH muons and electrons, fewer than two loose b jets and zero medium b jets.

| CONFIG | Inclusive mass window (GeV) | Jet acceptance |
|---|---|---|
| vbfhmm_config_run3_SRSB_sync_v8 | 50–200 | No VBF filter, corrected pT >= 25 |
| vbfhmm_config_run3_baseline_vbf_srsb | 110–150 | Corrected pT > 25, leading VBF in nominal or a requested variation |

Run `python3 scripts/check_vbf_2024.py` from the repository root to verify
code generation. A production check also needs the Summer24 MUO and JME
payloads, including the regrouped JES sources and muon nominal/systup/systdown.

## Building templates

Use is_vbf_baseline for the nominal template. For each JES/JER template use
is_vbf_baseline__SHIFT, jet kinematics and perjet_weight_v2 from that same
variation. AnyFilter accepts the union of those complete selections.
is_vbf_leading remains the pure kinematic classification used by dy_g.
JER uses pre-smear corrected pT and absolute eta boundaries 1.3, 2.5, 3.139.
The last two regions split at pT > 50 (high) versus <= 50 (low).
The 2024 horn veto stops at |eta| = 3.0, so the endcap2lowpt region can contribute.

## Recomputing per-jet weights

Both configurations save the MC inputs. The sample type supplied during
generation sets is_dyjets and is_wjets. Use the correct executable for each sample.
For a replacement payload with the same correction schema and jet definition,
run from the repository root with uproot, awkward, numpy and correctionlib installed.

```bash
python scripts/recompute_perjetweights.py -i mc.root -o weights.root --json data/perjetweights/v2/hmm_perjet_2024.json.gz
```

For a shifted baseline collection add e.g. `--shift jerbarrelUp` and choose
a separate output. The perjetweights friend contains run/lumi/event and
perjet_<key> with the original entry order. Use the input tree's
good_jet_collection to index Jet_pt_corrected, Jet_eta and Jet_genJetIdx.
The DY inputs also include dimuon_fsr_kit_bsc_pt and is_vbf_leading.
The number of selected indices gives njet. Reweighting cannot recover events
discarded by the original selection.

Multiply the MC base weight once by perjet_weight_v2. Its DY or W term
is already included. For perjet nuisance templates replace that scalar with
the corresponding element of perjet_weights_v2, ordered as in
data/perjetweights/v2/variation_order.json. Do not double count DY normalization.
The fit uses an any-pair DY flag, whereas this analysis explicitly uses
the leading pair. Check closure and JEC compatibility before production.

For scale templates use scripts/vbf_theory.py scale_ratios per event, fill
six separate signed-weight histograms, then call scale_up_down on bin sums.
The existing qcd_unc_up/down are event-level diagnostics only. For PDF templates
use LHE_pdf_weights and the sample PDF metadata to identify central, alpha_s
and PDF members. Normalize the members as specified for that sample, histogram
each one and call pdf_up_down with the appropriate prescription. Empty arrays
indicate unavailable weights. Do not infer the set from the vector length.
