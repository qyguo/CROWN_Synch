# 2024 leading-jet VBF

Use separate build directories and the vbfhmm scope. Both configurations use
the same selected OS pair for jet cleaning and dimuon observables. The sum of
all good-muon charges is diagnostic only. Trigger, additional-lepton and b-tag
veto decisions remain downstream.

| CONFIG | Inclusive mass window (GeV) | Jet acceptance |
|---|---|---|
| vbfhmm_config_run3_SRSB_sync_v8 | 50–200 | No VBF filter, corrected pT >= 25 |
| vbfhmm_config_run3_baseline_vbf_srsb | 110–150 | Corrected pT > 25, leading VBF in nominal or a requested variation |

Run `python3 scripts/check_vbf_2024.py` from the repository root to verify
code generation. A production check also needs the Summer24 MUO and JME
payloads, including the regrouped JES sources and muon nominal/systup/systdown.

## Building templates

For each JES/JER histogram use that variation's is_vbf_leading, b counts,
jet kinematics and perjet_weight_v2. Apply nominal is_vbf_leading for the
central template. Do not count every retained entry as nominal. The six JER
regions use pre-smear corrected pT and absolute eta boundaries 1.93, 2.5, 3.0
and a 50 GeV split in the last two regions. The 2024 horn veto precedes JER,
so the endcap2lowpt variation has no surviving jets.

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
