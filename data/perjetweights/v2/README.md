# TAMU per-jet weights + DY process factor (H→μμ, 2024–2026)

These are the per-jet data/MC maps and the DY / W+jets event factors from the jet-issues talk. . Each year has one correctionlib file (schema v2, gzipped). All three files have the same corrections,
inputs and key names.

| file | fit tag | stat variations |
|---|---|---|
| `hmm_perjet_2024.json.gz` | v5q70nr2tf6 | 10 replicas |
| `hmm_perjet_2025.json.gz` | v25q70nr2tf6 | 10 replicas |
| `hmm_perjet_2026.json.gz` | v26q70nr2tf6 (preliminary, 2024 MC) | 10 replicas |

**Version 2 (2026-10-29)**: the statistical uncertainty is now 10 replicas (`stat_rep00`–`stat_rep09`) instead of the ~600
eigenvectors of version 1. Nominal values and non-closure variations are unchanged. Version 1 is kept in `old_eig_20261026/`.


## Corrections

| name | inputs | applied to |
|---|---|---|
| `jet_weight` | `syst` (str), `gen_matched` (int), `eta`, `pt` | every MC jet of every process (signal included). The event weight is the product over the analysis jets |
| `dy_g` | `syst`, `is_vbf` (int), `njet` (int), `ptll` | DY MC. This is g_DY × k_DY (k_DY is already included). It **replaces** any other DY p<sub>T</sub><sup>ℓℓ</sup>/N<sub>jet</sub> reweighting or DY jet-category normalisation |
| `wjets_g` | `syst`, `njet` (int) | W+jets MC (class 0 = 1) |

MC event weight: `w = w_base × Π_jets jet_weight × (dy_g for DY | wjets_g for W+jets)`.


## Input definitions (they must match the ones used in the fit)

- **Jets**: analysis AK4 jets with p<sub>T</sub> > 25 GeV, |η| < 4.7, tight ID, the jet veto map and lepton cleaning. The JEC/JER
  and horn treatment depend on the year:
  - 2024: horn veto (no jet with p<sub>T</sub> < 50 GeV in 2.5 < |η| < 3.0), corrections `_v7`.
  - 2025: horn jets **kept** (no veto), corrections `_v7` and JER in horns is mitigated (only applied to gen matched jets)
  - 2026: horn veto plus the JER horn mitigation (REJME), `_v7vetomut`.

  The maps describe exactly these collections. Do not apply them to a collection with a different horn treatment.
- `gen_matched` = 1 if `Jet_genJetIdx >= 0` (the jet gets w<sub>H</sub>), otherwise 0 (it gets w<sub>PU</sub>).
- `njet` = number of analysis jets. Values ≥ 6 all fall into class 6.
- `is_vbf` = 1 if some jet pair has m<sub>jj</sub> > 400 GeV, |Δη<sub>jj</sub>| > 2.5 and jet p<sub>T</sub> > 35 / 25 GeV
  (this is the analysis VBF flag). For events with fewer than 2 jets, either value returns the non-VBF factor.
- `ptll` = dilepton p<sub>T</sub> in GeV. Values ≥ 200 GeV use the 180–200 bin, as the analysis does. This is the ScaRe + BsC + FSR ptll

## Uncertainties (`syst` keys, the same set in all three corrections)

- `nominal`
- `stat_rep<NN>_up/down`, NN = 00–09: replicas of the fit covariance C of log w<sub>H</sub>, log w<sub>PU</sub>, log g<sub>DY</sub>
  and log g<sub>W</sub>. Each replica is one random shift δ<sub>r</sub> ~ N(0, C) of ALL parameters together (fixed seed, the same
  for everyone), stored as log-shifts ±δ<sub>r</sub>/√10. It therefore carries the w<sub>H</sub>–w<sub>PU</sub> correlation
  (≈ −0.7) and the map–g correlations.
  - Fill **both** `_up` and `_down` for every replica, like any other SF variation: for `stat_rep03_up`, evaluate
    `jet_weight("stat_rep03_up", ...)` for every jet (product over jets) **and** the same key in `dy_g` / `wjets_g`, and fill the
    histogram; the same for `stat_rep03_down`. That is 20 histograms per variable for the stat part (10 replicas × up/down).
  - **As separate nuisances**: each replica r is one shape nuisance with its own up / down histograms (10 nuisances per year).
  - **As one per-jet uncertainty**: per bin b, with h<sub>0</sub> the nominal histogram,
    1. stat: Δ<sub>stat,b</sub> = √( Σ<sub>r</sub> ((h<sub>up,r,b</sub> − h<sub>down,r,b</sub>) / 2)² ), i.e. √10 × the RMS over
       the replicas of (h<sub>up,r,b</sub> − h<sub>down,r,b</sub>)/2 (the √10 because each replica is stored scaled by 1/√10);
    2. non-closure: Δ<sub>Top,b</sub> = (h<sub>nonclosure_Top_up,b</sub> − h<sub>nonclosure_Top_down,b</sub>) / 2, the same for Zmm;
    3. total: Δ<sub>b</sub> = √( Δ<sub>stat,b</sub>² + Δ<sub>Top,b</sub>² + Δ<sub>Zmm,b</sub>² ), and the single per-jet nuisance has
       up / down = h<sub>0,b</sub> ± Δ<sub>b</sub> (fully correlated across bins: a simplification of the separate nuisances above).
- `nonclosure_Top_up/down` and `nonclosure_Zmm_up/down`: a per-jet factor (1 ± δ(η, p<sub>T</sub>)) from the non-closure in eμ tt̄
  (non-b jets) and in μμ Z. It applies to every jet and is fully correlated within a region. It does not change `dy_g` or `wjets_g`.


## Example

```python
import correctionlib
cs = correctionlib.CorrectionSet.from_file("hmm_perjet_2024.json.gz")
w_jets = np.prod([cs["jet_weight"].evaluate("nominal", int(g >= 0), eta, pt) for g, eta, pt in jets])
w_dy = cs["dy_g"].evaluate("nominal", int(is_vbf), njet, ptll)
```

```cpp
// RDataFrame / C++: correction::CorrectionSet::from_file("hmm_perjet_2024.json.gz")->at("jet_weight")
//   ->evaluate({std::string("nominal"), (int)(Jet_genJetIdx[i] >= 0), (double)Jet_eta[i], (double)Jet_pt[i]});
```
