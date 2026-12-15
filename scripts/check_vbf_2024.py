"""Check the generated 2024 sync and VBF C++ without running over NanoAOD."""
from pathlib import Path
import re
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[1]


def check(directory, config, sample):
    baseline = "baseline_vbf_srsb" in config
    mc = sample != "data"
    output = directory / config / sample
    output.mkdir(parents=True)
    command = [
        sys.executable, "generate.py", "--template", "code_generation/analysis_template.cxx",
        "--subset-template", "code_generation/subset_template.cxx", "--output", str(output),
        "--analysis", "vbfhmm", "--config", config, "--scopes", "vbfhmm", "--shifts", "all",
        "--sample", sample, "--era", "2024", "--threads", "1", "--debug", "false",
        "--friends", "false", "--quantities-map", "none",
    ]
    proc = subprocess.run(command, cwd=root, capture_output=True, text=True)
    if proc.returncode:
        raise RuntimeError(proc.stdout + proc.stderr)
    code = "\n".join(f.read_text() for f in output.rglob("*.cxx"))
    assert code.count("FilterJetMapEvents(") == int(config.endswith("_veto_events"))
    snapshot, = [line for line in code.splitlines() if 'Snapshot("ntuple"' in line]
    columns = set(re.findall(r'"([^"]+)"', snapshot))
    truth = {
        "HTXS_stage1_2_cat_pTjet30GeV",
        "HTXS_stage1_2_fine_cat_pTjet30GeV",
        "HTXS_njets30",
        "HTXS_Higgs_pt",
        "HTXS_Higgs_y",
        "HTXS_Mjj",
        "HTXS_ptHjj",
        "HTXS_stage_0",
        "HTXS_stage_1_pTjet30",
    }
    assert {k for k in columns if k.startswith("HTXS_")} == (
        truth if sample in ("gghmm", "vbfhmm") else set())
    assert {"mu1_rawpT", "mu2_raw_mass", "dimuon_fsr_kit_bsc_mass",
            "nmuon_VHttH_extra", "nelectron_VHttH_extra"} <= columns
    assert ("mu1_bsc_pt" in columns) == (not baseline)
    factors = ("w_perjet", "w_DY", "w_wjets")
    assert {"IsoMu24_event_sf_approx", *factors} <= columns
    assert not {"perjet_weight_v2", "perjet_weights_v2", "is_dyjets", "is_wjets"} & columns
    assert ("basefunctions::IsoMu24Approx(" in code) == mc
    assert "PerJetEventWeights(" not in code
    assert '"trg_single_mu24", "muon_leadingp4_H", "muon_subleadingp4_H"' in code
    assert code.count("basefunctions::JetFactors(") == int(mc)
    assert code.count("basefunctions::JetFactors<true>(") == (35 if baseline and mc else int(mc))
    assert not any("_variations__" in name for name in columns)
    assert "is_vbf_anypair" not in columns and "is_vbf_maxmjj" not in columns
    assert "FilterFlagLepChargeSum" not in code
    assert "CandidateJetMask(" in code and "Electron_mvaNoIso_WP90" in code
    window = "110.0, 150.0" if baseline else "50.0, 200.0"
    assert f'"good_muon_collection", {window})' in code
    assert ("PS_weights" in columns) == mc
    assert code.count('"PS_weights", "PSWeight"') == int(mc)
    assert not any(c.startswith("PS_weights__") for c in columns)
    assert ("mjj_leading" in columns) == (not baseline)
    if mc:
        assert {"LHE_pdf_weights", "LHE_scale_weights"} <= columns
        assert code.count("basefunctions::MuonSplitSF(") == (14 if baseline else 6)
        assert code.count("NUM_IsoMu24_DEN_CutBasedIdMedium_and_PFIsoMedium") == 2
        assert code.count("NUM_IsoMu24_DEN_CutBasedIdTight_and_PFIsoTight") == 2
        assert '"all", true)' in code
    assert "HighestPtOSPair(" in code
    assert {"mu1_fromH_ptErr", "mu2_fromH_ptErr"} <= columns
    assert ("dfconfig.fCompressionAlgorithm = ROOT::kLZMA;" in code) == baseline
    if baseline:
        assert not any(c.startswith("mjj_leading__") for c in columns)
        assert ("n_jets_matched_genjet" in columns) == mc
        assert not any(c.startswith("n_jets_matched_genjet__") for c in columns)
        for branch in ("jet1_rawpT", "jet2_rawpT", "jet1_rawMass", "jet2_rawMass",
                       "vbf_leading_index_1", "vbf_leading_index_2",
                       "jet1_puIdDisc", "jet2_puIdDisc", "dijet_eta", "nbjets_loose", "nbjets_medium",
                       "dijet_mass", "deta_jj_leading"):
            assert branch in columns
            assert not any(c.startswith(branch + "__") for c in columns)
        assert {"good_jet_pt", "good_jet_eta"} <= columns
        assert ("good_jet_genmatched" in columns) == mc
        assert not {"Jet_eta", "Jet_genJetIdx"} & columns
        assert not any(c.startswith(("Jet_pt_corrected", "good_jet_collection",
            "good_jet_pt__", "good_jet_eta__", "good_jet_genmatched__")) for c in columns)
    elif mc:
        assert {"Jet_genJetIdx", "Jet_eta", "Jet_pt_corrected",
                "good_jet_collection", "dimuon_fsr_kit_bsc_pt"} <= columns
    flags = {c for c in columns if c.startswith("is_vbf_leading")}
    filters = [line for line in code.splitlines() if "FilterFlagsAny(" in line]
    assert len(flags) == (35 if baseline and mc else 1)
    assert len(filters) == int(baseline)
    assert not any(c.startswith("is_vbf_baseline") for c in columns)
    if baseline:
        assert set(re.findall(r'"(is_vbf_leading[^"]*)"', filters[0])) == flags
    for flag in flags:
        suffix = flag[len("is_vbf_leading"):]
        assert (f'"{flag}", "leading_dijet_kinematics{suffix}", "nbjets_loose{suffix}", '
                f'"nbjets_medium{suffix}", "nmuon_VHttH_extra", "nelectron_VHttH_extra", 1, 0)') in code
        for name in ("njets", "jet1_pt", "jet1_eta", "jet1_phi", "jet1_mass",
                     "jet2_pt", "jet2_eta", "jet2_phi", "jet2_mass"):
            assert name + suffix in columns
        if mc:
            assert (f'"good_jet_collection{suffix}", "Jet_pt_corrected{suffix}", "Jet_eta", '
                    '"Jet_genJetIdx", "data/perjetweights/') in code
            assert {"w_perjet" + suffix, "w_perjet_variations"} <= columns
    assert code.count("basefunctions::ProcessFactors(") == int(mc)
    assert not any(c.startswith(("w_DY_", "w_wjets_")) for c in columns)
    print(config, sample, "OK")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        for config in ("SRSB_sync_v8", "baseline_vbf_srsb", "baseline_vbf_srsb_veto_events"):
            for sample in ("data", "dyjets", "wjets", "gghmm", "vbfhmm"):
                check(Path(tmp), "vbfhmm_config_run3_" + config, sample)
