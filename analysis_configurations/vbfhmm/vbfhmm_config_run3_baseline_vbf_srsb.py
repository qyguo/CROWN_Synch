"""2024 leading-pT VBF signal region and sidebands, inclusive of jet migrations."""
from code_generation.configuration import Configuration  # generate.py discovers this class
from code_generation.quantity import Quantity
from .vbfhmm_config_run3_SRSB_sync_v8 import build_config as build_selection


HTXS_SAMPLES = ("gghmm", "vbfhmm")


def build_config(era, sample, scopes, shifts, available_sample_types, available_eras,
                 available_scopes, *, veto_events=False, htxs_samples=HTXS_SAMPLES):
    config = build_selection(era, sample, scopes, shifts, available_sample_types,
                           available_eras, available_scopes, baseline=True, veto_events=veto_events,
                           mass_window=(110., 150.), htxs_samples=htxs_samples)

    # Limit only the snapshot and its metadata. Shifted pair indices are
    # still needed internally to evaluate each shifted VBF decision.
    nominal_only = {
        "jet1_rawpT", "jet2_rawpT", "jet1_rawMass", "jet2_rawMass",
        "vbf_leading_index_1", "vbf_leading_index_2",
        "jet1_puIdDisc", "jet2_puIdDisc", "dijet_eta", "n_jets_matched_genjet",
        "nbjets_loose", "nbjets_medium",
        # Reconstruct shifted values from the two shifted jet four-vectors.
        "dijet_mass", "deta_jj_leading",
    }
    for scope, outputs in config.outputs.items():
        config.outputs[scope] = {
            Quantity(q.name) if q.name in nominal_only else q for q in outputs
            if q.name != "mjj_leading"
        }
    config.snapshot_lzma_level = 6
    return config
