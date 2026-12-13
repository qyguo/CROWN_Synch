"""2024 leading-pT VBF signal region and sidebands, inclusive of jet migrations."""
from code_generation.configuration import Configuration  # generate.py discovers this class
from .vbfhmm_config_run3_SRSB_sync_v8 import build_config as build_selection


def build_config(era, sample, scopes, shifts, available_sample_types, available_eras,
                 available_scopes):
    return build_selection(era, sample, scopes, shifts, available_sample_types,
                           available_eras, available_scopes, baseline=True,
                           mass_window=(110., 150.))
