"""Compact 2024 VBF baseline with event-level jet map rejection."""
from code_generation.configuration import Configuration
from .vbfhmm_config_run3_baseline_vbf_srsb import HTXS_SAMPLES, build_config as baseline


def build_config(era, sample, scopes, shifts, available_sample_types, available_eras,
                 available_scopes):
    return baseline(era, sample, scopes, shifts, available_sample_types,
                    available_eras, available_scopes, veto_events=True, htxs_samples=HTXS_SAMPLES)
