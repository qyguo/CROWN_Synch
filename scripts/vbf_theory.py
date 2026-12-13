"""Bin-level LHE uncertainties. Use signed, fully weighted member histograms."""
import numpy as np


def _members(values):
    h = np.asarray(values, dtype=float)
    if h.ndim < 1 or not np.isfinite(h).all():
        raise ValueError("Expected finite histograms with member as first axis")
    return h


def pdf_up_down(central, members, *, prescription):
    """Exclude the central and alpha_s entries from members. Hessian assumes 68% CL."""
    h = _members(members)
    c = _members(central)
    if h.shape[1:] != c.shape or len(h) < 2:
        raise ValueError("Check PDF member count and binning")
    if prescription == "replicas":
        delta = h.std(axis=0, ddof=1)
    elif prescription == "symmetric_hessian":
        delta = np.linalg.norm(h - c, axis=0)
    elif prescription == "paired_hessian" and len(h) % 2 == 0:
        delta = np.linalg.norm(h[::2] - h[1::2], axis=0) / 2
    else:
        raise ValueError("Specify replicas, symmetric_hessian or paired_hessian with complete pairs")
    return c + delta, c - delta


def scale_ratios(weights):
    """Convert one event's standard NanoAOD scale grid into six ratios."""
    w = _members(weights)
    if w.shape == (9,) and w[4] != 0:
        return w[[0, 1, 3, 5, 7, 8]] / w[4]
    if w.shape == (8,):
        return w[[0, 1, 3, 4, 6, 7]]
    raise ValueError("Expected a standard 8/9 member scale grid with valid central weight")


def scale_up_down(central, members):
    """Fill one histogram per scale ratio first. Envelope only after summing events."""
    h, c = _members(members), _members(central)
    if h.shape != (6, *c.shape):
        raise ValueError("Expected six scale histograms with nominal binning")
    return np.maximum(c, h.max(axis=0)), np.minimum(c, h.min(axis=0))
