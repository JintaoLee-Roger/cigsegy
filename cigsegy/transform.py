# Copyright (c) 2024 Jintao Li.
# Computational and Interpretation Group (CIG),
# University of Science and Technology of China (USTC).
# All rights reserved.
"""
Coordinate transformations between inline-xline and geodetic (x, y) coordinates.

This module provides functions for converting between seismic survey coordinates (inline-xline) 
and geodetic coordinates (x, y). 
"""

import numpy as np


def get_transform_metrix(p1: np.ndarray, p2: np.ndarray) -> np.ndarray:
    r"""
    Calculate affine transform metrix `H` using LSTSQ, and ignore w.

    p2 = H \cdot p1

    Parameters
    -----------
    p1 : array-like
        points in coordinate 1
    p2 : array-like
        points in coordinate 2

    Returns
    --------
    H : array-like
        shape is (3, 3)
    """
    p1 = np.asarray(p1, float)
    p2 = np.asarray(p2, float)
    assert len(p1) == len(p2)
    assert len(p1) >= 3

    # around the middle of the points: coordinates can be so large that the
    # shift would hide everything else
    c1, c2 = p1.mean(0), p2.mean(0)
    A = np.linalg.lstsq(p1 - c1, p2 - c2, rcond=None)[0].T
    H = np.eye(3)
    H[:2, :2] = A
    H[:2, 2] = c2 - A @ c1
    return H


def apply_transform(p: np.ndarray,
                    transform_metrix: np.ndarray,
                    inv: bool = False) -> np.ndarray:
    """
    apply affine transform to translate the coordinate
    """
    p = np.array(p)
    if p.ndim == 1:
        p = p[np.newaxis, :]
    if inv:
        transform_metrix = np.linalg.inv(transform_metrix)

    p = np.concatenate([p, np.ones((len(p), 1))], 1).T

    out = np.dot(transform_metrix, p)

    x, y, w = out
    x /= w
    y /= w

    return np.c_[x, y]
