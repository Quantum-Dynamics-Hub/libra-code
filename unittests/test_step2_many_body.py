# *********************************************************************************
# * Copyright (C) 2024 Alexey V. Akimov
# *
# * This file is distributed under the terms of the GNU General Public License
# * as published by the Free Software Foundation, either version 3 of
# * the License, or (at your option) any later version.
# * See the file LICENSE in the root directory of this distribution
# * or <http://www.gnu.org/licenses/>.
# *
# *********************************************************************************/
"""
 This is an extended test suite for validating the reordering algorithm implemented in C++
"""

import os
import sys
import math
import copy
import numpy as np
import pytest
import scipy.sparse as sp
# import unittest

from liblibra_core import *
import libra_py.workflows.nbra.step2_many_body as mb
from libra_py.workflows.nbra.step3 import apply_phase_correction_scipy


set1 = [(68, [67, 68, 69, 70, 71, 72], [[[68, 69], "alp"], [[68, 69], "bet"]], 1, 0, [[1, 2, -7, -8], [1, 3, -7, -8], [1, 2, -7, -9]]),
        (68, [67, 68, 69, 70, 71, 72], [[[68, 69], "alp"], [[68, 69], "bet"]], 2, 0, [[1, -1, 2, -2], [1, -1, 3, -2], [1, -1, 2, -3]]),
        (68, [67, 68, 69, 70, 71, 72], [[[68, 69], "alp"], [[67, 69], "bet"]], 1, 67, [[1, 2, -7], [1, 3, -7], [1, 2, -9]]),
        (68, [67, 68], [], 1, 68, [[1, 2, -3, -4]])
        ]


@pytest.mark.parametrize(('ks_orbital_homo_index', 'ks_orbital_indicies', 'sd_basis_states',
                         'sd_format', 'ks_beta_homo_index', 'sd_basis'), set1)
def test_reindex_cp2k_sd_states(
        ks_orbital_homo_index,
        ks_orbital_indicies,
        sd_basis_states,
        sd_format,
        ks_beta_homo_index,
        sd_basis):

    res = mb.reindex_cp2k_sd_states(
        ks_orbital_homo_index,
        ks_orbital_indicies,
        sd_basis_states,
        sd_format,
        ks_beta_homo_index)

    assert res == sd_basis


# ---------------- Time overlaps from cube files: synthetic orbitals ----------------

GRID = (4, 3, 5)    # number of points along each axis
SPACING = 0.5       # Bohr


def write_cube(filename, values):
    """Write one orbital in the cube format: one atom, orthogonal grid, 6 values per line"""

    with open(filename, "w") as f:
        f.write("synthetic orbital\n\n")
        f.write("1 0.0 0.0 0.0\n")
        for axis, npoints in enumerate(GRID):
            vector = [SPACING if i == axis else 0.0 for i in range(3)]
            f.write("%d %f %f %f\n" % (npoints, *vector))
        f.write("1 0.0 0.0 0.0 0.0\n")
        for i in range(0, len(values), 6):
            f.write(" ".join("%.15e" % x for x in values[i:i + 6]) + "\n")


def rotating_orbitals(theta, nsteps, rng):
    """
    Two orthonormal orbitals that rotate into each other by the angle theta per step, so that
    <psi_0(t-1)|psi_1(t)> = -<psi_1(t-1)|psi_0(t)> = sin(theta) at every step. As in the output of an
    electronic structure code, the sign of every orbital is arbitrary at every step (except the first one).

    Returns: numpy array (nsteps + 1, 2, number of grid points)
    """

    npoints = int(np.prod(GRID))
    basis = np.linalg.qr(rng.normal(size=(npoints, 2)))[0].T / np.sqrt(SPACING**3)
    angle = theta * np.arange(nsteps + 1)
    rotation = np.array([[np.cos(angle), -np.sin(angle)],
                         [np.sin(angle), np.cos(angle)]]).transpose(2, 0, 1)
    signs = rng.choice([-1.0, 1.0], size=(nsteps + 1, 2, 1))
    signs[0] = 1.0

    return signs * (rotation @ basis)


def compute_time_overlaps(orbitals, isUKS):
    """
    Write the orbitals of all steps to cube files and compute St with compute_cube_ks_overlaps

    orbitals: list with the orbitals of the alpha (and beta) spin, arrays (steps, 2, number of grid points)
    Returns: list of St matrices in the two-spinor format, for the steps 1, 2, ...
    """

    params = {"project_name": "synthetic", "min_band": 1, "max_band": 2, "isUKS": isUKS,
              "es_software": "cp2k", "nprocs": 1}
    os.makedirs("cubefiles")
    res = []

    for step in range(len(orbitals[0])):
        # The order of the names is: state 1 (alpha, beta), state 2 (alpha, beta)
        params["curr_step"] = step
        names = mb.CP2K_methods.cube_file_names_cp2k(params)
        values = [psi[step][state] for state in range(2) for psi in orbitals]
        assert len(names) == len(values)
        for name, value in zip(names, values):
            write_cube(name, value)

        if step == 0:
            cubes = [mb.cube_file_methods.read_cube(name) for name in names]
        else:
            cubes, _, _, St = mb.compute_cube_ks_overlaps(cubes, params)
            res.append(St)

    return res


@pytest.mark.parametrize("isUKS", [0, 1])
def test_time_overlap_index_order(isUKS, tmp_path, monkeypatch):
    """The rows of St are the states at t-1 and the columns are the states at t"""

    monkeypatch.chdir(tmp_path)
    rng = np.random.default_rng(1)
    # Arbitrary functions: their overlap matrices are not symmetric
    orbitals = [rng.normal(size=(4, 2, int(np.prod(GRID)))) for _ in range(isUKS + 1)]
    alpha, beta = orbitals[0], orbitals[-1]
    dv = SPACING**3

    for step, St in enumerate(compute_time_overlaps(orbitals, isUKS), start=1):
        expected = np.zeros((4, 4))
        expected[:2, :2] = alpha[step - 1] @ alpha[step].T * dv
        expected[2:, 2:] = beta[step - 1] @ beta[step].T * dv

        assert np.allclose(St, expected)


@pytest.mark.parametrize("isUKS", [0, 1])
def test_time_overlap_phase_correction(isUKS, tmp_path, monkeypatch):
    """The phase correction of step3 removes the arbitrary signs of the orbitals from the couplings"""

    monkeypatch.chdir(tmp_path)
    rng = np.random.default_rng(0)
    thetas = [0.02, 0.05][:isUKS + 1]
    orbitals = [rotating_orbitals(theta, 20, rng) for theta in thetas]
    cum_phase_aa, cum_phase_bb = np.ones((2, 1)), np.ones((2, 1))

    for step, St in enumerate(compute_time_overlaps(orbitals, isUKS)):
        St, cum_phase_aa, cum_phase_bb = apply_phase_correction_scipy(
            sp.csc_matrix(St), step, cum_phase_aa, cum_phase_bb, two_spinor_format=True)
        coupling = (St - St.T).toarray() / 2

        assert coupling[0, 1] == pytest.approx(np.sin(thetas[0]))
        assert coupling[2, 3] == pytest.approx(np.sin(thetas[-1]))
