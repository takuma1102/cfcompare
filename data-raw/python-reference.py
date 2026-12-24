"""Fixed values for tests/testthat/test-official-python.R.

Usage: python data-raw/python-reference.py <directory printed by python-reference.R>
Needs the official package: pip install trop==0.1.11
The estimator is called unchanged; only the solver tolerance is tightened, so
that the values are good to about 1e-8.
"""
import math
import sys

import cvxpy as cp
import numpy as np
from trop import TROP_TWFE_average

solve = cp.Problem.solve


def tight(self, *args, **kwargs):
    if kwargs.get("solver") == "SCS":
        kwargs.update(eps_abs=1e-10, eps_rel=1e-10, max_iters=1_000_000)
    elif kwargs.get("solver") == "OSQP":
        kwargs.update(eps_abs=1e-11, eps_rel=1e-11, max_iter=1_000_000, polishing=True)
    return solve(self, *args, **kwargs)


cp.Problem.solve = tight

for s in (1, 2):
    Y = np.loadtxt(f"{sys.argv[1]}/Y{s}.csv", delimiter=",")
    W = np.loadtxt(f"{sys.argv[1]}/W{s}.csv", delimiter=",")
    treated = [int(i) for i in np.flatnonzero(W.sum(axis=1))]
    post = int((W.sum(axis=0) > 0).sum())
    for unit in (0.0, 0.5):
        for time in (0.0, 0.2, 1.0, 2.0):
            for nn in (0.5, 3.0, math.inf):
                tau = TROP_TWFE_average(Y, W, treated, unit, time, nn, treated_periods=post)
                print(f"{s}, {unit}, {time}, {'Inf' if math.isinf(nn) else nn}, {tau:.8f},")
