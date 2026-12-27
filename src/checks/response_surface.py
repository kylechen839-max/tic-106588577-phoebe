"""Best fit and errors from a set of random models around an optimum (fit_per_sector_dilution.py --design).

PHOEBE's triangulated mesh makes chi2 jump between neighbouring parameter values, which traps emcee walkers.
Here the model flux of every sector bin is regressed on the parameters (linear, plus optional quadratic terms),
so the noise averages out, and the parameters and per-sector offset/scale are then solved for by least squares on the
smooth surrogate. Errors: covariance scaled by chi2_red, and the scatter over jackknife subsets of the models (how much
the finite number of noisy models matters).

usage: response_surface.py OUT.json design1.npz [design2.npz ...]
"""
import json
import os
import sys

import numpy as np
from scipy.optimize import least_squares


def features(u, quad):
    n = u.shape[1]
    cols = [np.ones(len(u))] + [u[:, i] for i in range(n)]
    if quad:
        cols += [u[:, i] * u[:, j] for i in range(n) for j in range(i, n)]
    return np.array(cols).T


def affine_resid(mod, z):
    """residual / err after each sector's best offset and scale"""
    r = np.empty_like(mod)
    for s in np.unique(z["sector"]):
        m = z["sector"] == s
        X = np.c_[np.ones(m.sum()), mod[m]] / z["err"][m, None]
        y = z["flux"][m] / z["err"][m]
        r[m] = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    return r


def solve(u, F, z, quad):
    B = np.linalg.lstsq(features(u, quad), F, rcond=None)[0]
    res = least_squares(lambda x: affine_resid((features(x[None], quad) @ B)[0], z), np.zeros(u.shape[1]))
    return res.x, res.jac, 2 * res.cost, B


def main():
    out, files = sys.argv[1], sys.argv[2:]
    zs = [dict(np.load(f)) for f in files]
    z = zs[0]
    free = [str(p) for p in z["free"]]
    V, F, C = (np.concatenate([q[k] for q in zs]) for k in ("v", "model", "chi2"))
    keep = C < float(os.environ.get("MAXCHI2", "inf"))   # leave out models far from the optimum
    V, F, C = V[keep], F[keep], C[keep]
    v0, h = 0.5 * (V.max(0) + V.min(0)), 0.5 * np.ptp(V, axis=0)   # centre and half-range of all models
    u = (V - v0) / h
    n, p, nb = len(u), len(h), F.shape[1]
    dof = nb - p - 2 * len(np.unique(z["sector"]))
    result = {"ntri": int(z["ntri"]), "n_models": n, "params": free, "v0": v0.tolist(), "halfwidth": h.tolist()}
    for lab, quad in (("linear", False), ("quadratic", True)):
        nc = features(u[:1], quad).shape[1]
        if n < 1.3 * nc:
            print(f"{lab}: {n} models are too few for {nc} coefficients")
            continue
        x, J, c, B = solve(u, F, z, quad)
        noise = np.sqrt(np.sum((F - features(u, quad) @ B) ** 2, 0) / (n - nc)) / z["err"]
        cs = np.array([np.sum(affine_resid(f, z) ** 2) for f in features(u, quad) @ B])
        cov = np.linalg.inv(J.T @ J) * max(1, c / dof)
        rng = np.random.default_rng(0)
        g = rng.permutation(n) % 10
        jk = np.array([solve(u[g != k], F[g != k], z, quad)[0] for k in range(10)])
        ej = np.sqrt(0.9 * np.sum((jk - jk.mean(0)) ** 2, 0))
        val, err, ejk = v0 + h * x, h * np.sqrt(np.diag(cov)), h * ej
        d = np.sqrt(np.diag(cov))
        print(f"{lab}: {n} models, surrogate chi2 min {c:.1f} (red {c / dof:.2f}); per-bin model noise / data error "
              f"median {np.median(noise):.2f}; actual - surrogate chi2 mean {np.mean(C - cs):.1f}, rms {np.std(C - cs):.1f}")
        for i, q in enumerate(free):
            print(f"  {q:9s} {val[i]:.5f} +- {err[i]:.5f} (jackknife {ejk[i]:.5f}), {x[i]:+.2f} half-ranges from center"
                  + ("  OUTSIDE BOX" if abs(x[i]) > 1 else ""))
        result[lab] = {"v": val.tolist(), "err": err.tolist(), "err_jackknife": ejk.tolist(), "u": x.tolist(),
                       "chi2": c, "chi2_red": c / dof, "corr": (cov / np.outer(d, d)).tolist(),
                       "median_bin_noise_over_err": float(np.median(noise)),
                       "chi2_actual_minus_surrogate_rms": float(np.std(C - cs))}
    json.dump(result, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
