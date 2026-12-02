"""HC3 and leave-one-out computations shared across RNA score layers."""

import numpy as np
from scipy import stats


def fit(X, y, Z, extra=None):
    # X is F x n, standardized primary predictor; extra nuisance F x n optional.
    F, n = X.shape
    zz = np.broadcast_to(Z[None, :, :], (F, *Z.shape))
    D = np.concatenate([zz, X[:, :, None]], axis=2)
    if extra is not None:
        D = np.concatenate([D, extra[:, :, None]], axis=2)
    j = Z.shape[1]
    k = D.shape[2]
    df = n - k
    valid = np.isfinite(D).all((1, 2)) & (np.nanstd(X, axis=1) > 1e-12)
    out = np.full((F, 10), np.nan)
    diag = {v: np.full((F, n), np.nan) for v in ["residual", "hat", "cook", "LOO_beta"]}
    if valid.any():
        ids = np.where(valid)[0]
        dd = D[ids]
        xtx = np.einsum("fnk,fnl->fkl", dd, dd)
        eig = np.linalg.eigvalsh(xtx)
        ok = eig[:, 0] > 1e-12 * eig[:, -1]
        ids = ids[ok]
        dd = dd[ok]
        inv = np.linalg.inv(xtx[ok])
        b = np.einsum("fkl,fnl,n->fk", inv, dd, y)
        e = y[None, :] - np.einsum("fnk,fk->fn", dd, b)
        h = np.einsum("fnk,fkl,fnl->fn", dd, inv, dd)
        v = np.einsum("fkl,fnl->fkn", inv, dd)[:, j, :]
        se = np.sqrt(np.sum(v * v * e * e / (1 - h) ** 2, axis=1))
        tt = b[:, j] / se
        pp = 2 * stats.t.sf(abs(tt), df)
        crit = stats.t.ppf(0.975, df)
        ss = (e * e).sum(1) / df
        cook = e * e / ss[:, None] / k * h / (1 - h) ** 2
        loo = b[:, j, None] - v * e / (1 - h)
        vals = np.column_stack(
            [
                b[:, j],
                se,
                tt,
                pp,
                b[:, j] - crit * se,
                b[:, j] + crit * se,
                np.max(h, axis=1),
                np.max(cook, axis=1),
                np.min(loo, axis=1),
                np.max(loo, axis=1),
            ]
        )
        good = (h.max(1) < 1 - 1e-10) & np.isfinite(vals).all(1) & (se > 0)
        out[ids[good]] = vals[good]
        e[~good] = np.nan
        h[~good] = np.nan
        cook[~good] = np.nan
        loo[~good] = np.nan
        diag = {v: np.full((F, n), np.nan) for v in diag}
        for name, val in [("residual", e), ("hat", h), ("cook", cook), ("LOO_beta", loo)]:
            diag[name][ids] = val
    return out, diag, df


def standard(x):
    sd = np.nanstd(x, axis=1, ddof=1)
    return np.divide(
        x - np.nanmean(x, axis=1)[:, None],
        sd[:, None],
        out=np.full_like(x, np.nan),
        where=sd[:, None] > 1e-12,
    )
