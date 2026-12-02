"""Lossless NPZ with low compression effort; atomic commit and no object arrays."""

import pathlib, zipfile, os
import numpy as np


def save(path, **arrays):
    p = pathlib.Path(path)
    tmp = p.with_name(p.name + ".writing")
    with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1, allowZip64=True) as z:
        for name, a in arrays.items():
            with z.open(name + ".npy", "w", force_zip64=True) as f:
                np.lib.format.write_array(f, np.asanyarray(a), allow_pickle=False)
    os.replace(tmp, p)
