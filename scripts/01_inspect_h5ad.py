"""Inspect the h5ad structure without loading the full matrix into memory."""
import h5py
import numpy as np
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import H5AD, require_inputs

require_inputs()
f = h5py.File(H5AD, "r")

print("TOP LEVEL:", list(f.keys()))
print()

# --- X ---
X = f["X"]
print("X type:", type(X).__name__)
if isinstance(X, h5py.Group):
    print("X keys:", list(X.keys()))
    for k in X.keys():
        d = X[k]
        print("   ", k, d.shape, d.dtype)
    if "data" in X:
        dat = X["data"]
        n = dat.shape[0]
        sample = dat[: min(n, 200000)]
        print("X/data sample: min=%s max=%s mean=%.4f frac_noninteger=%.4f" % (
            sample.min(), sample.max(), sample.mean(),
            float(np.mean(np.abs(sample - np.round(sample)) > 1e-6))))
        print("X/data total nnz:", n, "indptr len:", X["indptr"].shape[0] if "indptr" in X else "NA")
else:
    print("X shape:", X.shape, X.dtype)
    s = X[:5, :2000]
    print("X sample min/max/mean:", s.min(), s.max(), s.mean())

print()
# --- obs ---
if "obs" in f:
    obs = f["obs"]
    print("OBS keys:", list(obs.keys()))
    for k in obs.keys():
        o = obs[k]
        if isinstance(o, h5py.Group):
            print("   ", k, "GROUP", list(o.keys()))
            if "categories" in o:
                cats = o["categories"][:]
                print("        categories(%d):" % len(cats), [c.decode() if isinstance(c, bytes) else c for c in cats[:30]])
        else:
            print("   ", k, "shape", o.shape, "dtype", o.dtype)
            if o.shape and o.shape[0] > 0:
                v = o[:3]
                print("        first3:", [x.decode() if isinstance(x, bytes) else x for x in v])

print()
# --- var ---
if "var" in f:
    var = f["var"]
    print("VAR keys:", list(var.keys()))
    for k in var.keys():
        o = var[k]
        if isinstance(o, h5py.Group):
            print("   ", k, "GROUP", list(o.keys()))
        else:
            print("   ", k, "shape", o.shape, "dtype", o.dtype)
            if o.shape and o.shape[0] > 0:
                v = o[:5]
                print("        first5:", [x.decode() if isinstance(x, bytes) else x for x in v])

print()
for key in ["layers", "obsm", "obsp", "varm", "uns", "raw"]:
    if key in f:
        g = f[key]
        print("%s keys(%d):" % (key.upper(), len(g.keys())), list(g.keys())[:25])
        for k in list(g.keys())[:8]:
            o = g[k]
            if isinstance(o, h5py.Dataset):
                print("    ", k, o.shape, o.dtype)
            else:
                print("    ", k, "GROUP", list(o.keys())[:8])

print()
# --- attributes / encoding ---
print("FILE attrs:", dict(f.attrs))
if isinstance(X, h5py.Group):
    print("X attrs:", dict(X.attrs))
if "obs" in f:
    print("obs attrs:", dict(f["obs"].attrs))
if "var" in f:
    print("var attrs:", dict(f["var"].attrs))

f.close()
