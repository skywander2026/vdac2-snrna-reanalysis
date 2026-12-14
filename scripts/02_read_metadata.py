"""Read categorical labels and scVI_args from the h5ad."""
import h5py
import numpy as np
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import H5AD, require_inputs

require_inputs()
f = h5py.File(H5AD, "r")

def dec(x):
    return x.decode() if isinstance(x, bytes) else str(x)

cats = f["obs"]["__categories"]
for k in cats.keys():
    vals = [dec(v) for v in cats[k][:]]
    print("OBS CATEGORY %-22s n=%-4d %s" % (k, len(vals), vals[:30]))

print()
print("VAR __categories:")
for k in f["var"]["__categories"].keys():
    vals = [dec(v) for v in f["var"]["__categories"][k][:]]
    print("   ", k, vals[:10])

print()
print("UNS scVI_args:")
a = f["uns"]["scVI_args"]
for k in a.keys():
    o = a[k]
    if isinstance(o, h5py.Dataset):
        v = o[()]
        arr = np.atleast_1d(v)
        print("   ", k, "=", [dec(x) if isinstance(x, (bytes, np.bytes_)) else x for x in arr][:20])
    else:
        print("   ", k, "GROUP", list(o.keys()))

print()
# observed label counts
for k in ["celltype", "subtype", "Patient", "batch", "initial_celltype", "scVI_vanilla_leiden"]:
    codes = f["obs"][k][:]
    labels = [dec(v) for v in cats[k][:]] if k in cats else None
    u, c = np.unique(codes, return_counts=True)
    print("COUNTS", k)
    for code, n in zip(u, c):
        lab = labels[int(code)] if labels and int(code) < len(labels) else "?"
        print("    %-32s %6d" % (lab, n))

f.close()
