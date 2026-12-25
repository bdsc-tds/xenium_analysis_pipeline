"""Check one BASIS result and write its key numbers: python check_basis_results.py SEG.zarr PREPROCESS.zarr CONFIG.toml OUT.json [key=value ...]
(key=value: settings given on the command line of BASIS instead of the config file;
exit 1 when a check fails). Large arrays are read in pieces: the posterior is checked on five blocks of transcripts.
Works with and without the background state of BASIS (transcripts of the background are in no cell: assignment -1)."""
import json, sys, tomllib
from pathlib import Path
import numpy as np, zarr
from anndata.io import read_elem
seg, cache, cfg, out = sys.argv[1:5]; overrides = dict(a.split("=") for a in sys.argv[5:])
g = zarr.open_group(seg + "/tables/probabilistic_adata", mode="r"); u = g["uns"]; cache = Path(cache)
man = json.load(open(cache / "manifest.json")); c = tomllib.load(open(cfg, "rb")); bad, R = [], {}
def ck(name, ok, info=""):
    print("ok  " if ok else "FAIL", name, info); ok or bad.append(name)
link = read_elem(u["basis_cache"]); ck("result was made from this cache", str(link["fingerprint"]) == str(man["fingerprint"]), str(link["path"]))
log = {k: v for k, v in read_elem(u["metadata_log"]).items()}
flat = {k: v for s in ("general", "distance_prior", "sf", "cell_types", "hyperparams", "background") for k, v in c["segment"].get(s, {}).items()}
flat |= {k: float(v) for k, v in overrides.items()}
diff = {k: (flat[k], log[k]) for k in flat if k in log and str(flat[k]) != str(log[k]) and not (isinstance(flat[k], (int, float)) and float(flat[k]) == float(log[k]))}
diff.pop("init_distance_omegas", None); ck("logged settings equal the config", not diff, str(diff)); R["n_settings_compared"] = len(set(flat) & set(log))
cell = np.asarray(u["optimized_transcript2cell_assignments"][:]); n = len(cell)
bg = np.asarray(u["posterior_background_prob"][:]) if "posterior_background_prob" in u else np.zeros(n, np.float32); nc = g["obs/cell_idx"].shape[0]
ts = np.load(cache / "ts_id.npy", mmap_mode="r"); ck("one row per modeled transcript", len(ts) == n and len(bg) == n, f"{n:,}")
ck("background probabilities within 0 and 1", bool(np.isfinite(bg).all() and bg.min() >= -1e-6 and bg.max() <= 1 + 1e-5))
ck("assignments in range", bool(cell.max() < nc and cell.min() >= -1), f"min {cell.min()} max {cell.max()} cells {nc:,}")
P = u["posterior_transcript_counts"]; ptr = np.asarray(P["indptr"][:]); err = 0.0
for a in np.linspace(0, max(0, n - 200000), 5).astype(int):
    b = min(n, a + 200000); d = np.asarray(P["data"][ptr[a]:ptr[b]]).astype(float); s = np.add.reduceat(np.r_[d, 0.0], (ptr[a:b] - ptr[a]).clip(max=len(d))) * (np.diff(ptr[a:b + 1]) > 0)
    err = max(err, float(np.abs(s + bg[a:b] - 1).max()))
ck("cell probabilities + background = 1", err < 1e-3, f"largest gap {err:.1e}")
ic = np.asarray(g["layers/integer_counts/data"][:]).astype(np.int64).sum(); ex = float(np.asarray(g["X/data"][:]).astype(float).sum())
fc = np.load(cache / "fixed_cell.npy", mmap_mode="r") if (cache / "fixed_cell.npy").exists() else np.zeros(0, int); nf = int((np.asarray(fc) < nc).sum()); ck("counts = assigned + fixed transcripts", ic == int((cell >= 0).sum()) + nf, f"{ic:,}")
ck("expected counts = 1 - background + fixed", abs(ex - (n - bg.astype(float).sum()) - nf) < 1e-4 * n, f"{ex:,.0f}")
if "background_nu" in u:
    nu = np.asarray(u["background_nu"][:]); ck("background densities finite and above 0", bool(np.isfinite(nu).all() and (nu > 0).all()))
t = np.asarray(g["obs/final_assignment"][:]); f = np.asarray(g["obs/cell_type_assignment_fixed"][:]) if "cell_type_assignment_fixed" in g["obs"] else np.zeros(nc, bool); ini = np.asarray(g["obs/initial_assignment"][:])
tr = np.asarray(u["background_nu_trace"][:]) if "background_nu_trace" in u else None
R |= dict(n_transcripts=n, n_cells=nc, n_genes=g["layers/integer_counts"].attrs["shape"][1], n_fixed_transcripts=int(len(fc)), n_iters=int(log["n_iters"]), potts=float(log["potts_beta_gene_specific"]),
  assigned_pct=100 * float((cell >= 0).mean()), background_pct_mode=100 * float((cell < 0).mean()), background_pct_mean=100 * float(bg.astype(float).mean()), n_types=int(len(np.unique(t))),
  fixed_cells_pct=100 * float(f.mean()), type_changed_pct=100 * float((t != ini).mean()), largest_type_pct=100 * float(np.bincount(t[t >= 0]).max() / nc))
if tr is not None and len(tr) > 8:   # is the background still rising? total density, last quarter against the quarter before
    s = tr.sum(1); q = len(s) // 4; R["background_drift_pct"] = 100 * float(s[-q:].mean() / s[-2 * q:-q].mean() - 1)
print(json.dumps(R, indent=1)); json.dump(dict(R, failed=bad), open(out, "w"), indent=1); sys.exit(1 if bad else 0)
