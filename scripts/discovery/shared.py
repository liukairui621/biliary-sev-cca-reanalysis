from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/gate2"
PLOT = ROOT / "plot_data/gate2"
RAW = ROOT / "data/raw"
LOCK = json.loads((ROOT / "ENTITY_PANEL_LOCK.json").read_text())
CONFIG = json.loads((Path(__file__).parent / "design_config.json").read_text())
AXES = LOCK["axes"]
CAND = tuple(AXES["Biliary_Malignant_sEV_Candidate_Pool"])
PROTEINS = tuple(x for x in CAND if x != "TSPAN8")
NEG = {k: tuple(AXES[k]) for k in LOCK["canonical_negative_controls"]}

def tsv(frame, name, layer=RES, index=False):
    layer.mkdir(parents=True, exist_ok=True)
    f = layer / name
    frame.to_csv(f, sep="\t", na_rep="NA", index=index, lineterminator="\n")
    return f

def as_float(x):
    try:
        y = float(x)
        return y if np.isfinite(y) else float("nan")
    except (ValueError, TypeError):
        return float("nan")

def digest(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def bh(p_values):
    p = np.asarray(p_values, dtype=float)
    keep = np.isfinite(p)
    out = np.full(p.shape, np.nan)
    if keep.any():
        out[keep] = multipletests(p[keep], method="fdr_bh")[1]
    return out

def record(obj, name):
    path = RES / name
    path.write_text(json.dumps(obj, ensure_ascii=False, allow_nan=False, indent=2) + "\n")
    return path
