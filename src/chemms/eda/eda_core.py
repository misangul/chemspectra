from __future__ import annotations
import re
import pandas as pd
from chemms.utils.chem import rdkit_class_labels

def _to_float_series(s: pd.Series) -> pd.Series:
    if s is None or s.empty:
        return pd.Series(dtype=float)
    def parse_one(x):
        if pd.isna(x):
            return None
        if isinstance(x, (int, float)):
            return float(x)
        m = re.search(r"[-+]?\d*\.?\d+", str(x))
        return float(m.group(0)) if m else None
    return s.map(parse_one).astype(float, errors="ignore")

def compute_basic_stats(df: pd.DataFrame) -> dict:
    out: dict = {}
    out["n_spectra"] = int(df.shape[0])
    out["n_structures"] = int(df["inchikey"].dropna().nunique()) if "inchikey" in df.columns else 0
    out["n_unique_pairs"] = int(df["pair_id"].dropna().nunique()) if "pair_id" in df.columns else int(df.shape[0])

    # Basic distributions
    out["by_resolution"] = df["resolution_type"].fillna("unknown").value_counts().to_dict() if "resolution_type" in df.columns else {}
    out["by_ms_level"] = df["ms_level"].fillna(-1).value_counts().to_dict() if "ms_level" in df.columns else {}
    out["by_polarity"] = df["polarity"].dropna().astype(str).value_counts().to_dict() if "polarity" in df.columns else {}
    out["by_adduct"] = df["adduct"].dropna().astype(str).value_counts().head(20).to_dict() if "adduct" in df.columns else {}
    out["by_instrument"] = df["instrument"].dropna().astype(str).value_counts().head(20).to_dict() if "instrument" in df.columns else {}

    # Collision energy buckets
    if "collision_energy" in df.columns:
        ce = _to_float_series(df["collision_energy"]).dropna()
        if not ce.empty:
            bins = [0,10,20,30,40,50,60,80,100,200,1000]
            labels = ["0-10","10-20","20-30","30-40","40-50","50-60","60-80","80-100","100-200","200+"]
            cats = pd.cut(ce, bins=bins, labels=labels, right=False, include_lowest=True)
            out["collision_energy_buckets"] = cats.value_counts().sort_index().to_dict()
        else:
            out["collision_energy_buckets"] = {}
    else:
        out["collision_energy_buckets"] = {}

    # Classes (fallback via RDKit if missing)
    if "classes" not in df.columns or df["classes"].isna().all():
        df = df.copy()
        df["classes"] = df.get("smiles", pd.Series(dtype=str)).apply(lambda s: rdkit_class_labels(s) if isinstance(s, str) else [])
    out["top_classes"] = df["classes"].explode().dropna().value_counts().head(20).to_dict()

    # Missingness
    key_fields = ["precursor_mz","polarity","ionization","collision_energy","smiles","inchi","inchikey"]
    miss = {}
    for k in key_fields:
        if k in df.columns:
            miss[k] = float(df[k].isna().mean())
    out["missingness"] = miss

    # Peak stats
    if "num_peaks" in df.columns:
        s = df["num_peaks"].dropna()
        out["avg_num_peaks"] = float(s.mean()) if not s.empty else None
    else:
        out["avg_num_peaks"] = None

    # Cross-source duplication rate (after dedup, using provenance if present)
    if "provenance" in df.columns:
        prov = df["provenance"].dropna().astype(str)
        n_multi = int((prov.str.contains(";")).sum())
        out["n_pairs_multi_source"] = n_multi
        base = out.get("n_unique_pairs", max(1, int(df.shape[0])))
        out["cross_source_dup_rate"] = float(n_multi / base) if base else 0.0
    else:
        out["n_pairs_multi_source"] = 0
        out["cross_source_dup_rate"] = 0.0

    return out
