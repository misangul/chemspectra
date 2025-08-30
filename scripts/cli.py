from __future__ import annotations
from pathlib import Path
import zipfile, tarfile, hashlib
import typer, yaml, pandas as pd
from tqdm import tqdm
import requests

from chemms.etl.parsers import parse_mgf, parse_msp
from chemms.utils.io import ensure_dir
from chemms.utils.chem import canonical_smiles, smiles_to_inchi_and_key, rdkit_class_labels
from chemms.eda.eda_core import compute_basic_stats
from chemms.eda.report_pdf import generate_pdf

app = typer.Typer(help="chemms-assistant CLI")
ROOT = Path(__file__).resolve().parents[1]

def load_config():
    with open(ROOT / "configs/sources.yaml", "r", encoding="utf-8") as f:
        return yaml.safe_load(f)

def _maybe_extract(path: Path, dest: Path):
    try:
        if path.suffix == ".zip":
            with zipfile.ZipFile(path, "r") as z: z.extractall(dest)
        elif path.suffixes[-2:] == [".tar",".gz"] or path.suffix == ".tgz":
            with tarfile.open(path, "r:gz") as t: t.extractall(dest)
    except Exception:
        pass

@app.command()
def download(dataset: str = typer.Option("all", help="Dataset name or 'all'")):
    cfg = load_config()
    ds_list = [d for d in cfg["datasets"] if d.get("enabled")]
    if dataset != "all":
        ds_list = [d for d in ds_list if d["name"].lower() == dataset.lower()]
    for ds in ds_list:
        name = ds["name"]; uris = ds.get("uris", []); dest = ROOT / "data" / "raw" / name
        ensure_dir(dest)
        if not uris:
            typer.echo(f"[{name}] No URIs provided — place files manually under {dest}")
            continue
        for url in uris:
            fn = url.split("/")[-1] or "archive.dat"; out = dest / fn
            typer.echo(f"[{name}] Downloading {url}")
            with requests.get(url, stream=True) as r:
                r.raise_for_status(); total = int(r.headers.get("content-length", 0))
                with open(out, "wb") as f, tqdm(total=total, unit="B", unit_scale=True, desc=fn) as pbar:
                    for chunk in r.iter_content(chunk_size=8192):
                        if chunk: f.write(chunk); pbar.update(len(chunk))
            _maybe_extract(out, dest)
        typer.echo(f"[{name}] Done → {dest}")

def _iter_spectra(folder: Path, source: str):
    for p in folder.rglob("*"):
        if p.suffix.lower() == ".mgf":
            yield from parse_mgf(p, source)
        elif p.suffix.lower() == ".msp":
            yield from parse_msp(p, source)

@app.command("build-unified")
def build_unified():
    cfg = load_config()
    overrides = cfg.get("resolution_overrides", {})
    raw_root = ROOT / "data" / "raw"
    out_root = ROOT / "data" / "processed"
    ensure_dir(out_root)

    rows = []
    for dataset_dir in sorted(raw_root.iterdir() if raw_root.exists() else []):
        if not dataset_dir.is_dir(): continue
        source = dataset_dir.name
        for sp in _iter_spectra(dataset_dir, source):
            row = sp.model_dump()
            if not row.get("resolution_type"):
                row["resolution_type"] = overrides.get(source, None)
            meta = (row.get("meta") or {})
            smi = meta.get("SMILES") or meta.get("SMILE") or meta.get("STRUCTURE_SMILES")
            smi = canonical_smiles(smi) if smi else None
            row["smiles"] = smi
            if smi:
                inchi, ik = smiles_to_inchi_and_key(smi)
                row["inchi"] = inchi; row["inchikey"] = ik
                row["classes"] = rdkit_class_labels(smi)
            # lightweight peak stats
            try:
                row["num_peaks"] = len(row.get("peaks") or [])
            except Exception:
                row["num_peaks"] = None
            if row.get("inchikey") and row.get("spectrum_hash"):
                row["pair_id"] = hashlib.sha1((row["inchikey"] + row["spectrum_hash"]).encode()).hexdigest()
            else:
                row["pair_id"] = None
            rows.append(row)
    if not rows:
        typer.echo("No spectra found. Put raw files under data/raw/<dataset>/")
        raise typer.Exit(code=1)
    df = pd.DataFrame(rows)
    # provenance: aggregate by pair_id (non-null), collect sources and keep first for others
    if "pair_id" in df.columns:
        def agg_prov(s):
            return ";".join(sorted(set([str(x) for x in s if pd.notna(x)]))) or None
        nonnull = df[df["pair_id"].notna()].copy()
        nulls = df[df["pair_id"].isna()].copy()
        if not nonnull.empty:
            # keep first row values across all columns
            g_first = nonnull.groupby("pair_id", as_index=False).first()
            # compute provenance as union of sources per pair
            prov = nonnull.groupby("pair_id")["source"].apply(agg_prov).reset_index(name="provenance")
            g = g_first.merge(prov, on="pair_id", how="left")
        else:
            g = pd.DataFrame(columns=list(df.columns) + ["provenance"])  # empty
        if not nulls.empty:
            nulls = nulls.copy()
            nulls["provenance"] = nulls["source"]
            # align columns
            cols = list(set(g.columns).union(set(nulls.columns)))
            g = g.reindex(columns=cols)
            nulls = nulls.reindex(columns=cols)
            df = pd.concat([g, nulls], ignore_index=True)
        else:
            df = g
    df.to_csv(out_root / "unified.csv", index=False)
    typer.echo(f"Wrote {out_root/'unified.csv'} with {len(df)} rows.")

@app.command()
def eda():
    import pandas as pd
    parq = ROOT / "data" / "processed" / "unified.csv"
    if not parq.exists():
        typer.echo("Missing processed/unified.csv. Run build-unified first.")
        raise typer.Exit(code=1)
    df = pd.read_csv(parq)

    import matplotlib.pyplot as plt, pandas as pd
    stats = compute_basic_stats(df); figs = {}; rep = ROOT / "reports"
    rep.mkdir(parents=True, exist_ok=True)

    by_res = pd.Series(stats.get("by_resolution", {}))
    f1 = rep / "by_resolution.png"; plt.figure(); by_res.plot(kind="bar"); plt.title("Spectra by resolution"); plt.ylabel("count"); plt.tight_layout(); plt.savefig(f1); plt.close()
    figs["Resolution types"] = str(f1)

    by_lvl = pd.Series(stats.get("by_ms_level", {}))
    f2 = rep / "by_ms_level.png"; plt.figure(); by_lvl.plot(kind="bar"); plt.title("Spectra by MS level"); plt.ylabel("count"); plt.tight_layout(); plt.savefig(f2); plt.close()
    figs["MS level breakdown"] = str(f2)

    topc = pd.Series(stats.get("top_classes", {}))
    if not topc.empty:
        f3 = rep / "top_classes.png"; plt.figure(); topc.sort_values(ascending=False).plot(kind="bar"); plt.title("Top chemical classes"); plt.ylabel("count"); plt.tight_layout(); plt.savefig(f3); plt.close()
        figs["Top chemical classes"] = str(f3)

    if "precursor_mz" in df.columns and df["precursor_mz"].notna().any():
        f4 = rep / "precursor_mz_hist.png"; plt.figure(); df["precursor_mz"].dropna().astype(float).plot(kind="hist", bins=40); plt.title("Precursor m/z"); plt.xlabel("m/z"); plt.tight_layout(); plt.savefig(f4); plt.close()
        figs["Precursor m/z histogram"] = str(f4)

    # Extra figures: polarity, adduct, collision energy buckets, instruments
    pol = pd.Series(stats.get("by_polarity", {}))
    if not pol.empty:
        f5 = rep / "by_polarity.png"; plt.figure(); pol.plot(kind="bar"); plt.title("Polarity"); plt.ylabel("count"); plt.tight_layout(); plt.savefig(f5); plt.close(); figs["Polarity"] = str(f5)

    add = pd.Series(stats.get("by_adduct", {}))
    if not add.empty:
        f6 = rep / "by_adduct.png"; plt.figure(); add.plot(kind="bar"); plt.title("Top adducts"); plt.ylabel("count"); plt.tight_layout(); plt.savefig(f6); plt.close(); figs["Top adducts"] = str(f6)

    ce = pd.Series(stats.get("collision_energy_buckets", {}))
    if not ce.empty:
        f7 = rep / "collision_energy.png"; plt.figure(); ce.plot(kind="bar"); plt.title("Collision energy buckets"); plt.ylabel("count"); plt.tight_layout(); plt.savefig(f7); plt.close(); figs["Collision energy"] = str(f7)

    inst = pd.Series(stats.get("by_instrument", {}))
    if not inst.empty:
        f8 = rep / "by_instrument.png"; plt.figure(); inst.plot(kind="bar"); plt.title("Top instruments"); plt.ylabel("count"); plt.tight_layout(); plt.savefig(f8); plt.close(); figs["Top instruments"] = str(f8)

    out_pdf = ROOT / "reports" / "eda_report.pdf"
    generate_pdf(stats, figs, out_pdf)
    typer.echo(f"PDF written: {out_pdf}")
