"""Run from the repository root with python -m spatial.run adult or demo."""
import argparse
import hashlib
from pathlib import Path
import subprocess
from urllib.request import urlopen

import pandas as pd

from .analysis import cluster, functional
from .demo import synthetic
from .inputs import adult, combine, save_inputs, spots_to_counts
from .reference import cell_enrichment

ROOT = Path(__file__).resolve().parents[1]
GO_URL = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=GO_Biological_Process_2023"


def go_bp(cache):
    path = cache / "GO_Biological_Process_2023.gmt"
    if not path.exists():
        with urlopen(GO_URL, timeout=100) as response:
            payload = response.read()
        if b"GO:" not in payload or b"\t" not in payload:
            raise ValueError("Check Enrichr GMT download")
        path.write_bytes(payload)
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["adult", "demo", "local"])
    parser.add_argument("--spots", type=Path, help="Local neonatal H5AD")
    parser.add_argument("--donors", type=Path, help="CSV with sample_id and donor_id")
    parser.add_argument("--assay", help="Verified raw count layer, or X")
    parser.add_argument("--go", action="store_true", help="Download GO BP 2023 for local analysis")
    parser.add_argument("--gmt", type=Path, help="Local symbol GMT instead of GO download")
    parser.add_argument("--clusters", type=int, default=8)
    parser.add_argument("--output", type=Path, help="New directory for this run")
    args = parser.parse_args()
    if args.mode == "local" and not all((args.spots, args.donors, args.assay)):
        parser.error("local requires --spots, --donors and --assay")
    if args.mode != "local" and any((args.spots, args.donors, args.assay)):
        parser.error("Local data options are only available in local mode")
    if (args.go and args.gmt) or (args.mode == "demo" and (args.go or args.gmt)):
        parser.error("Select one gene library. The synthetic mode has its own GMT.")
    if args.clusters < 2:
        parser.error("Choose at least two clusters")
    folder = args.output or ROOT / "results" / args.mode
    if args.mode == "local" and folder.resolve().is_relative_to(ROOT):
        if not folder.resolve().is_relative_to(ROOT / "results" / "local"):
            parser.error("Use results/local/ or a directory outside the repository for local runs")
    if folder.exists() and any(folder.iterdir()):
        parser.error("Output already contains files. Choose a fresh --output directory.")
    folder.mkdir(exist_ok=True, parents=True)
    cache = ROOT / "data/cache"
    if args.mode == "demo":
        data = synthetic(folder)
        gmt = folder / "demo.gmt"
    else:
        data = adult(cache)
        gmt = go_bp(cache) if args.go else args.gmt
        if args.mode == "local":
            import anndata as ad
            donors = pd.read_csv(args.donors, dtype=str).set_index("sample_id").donor_id
            local = spots_to_counts(ad.read_h5ad(args.spots), donors, args.assay)
            data = combine(data, *local)
    save_inputs(data, folder)
    from .plots import overview, cluster_plot
    overview(folder).savefig(folder / "overview.png", dpi=150)
    if args.mode != "adult":
        subprocess.run(["Rscript", str(ROOT / "Difexpr/edgeR.R"), str(folder / "expr.csv"),
                        str(folder / "annot.csv"), str(folder / "edger")], check=True)
    labels, _, curves = cluster(folder, args.clusters)
    cluster_plot(folder).savefig(folder / "clusters.png", dpi=150)
    print("Cluster sizes", labels.cluster.value_counts().sort_index().to_dict())
    print("Donors per profile", curves.donors.tolist())
    if gmt:
        (folder / "gmt.sha256").write_text(hashlib.sha256(gmt.read_bytes()).hexdigest() + "\n")
        functional(folder, gmt, permutations=100 if args.mode == "demo" else 1000)
    if args.mode == "demo":
        cell_enrichment(folder, folder / "demo.h5ad", ["eligible"], assay="X",
                        permutations=100, name="demo")
    print("Completed", args.mode, folder)


if __name__ == "__main__":
    main()
