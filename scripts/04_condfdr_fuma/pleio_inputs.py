"""Align discovery GWAS vectors to the upstream pleioFDR reference order."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import loadmat, savemat
from scipy.special import log_ndtr


def reference(path):
    ref = pd.read_csv(path, sep=r"\s+", usecols=["CHR", "SNP", "BP", "A1", "A2"])
    if ref["SNP"].isna().any() or ref["SNP"].duplicated().any():
        raise ValueError("pleioFDR reference must have unique, nonmissing SNP IDs")
    return ref


def prepare(args):
    ref = reference(args.reference)
    ref["ref_index"] = np.arange(len(ref))
    for trait, path in (("PSORIASIS", args.psoriasis), ("IPF", args.ipf)):
        gwas = pd.read_csv(path, sep="\t", usecols=["SNP", "A1", "A2", "PVAL", "Z", "N"])
        gwas = gwas.dropna(subset=["SNP"]).drop_duplicates(subset=["SNP"], keep=False)
        aligned = ref[["SNP", "A1", "A2", "ref_index"]].merge(
            gwas, on="SNP", suffixes=("_ref", ""), sort=False, validate="one_to_one"
        )
        del gwas
        same = aligned.A1.eq(aligned.A1_ref) & aligned.A2.eq(aligned.A2_ref)
        swap = aligned.A1.eq(aligned.A2_ref) & aligned.A2.eq(aligned.A1_ref)
        bases = {"A": "T", "C": "G", "G": "C", "T": "A"}
        c1, c2 = aligned.A1.map(bases), aligned.A2.map(bases)
        same |= c1.eq(aligned.A1_ref) & c2.eq(aligned.A2_ref)
        swap |= c1.eq(aligned.A2_ref) & c2.eq(aligned.A1_ref)
        keep = (same ^ swap) & aligned.PVAL.between(0, 1) & np.isfinite(aligned.Z) & aligned.N.gt(0)
        if not keep.any():
            raise ValueError(f"No matching reference variants for {trait}")
        actual = aligned.loc[keep]
        idx = actual.ref_index.to_numpy()
        z = actual.Z.to_numpy() * np.where(swap[keep], -1, 1)
        p = actual.PVAL.to_numpy()
        with np.errstate(divide="ignore"):
            lp = np.where(p > 0, -np.log10(p), -(np.log(2) + log_ndtr(-np.abs(z))) / np.log(10))
        vectors = {}
        for name, values in (("logpvec", lp), ("zvec", z), ("nvec", actual.N)):
            vec = np.full((len(ref), 1), np.nan, dtype=float)
            vec[idx, 0] = values
            vectors[name + trait] = vec
        savemat(args.out / f"{trait}.mat", vectors, do_compression=True)
        print(f"{trait}: {len(idx)} aligned variants")


def export(args):
    ref = reference(args.reference)
    mats = [args.job / n for n in ("result.mat", "results.mat") if (args.job / n).is_file()]
    if len(mats) != 1:
        raise ValueError(f"Expected one pleioFDR result MAT in {args.job}")
    fdr = loadmat(mats[0], variable_names=["fdrmat"])["fdrmat"].ravel()
    if len(ref) != len(fdr):
        raise ValueError("pleioFDR result length differs from reference")
    cohort = "GBMI" if args.job.name.startswith("condfdr_IPF") else "FinnGen_R12"
    demographics = pd.read_csv(args.datasets, sep="\t").set_index("dataset")
    samples = int(demographics.loc[cohort, ["cases", "controls"]].sum())
    if samples <= 0:
        raise ValueError(f"Invalid study sample size for {cohort}")
    fuma = ref.assign(FDR=fdr, N=samples)
    fuma = fuma.loc[fuma.FDR.between(0, 1)].copy()
    fuma["FDR"] = fuma.FDR.clip(lower=1e-300)
    fuma[["CHR", "BP", "SNP", "A1", "A2", "FDR", "N"]].to_csv(
        str(args.prefix) + "_sumstats.tsv.gz", sep="\t", index=False
    )
    # ConjFDR also writes a locus CSV with Z scores. Use the FDR table for leads.
    leads_files = sorted(path for path in args.job.glob("*_loci.csv") if "_zscore_" not in path.name)
    if len(leads_files) != 1:
        raise ValueError(f"Expected one pleioFDR loci CSV in {args.job}")
    leads = pd.read_csv(leads_files[0])
    lead_ids = leads["snpid"].dropna().astype(str)
    selected = ref.assign(fdr=fdr)
    selected = selected.loc[selected.SNP.isin(lead_ids) & (selected.fdr < args.threshold), ["SNP", "CHR", "BP"]]
    selected.set_axis(["rsID", "chr", "pos"], axis=1).to_csv(
        str(args.prefix) + "_predefined_leads.tsv", sep="\t", index=False
    )
    if selected.empty:
        print(f"No predefined lead passes FDR < {args.threshold:g} in {args.job.name}")


parser = argparse.ArgumentParser(description=__doc__)
modes = parser.add_subparsers(dest="mode", required=True)
prep = modes.add_parser("prepare")
for name in ("reference", "out", "psoriasis", "ipf"):
    prep.add_argument(name, type=Path)
post = modes.add_parser("export")
for name in ("reference", "job", "prefix"):
    post.add_argument(name, type=Path)
post.add_argument("threshold", type=float)
post.add_argument("datasets", type=Path)
args = parser.parse_args()
if args.mode == "prepare":
    prepare(args)
else:
    export(args)
