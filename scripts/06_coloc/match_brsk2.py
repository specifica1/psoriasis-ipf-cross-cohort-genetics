"""Build matched BRSK2 GWAS/eQTL tables using locally obtained GTEx v8 subsets."""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import sys
from pathlib import Path


GENCODE_ID = "ENSG00000174672.15"
GENE = "BRSK2"
CHR = 11
GTEX_TSS_GRCH38 = 1_389_899
CIS_START = GTEX_TSS_GRCH38 - 1_000_000
CIS_END = GTEX_TSS_GRCH38 + 1_000_000
DATASET_ID = "gtex_v8"
DEFAULT_PRIORS = (1e-4, 1e-4, 1e-5)
GWAS_PRIOR_SD = 0.20
EQTL_PRIOR_SD = 0.15



def log(message: str) -> None:
    print(message, flush=True)


def finite_float(value):
    try:
        x = float(value)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def read_gwas_window(path: Path) -> dict[str, dict]:
    records: dict[str, dict] = {}
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            try:
                chrom = int(row["CHR"])
                pos = int(row["BP"])
            except (KeyError, TypeError, ValueError):
                continue
            if chrom != CHR or pos < CIS_START or pos > CIS_END:
                continue
            snp = row.get("SNP", "")
            beta = finite_float(row.get("BETA"))
            se = finite_float(row.get("SE"))
            p = finite_float(row.get("PVAL"))
            eaf = finite_float(row.get("FRQ"))
            if not snp.startswith("rs") or beta is None or se is None or se <= 0:
                continue
            if p is None or not 0 < p <= 1:
                continue
            record = {
                "snp": snp,
                "chr": chrom,
                "position": pos,
                "effect_allele": row.get("A1", ""),
                "other_allele": row.get("A2", ""),
                "beta": beta,
                "se": se,
                "pvalue": p,
                "eaf": eaf,
            }
            old = records.get(snp)
            if old is None or p < old["pvalue"]:
                records[snp] = record
    if not records:
        raise RuntimeError(f"No usable GWAS records found in {path}")
    return records


def read_eqtl_catalogue(path: Path) -> tuple[dict[int, dict], dict]:
    """Read one BRSK2 subset and retain one biallelic variant per position.

    eQTL Catalogue can repeat a variant when it has multiple rsIDs. We first
    collapse those aliases by variant, then remove positions containing more
    than one REF/ALT variant, matching the Catalogue's coloc tutorial.
    """
    by_variant: dict[tuple[int, str, str], dict] = {}
    raw_rows = 0
    usable_rows = 0
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            raw_rows += 1
            if row.get("gene_id", "").split(".")[0] != GENCODE_ID.split(".")[0]:
                continue
            try:
                chrom = int(row["chromosome"])
                pos = int(row["position"])
            except (KeyError, TypeError, ValueError):
                continue
            beta = finite_float(row.get("beta"))
            se = finite_float(row.get("se"))
            pvalue = finite_float(row.get("pvalue"))
            maf = finite_float(row.get("maf"))
            an = finite_float(row.get("an"))
            ref = row.get("ref", "").upper()
            alt = row.get("alt", "").upper()
            if chrom != CHR or not CIS_START <= pos <= CIS_END:
                continue
            if beta is None or se is None or se <= 0 or pvalue is None or not 0 < pvalue <= 1:
                continue
            if not ref or not alt or ref == alt:
                continue
            usable_rows += 1
            key = (pos, ref, alt)
            rsid = row.get("rsid", "")
            if key not in by_variant:
                by_variant[key] = {
                    "position": pos,
                    "ref": ref,
                    "alt": alt,
                    "variant": row.get("variant", f"chr{CHR}_{pos}_{ref}_{alt}"),
                    "rsids": set(),
                    "beta": beta,
                    "se": se,
                    "pvalue": pvalue,
                    "maf": maf,
                    "an": an,
                }
            if rsid.startswith("rs"):
                by_variant[key]["rsids"].add(rsid)

    variants_by_position: dict[int, list[dict]] = {}
    for record in by_variant.values():
        variants_by_position.setdefault(record["position"], []).append(record)
    retained = {}
    multiallelic_positions = 0
    for pos, variants in variants_by_position.items():
        if len(variants) != 1:
            multiallelic_positions += 1
            continue
        record = variants[0]
        record["rsids"] = ";".join(sorted(record["rsids"]))
        retained[pos] = record
    stats = {
        "raw_rows": raw_rows,
        "usable_rows": usable_rows,
        "unique_variants": len(by_variant),
        "multiallelic_positions_removed": multiallelic_positions,
        "retained_positions": len(retained),
    }
    return retained, stats


def logsumexp(values: list[float]) -> float:
    if not values:
        return -math.inf
    m = max(values)
    if not math.isfinite(m):
        return m
    return m + math.log(sum(math.exp(v - m) for v in values))


def logdiffexp(a: float, b: float) -> float:
    if b == -math.inf:
        return a
    if b >= a:
        if b - a < 1e-12:
            return -math.inf
        raise ArithmeticError(f"logdiffexp requires a>b; got {a} <= {b}")
    return a + math.log1p(-math.exp(b - a))


def wakefield_labf(beta: float, se: float, prior_sd: float) -> float:
    v = se * se
    w = prior_sd * prior_sd
    r = w / (v + w)
    z = beta / se
    return 0.5 * (math.log1p(-r) + r * z * z)


def coloc_posteriors(
    labf1: list[float], labf2: list[float], p1: float, p2: float, p12: float
) -> tuple[list[float], list[float]]:
    lsum1 = logsumexp(labf1)
    lsum2 = logsumexp(labf2)
    cross_terms = [a + b for a, b in zip(labf1, labf2)]
    lcross = logsumexp(cross_terms)
    ldistinct = logdiffexp(lsum1 + lsum2, lcross)
    logs = [
        0.0,
        math.log(p1) + lsum1,
        math.log(p2) + lsum2,
        math.log(p1) + math.log(p2) + ldistinct,
        math.log(p12) + lcross,
    ]
    denom = logsumexp(logs)
    pp = [math.exp(v - denom) for v in logs]
    snp_pp_h4 = [math.exp(v - lcross) for v in cross_terms]
    return pp, snp_pp_h4


def classify(pp_h3: float, pp_h4: float) -> str:
    if pp_h4 >= 0.80:
        return "strong_colocalization"
    if pp_h4 >= 0.50:
        return "suggestive_colocalization"
    if pp_h3 > pp_h4:
        return "distinct_signals_H3_gt_H4"
    return "little_or_no_colocalization"


def complement(allele: str) -> str:
    return allele.translate(str.maketrans("ACGT", "TGCA"))


def analyze_pair(
    trait: str,
    tissue: str,
    gwas: dict[str, dict],
    eqtl: dict[int, dict],
    eqtl_stats: dict,
    detail_dir: Path,
):
    gwas_by_position: dict[int, dict] = {}
    for grow in gwas.values():
        old = gwas_by_position.get(grow["position"])
        if old is None or grow["pvalue"] < old["pvalue"]:
            gwas_by_position[grow["position"]] = grow

    shared = []
    allele_mismatches = 0
    strand_flips = 0
    for pos in sorted(set(gwas_by_position).intersection(eqtl)):
        grow = gwas_by_position[pos]
        erow = eqtl[pos]
        galleles = {grow["effect_allele"].upper(), grow["other_allele"].upper()}
        ealleles = {erow["ref"], erow["alt"]}
        strand_flip = False
        if galleles != ealleles:
            complemented = {complement(a) for a in galleles if a and set(a) <= set("ACGT")}
            if len(complemented) == 2 and complemented == ealleles:
                strand_flip = True
                strand_flips += 1
            else:
                allele_mismatches += 1
                continue
        ebeta = finite_float(erow.get("beta"))
        ese = finite_float(erow.get("se"))
        ep = finite_float(erow.get("pvalue"))
        if ebeta is None or ese is None or ese <= 0 or ep is None or not 0 < ep <= 1:
            continue
        shared.append(
            {
                **grow,
                "eqtl_variant": erow["variant"],
                "eqtl_rsids": erow["rsids"],
                "eqtl_ref": erow["ref"],
                "eqtl_alt": erow["alt"],
                "eqtl_maf": erow["maf"],
                "eqtl_an": erow["an"],
                "strand_flip_for_match": strand_flip,
                "eqtl_beta": ebeta,
                "eqtl_se": ese,
                "eqtl_pvalue": ep,
                "gwas_lABF": wakefield_labf(grow["beta"], grow["se"], GWAS_PRIOR_SD),
                "eqtl_lABF": wakefield_labf(ebeta, ese, EQTL_PRIOR_SD),
            }
        )
    if len(shared) < 50:
        raise RuntimeError(f"{trait}/{tissue}: only {len(shared)} usable shared variants")

    labf1 = [r["gwas_lABF"] for r in shared]
    labf2 = [r["eqtl_lABF"] for r in shared]
    pp, snp_pp = coloc_posteriors(labf1, labf2, *DEFAULT_PRIORS)
    for row, value in zip(shared, snp_pp):
        row["SNP_PP_H4"] = value

    detail_path = detail_dir / f"{trait}__{tissue}__BRSK2_coloc_detail.tsv"
    fields = list(shared[0].keys())
    with detail_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(shared)

    top_gwas = min(shared, key=lambda r: r["pvalue"])
    top_eqtl = min(shared, key=lambda r: r["eqtl_pvalue"])
    top_coloc = max(shared, key=lambda r: r["SNP_PP_H4"])
    primary = {
        "trait": trait,
        "tissue": tissue,
        "gene": GENE,
        "gencode_id": GENCODE_ID,
        "genome_build": "GRCh38/hg38",
        "cis_start": CIS_START,
        "cis_end": CIS_END,
        "n_gwas_window": len(gwas),
        "n_eqtl_raw": eqtl_stats["raw_rows"],
        "n_eqtl_usable": eqtl_stats["usable_rows"],
        "n_eqtl_unique_biallelic_positions": len(eqtl),
        "n_allele_mismatch_removed": allele_mismatches,
        "n_strand_flip_matches": strand_flips,
        "n_shared": len(shared),
        "PP.H0": pp[0],
        "PP.H1": pp[1],
        "PP.H2": pp[2],
        "PP.H3": pp[3],
        "PP.H4": pp[4],
        "H4_given_H3_H4": pp[4] / (pp[3] + pp[4]) if pp[3] + pp[4] > 0 else None,
        "classification": classify(pp[3], pp[4]),
        "top_gwas_snp": top_gwas["snp"],
        "top_gwas_p": top_gwas["pvalue"],
        "top_eqtl_snp": top_eqtl["snp"],
        "top_eqtl_p": top_eqtl["eqtl_pvalue"],
        "top_coloc_snp": top_coloc["snp"],
        "top_coloc_snp_PP.H4": top_coloc["SNP_PP_H4"],
        "detail_file": detail_path.name,
    }

    sensitivity = []
    for p12 in (1e-6, 1e-5, 1e-4):
        pps, _ = coloc_posteriors(labf1, labf2, 1e-4, 1e-4, p12)
        sensitivity.append(
            {
                "trait": trait,
                "tissue": tissue,
                "p1": 1e-4,
                "p2": 1e-4,
                "p12": p12,
                "PP.H3": pps[3],
                "PP.H4": pps[4],
                "H4_given_H3_H4": pps[4] / (pps[3] + pps[4]),
                "classification": classify(pps[3], pps[4]),
            }
        )
    return primary, sensitivity


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--eqtl-dir", type=Path, required=True)
    parser.add_argument("--tissues", type=Path, required=True)
    parser.add_argument("--psoriasis", type=Path, required=True)
    parser.add_argument("--ipf", type=Path, required=True)
    args = parser.parse_args()

    out_dir = args.out
    eqtl_dir = args.eqtl_dir
    detail_dir = out_dir / "details"
    detail_dir.mkdir(parents=True, exist_ok=True)
    gwas_paths = {"PSORIASIS": args.psoriasis, "IPF": args.ipf}
    tissues = {trait: [] for trait in gwas_paths}
    with args.tissues.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            tissues[row["trait"]].append(row["tissue"])
    log(f"Selected tissues: {tissues}")

    gwas = {trait: read_gwas_window(path) for trait, path in gwas_paths.items()}
    log("GWAS window counts: " + ", ".join(f"{k}={len(v)}" for k, v in gwas.items()))

    tissue_traits: dict[str, list[str]] = {}
    for trait, trait_tissues in tissues.items():
        for tissue in trait_tissues:
            tissue_traits.setdefault(tissue, []).append(trait)

    eqtl_by_tissue: dict[str, dict[int, dict]] = {}
    eqtl_stats: dict[str, dict] = {}
    for tissue in sorted(tissue_traits):
        eqtl_path = eqtl_dir / f"{tissue}.BRSK2.tsv"
        if not eqtl_path.exists() or eqtl_path.stat().st_size == 0:
            raise FileNotFoundError(f"Missing BRSK2 eQTL subset: {eqtl_path}")
        eqtl_by_tissue[tissue], eqtl_stats[tissue] = read_eqtl_catalogue(eqtl_path)
        log(
            f"{tissue}: raw={eqtl_stats[tissue]['raw_rows']}, "
            f"retained biallelic positions={len(eqtl_by_tissue[tissue])}"
        )

    summaries = []
    sensitivities = []
    for trait in ("IPF", "PSORIASIS"):
        for tissue in tissues[trait]:
            primary, sensitivity = analyze_pair(
                trait, tissue, gwas[trait], eqtl_by_tissue[tissue], eqtl_stats[tissue], detail_dir
            )
            summaries.append(primary)
            sensitivities.extend(sensitivity)
            log(
                f"{trait}/{tissue}: n={primary['n_shared']}, PP.H3={primary['PP.H3']:.6g}, "
                f"PP.H4={primary['PP.H4']:.6g} ({primary['classification']})"
            )

    summaries.sort(key=lambda row: (row["trait"], -row["PP.H4"], row["tissue"]))
    sensitivities.sort(key=lambda row: (row["trait"], row["tissue"], row["p12"]))
    write_csv(out_dir / "BRSK2_GWAS_eQTL_coloc_summary.csv", summaries)
    write_csv(out_dir / "BRSK2_GWAS_eQTL_coloc_prior_sensitivity.csv", sensitivities)

    metadata = {
        "gene": GENE,
        "gencode_id": GENCODE_ID,
        "gtex_dataset": DATASET_ID,
        "genome_build": "GRCh38/hg38",
        "gtex_tss": GTEX_TSS_GRCH38,
        "cis_window": [CIS_START, CIS_END],
        "gwas_prior_sd": GWAS_PRIOR_SD,
        "eqtl_prior_sd": EQTL_PRIOR_SD,
        "default_priors": {"p1": DEFAULT_PRIORS[0], "p2": DEFAULT_PRIORS[1], "p12": DEFAULT_PRIORS[2]},
        "gwas_files": {k: v.name for k, v in gwas_paths.items()},
        "selected_tissues": tissues,
        "eqtl_source": "EMBL-EBI eQTL Catalogue imported GTEx v8 Tabix summary statistics",
        "eqtl_source_base_url": "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/imported/GTEx_V8/ge/",
        "eqtl_qc_by_tissue": eqtl_stats,
    }
    (out_dir / "analysis_metadata.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding="utf-8")
    log(f"Finished. Summary: {out_dir / 'BRSK2_GWAS_eQTL_coloc_summary.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
