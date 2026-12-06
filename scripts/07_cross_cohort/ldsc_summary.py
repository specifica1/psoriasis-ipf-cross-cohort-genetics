from pathlib import Path
import csv
import sys
import math
import re

results = Path(sys.argv[1])
discovery_log = results / "ldsc_discovery.log"
pairs = [
    ("discovery", "FinnGen R12", "GBMI", discovery_log),
    ("A", "FinnGen R12", "Chin", results / "ldsc_A.log"),
    ("B", "Stuart", "GBMI", results / "ldsc_B.log"),
    ("replication", "Stuart", "Chin", results / "ldsc_replication.log"),
]
by_pair = {}
for code, pso, ipf, log in pairs:
    raw = log.read_text(encoding="utf8")
    n, = re.findall(r"(\d+) SNPs with valid alleles", raw)
    summary = raw.split("Summary of Genetic Correlation Results", 1)[1].strip().splitlines()
    fields = summary[1].split()
    assert len(fields) == 12 and "Traceback" not in raw, log
    rg,se,z,p = map(float,fields[2:6])
    intercept,intercept_se = map(float,fields[-2:])
    by_pair[code] = [code,pso,ipf,int(n),rg,se,rg-1.95996398454*se,rg+1.95996398454*se,z,p,
                    intercept,intercept_se,math.erfc(abs(intercept/intercept_se)/math.sqrt(2))]
with (results/"ldsc_2x2.tsv").open("w",encoding="utf8",newline="") as fh:
    writer = csv.writer(fh,delimiter="\t",lineterminator="\n")
    writer.writerow(["pair","psoriasis_GWAS","IPF_GWAS","n_SNPs_with_valid_alleles","rg","SE",
                     "CI_lower","CI_upper","z","P","cross_trait_intercept","intercept_SE","intercept_P"])
    writer.writerows(by_pair.values())

