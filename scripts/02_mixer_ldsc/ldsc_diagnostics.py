"""Export discovery LDSC diagnostics from the upstream text logs."""
import csv
import re
import sys
from pathlib import Path

folder = Path(sys.argv[1])
labels = {
    "Total Observed scale h2": "h2_observed",
    "Lambda GC": "lambda_gc",
    "Mean Chi^2": "mean_chi_square",
    "Intercept": "intercept",
    "Ratio": "ratio",
    "Total Observed scale gencov": "covariance_observed",
    "Genetic Correlation": "rg",
    "Z-score": "rg_z",
    "P": "rg_p",
}
number = r"[+\-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+\-]?[0-9]+)?"
pattern = re.compile(r"^(" + "|".join(map(re.escape, labels)) + r"): (" + number + r")(?: \((" + number + r")\))?$")
sections = {
    "Heritability of phenotype 1": "FinnGen_R12",
    "Heritability of phenotype 2/2": "GBMI",
    "Genetic Covariance": "cross_trait",
    "Genetic Correlation": "cross_trait",
}
with Path(sys.argv[2]).open("w", encoding="utf-8", newline="") as out:
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(("analysis", "trait", "metric", "estimate", "se", "p", "ci_lower", "ci_upper"))
    for analysis in ("FinnGen_R12.h2", "GBMI.h2", "discovery_rg"):
        trait = analysis.split(".")[0]
        lines = (folder / (analysis + ".log")).read_text(encoding="utf-8").splitlines()
        for index, line in enumerate(lines):
            if line in sections:
                trait = sections[line]
            match = pattern.fullmatch(line)
            if not match:
                continue
            name, value, se = match.groups()
            p = low = high = ""
            if name == "Genetic Correlation" and se and float(se) > 0:
                x, s = float(value), float(se)
                p_line = next((x for x in lines[index+1:index+4] if x.startswith("P: ")), "")
                p = p_line.partition(": ")[2]
                low, high = x-1.959963985*s, x+1.959963985*s
            writer.writerow((analysis, trait, labels[name], value, se or "", p, low, high))
