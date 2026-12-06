"""Flatten the upstream combined MiXeR metrics for S1 Table."""
import csv
import json
import sys
from pathlib import Path

directory, target = map(Path, sys.argv[1:])
with target.open("w", newline="", encoding="utf-8") as stream:
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(("analysis", "model_section", "metric", "statistic", "value"))
    for name in ("PSORIASIS", "IPF", "PSORIASIS_vs_IPF"):
        for method in ("fit", "test"):
            label = f"{name}.{method}"
            report = json.loads((directory / f"{label}.json").read_text(encoding="utf-8"))
            for section in ("ci", "modelselection"):
                for metric, values in report.get(section, {}).items():
                    if isinstance(values, dict):
                        for statistic, value in values.items():
                            if isinstance(value, (int, float)):
                                writer.writerow((label, section, metric, statistic, value))
                    elif isinstance(values, (int, float)):
                        writer.writerow((label, section, metric, "value", values))
