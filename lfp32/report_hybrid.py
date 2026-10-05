#!/usr/bin/env python3
"""Insert only fully audited hybrid means into the report and run notes."""
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lfp32.hybrid import OUT, ROOT
from llsh.runtime import write_json


def main():
    audit=json.loads((OUT/"audit.json").read_text())
    results={e:json.loads((OUT/f"e{e}/summary.json").read_text()) for e in (24,27)}
    for e,r in results.items():
        assert r["far_queries"]==r["verified_certificates"]==499
        assert audit[str(e)]["mean_recomputed_exactly"]
    a,b=(results[e]["mean_prover_seconds"] for e in (24,27))
    p=ROOT/"report/additional_discussions.tex"
    text=p.read_text()
    marker="% BEGIN MEASURED HYBRID32 MEANS"
    if marker in text:text=text[:text.index(marker)]
    table=r"""% BEGIN MEASURED HYBRID32 MEANS

Table~\ref{tab:hybrid32-mean} reports the two measured means. The stricter
threshold increases the average because more genuinely far queries require
the exact fallback. All 998 certificates verified, with the expected routing
counts. An initial disk-space interruption was resumed from the last verified
checkpoint; incomplete attempts are excluded.

\begin{table}[htbp]
\centering
\small
\caption{Mean hybrid prover response time over the 499 genuinely far queries
for the two 32-table profiles.}
\label{tab:hybrid32-mean}
\begin{tabular}{lr}
\toprule
Hybrid & Mean prover time (s) \\
\midrule
32-table LSH ($E=24$) + Exact-Flock & \textbf{MEAN24} \\
32-table LSH ($E=27$) + Exact-Flock & \textbf{MEAN27} \\
\bottomrule
\end{tabular}
\end{table}
""".replace("MEAN24",f"{a:.2f}").replace("MEAN27",f"{b:.2f}")
    p.write_text(text.rstrip()+"\n\n"+table)
    markdown=("\n\n## Completed mean prover times\n\n"
              "| Hybrid | Mean prover time over 499 far queries |\n|---|---:|\n"
              f"| 32 tables, E=24 + Exact-Flock | **{a:.2f} s** |\n"
              f"| 32 tables, E=27 + Exact-Flock | **{b:.2f} s** |\n\n"
              "All 998 certificates verified. These are measured response means, including\n"
              "fallback classification, distance scan, fresh proving, serialization, output\n"
              "and IPC. Setup, initialization and verification are excluded.\n")
    p=OUT/"README.md";s=p.read_text();s=s.split("\n\n## Completed mean prover times")[0];p.write_text(s+markdown)
    p=ROOT/"lfp32/README.md";s=p.read_text().replace("No hybrid benchmark was rerun for this profile.",
         "Both 32-table thresholds now have a measured Exact-Flock hybrid benchmark; see below.")
    s=s.split("\n\n## Completed mean prover times")[0]
    p.write_text(s+markdown+"\nRun `python3 lfp32/hybrid.py` from the repository root; use `--threshold 24`\nor `--threshold 27` to select one run. Raw records are in `artifacts/hybrid32/`.\n")
    write_json(OUT/"means.json",{f"E={e}":r["mean_prover_seconds"] for e,r in results.items()})
    print(f"E=24: {a:.6f} s; E=27: {b:.6f} s")


if __name__=="__main__":main()
