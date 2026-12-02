"""Example SingleM OTU table: inst/extdata/example_contigs/singlem_otus.tsv

The 30 OTUs with most reads of 3 marker genes in 4 samples of PRJNA1340876,
from the archives of `singlem pipe --archive-otu-table` (SingleM 0.21.3).

Usage: python -I data-raw/example_singlem_otus.py <folder with <sample>.otu.json.gz>
"""
import gzip
import json
import os
import sys

SAMPLES = ["T0-C1", "T0-O1", "T3-C-D-1", "T3-O-D-1"]
GENES = ["S3.1.ribosomal_protein_L2_rplB", "S3.5.ribosomal_protein_S2_rpsB",
         "S3.7.ribosomal_protein_S7"]
FIELDS = ("gene", "sample", "sequence", "num_hits", "coverage", "taxonomy")
TOP = 30

archives = sys.argv[1]
out = os.path.join("inst", "extdata", "example_contigs", "singlem_otus.tsv")
with open(out, "w", newline="\n") as fo:
    fo.write("\t".join(FIELDS) + "\n")
    for s in SAMPLES:
        with gzip.open(os.path.join(archives, f"{s}.otu.json.gz"), "rt") as f:
            d = json.load(f)
        i = {k: d["fields"].index(k) for k in FIELDS}
        for g in GENES:
            rows = sorted((o for o in d["otus"] if o[i["gene"]] == g),
                          key=lambda o: -o[i["num_hits"]])
            for o in rows[:TOP]:
                vals = [f"{o[i[k]]:.2f}" if k == "coverage" else str(o[i[k]]) for k in FIELDS]
                fo.write("\t".join(vals) + "\n")
