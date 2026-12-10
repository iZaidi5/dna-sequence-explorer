"""CLI dashboard: python cli.py -n 10 [--csv out.csv] [--json out.json]"""
import argparse
import json
import os

import pandas as pd

from dna_core import SPLITS, SUBSETS, run, summarize


def main() -> None:
    p = argparse.ArgumentParser(description="Stream OpenGenome2 records and compute DNA metrics.")
    p.add_argument("-n", "--num-records", type=int, default=10)
    p.add_argument("--split", choices=SPLITS, default="train")
    p.add_argument("--subset", choices=[k.split()[0] for k in SUBSETS], default="default",
                   help="gtdb_v220_stitched, imgpr and ncbi_eukaryotic_genomes carry organism tags")
    p.add_argument("--skip", type=int, default=0, help="records to skip before analyzing")
    p.add_argument("--csv", help="write results to this CSV file")
    p.add_argument("--json", help="write results to this JSON file")
    a = p.parse_args()

    stats, secs = run(a.num_records, a.subset, a.split, a.skip, os.getenv("HF_TOKEN"))
    df = pd.DataFrame([s.as_dict() for s in stats])
    cols = ["record", "organism", "domain", "length_bp", "pct_a", "pct_t", "pct_c", "pct_g", "pct_n_other", "gc_content"]
    print(f"\nOpenGenome2 | subset={a.subset} split={a.split} | {len(stats)} records in {secs:.1f}s\n")
    print(df[cols].to_string(index=False, float_format=lambda x: f"{x:.2f}"))
    if not any(s.organism != "Unknown" for s in stats):
        print("\nNo organism tags in these records. Try --subset gtdb_v220_stitched, imgpr or "
              "ncbi_eukaryotic_genomes.")
    print("\nSummary:", json.dumps(summarize(stats)))
    if a.csv:
        df.to_csv(a.csv, index=False)
        print(f"Saved {a.csv}")
    if a.json:
        with open(a.json, "w") as f:
            json.dump({"summary": summarize(stats), "records": [s.as_dict() for s in stats]}, f, indent=2)
        print(f"Saved {a.json}")


if __name__ == "__main__":
    main()
