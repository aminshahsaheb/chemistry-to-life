"""gap_tied rows of the report, recounted with GPT's functions (his table format does not have them).

    python3 -I gap_tied.py GENERATOR.py READS.tsv TABLES.tsv
"""
import csv, importlib.util, sys
spec = importlib.util.spec_from_file_location("gpt_gen", sys.argv[1]); G = importlib.util.module_from_spec(spec); spec.loader.exec_module(G)
reads = list(csv.DictReader(open(sys.argv[2], newline=""), delimiter="\t"))
rows = [r for r in csv.DictReader(open(sys.argv[3], newline=""), delimiter="\t") if r["table"] == "gap_tied"]
tied = {}
for strand in ("minus", "plus"):
    for r in (x for x in reads if x["strand"] == strand):
        g = G.classify(r["read"] or "", strand)
        for name, member, span in (("S0-anchor", g["s0_anchor"], g["span"]), ("S1-anchor", g["s1_anchor"], g["s1_span"])):
            tied.setdefault((strand, name), 0)
            if member and G.optimal_cost_and_path_count(G.REFERENCES[strand], span)[1] > 1:
                tied[strand, name] += 1
wrong = [r for r in rows if tied[r["strand"], r["set"]] != int(r["value"])]
print("recounted:", {f"{s} {n}": v for (s, n), v in tied.items()})
print("rows of the report:", len(rows), "differences:", len(wrong))
