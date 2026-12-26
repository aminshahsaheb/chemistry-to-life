"""Per-record check: GPT's classify() against the memberships.tsv recorded for the blind run.

    python3 -I check_reads.py GENERATOR.py READS.tsv MEMBERSHIPS.tsv
"""
import csv, importlib.util, sys
spec = importlib.util.spec_from_file_location("gpt_gen", sys.argv[1]); G = importlib.util.module_from_spec(spec); spec.loader.exec_module(G)
reads = list(csv.DictReader(open(sys.argv[2], newline=""), delimiter="\t"))
by = {s: [r["read"] or "" for r in reads if r["strand"] == s] for s in ("minus", "plus")}
rows = list(csv.DictReader(open(sys.argv[3], newline=""), delimiter="\t"))
members = sorted({int(r["member"]) for r in rows})
size = {m: sum(int(r["member"]) == m for r in rows) for m in members}
assert all(n == 31 for n in size.values()) and len(members) == 7
checked = wrong = 0
for m in members:
    mine = [r for r in rows if int(r["member"]) == m]
    # which strand this member holds: the one whose D2 pattern agrees with the file
    scores = {}
    for s, records in by.items():
        scores[s] = sum(G.classify(records[int(r["record"]) - 1], s)["d2"] == (r["d2"] == "1") and
                        G.classify(records[int(r["record"]) - 1], s)["s0_model"] == (r["s0_model"] == "in") for r in mine)
    strand = max(scores, key=scores.get)
    for r in mine:
        g = G.classify(by[strand][int(r["record"]) - 1], strand)
        for name in ("d2", "d2_repeat", "s0_direct", "s0_model", "s1"):
            want = r[name] == ("1" if name in ("d2", "d2_repeat") else "in")
            checked += 1
            if g[name] != want:
                wrong += 1
                print("differs", m, r["record"], strand, name, g[name], r[name])
    print("member", m, strand, "records", len(mine))
print("values checked:", checked, "differences:", wrong)
