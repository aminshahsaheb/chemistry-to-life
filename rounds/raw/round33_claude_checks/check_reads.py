"""Per-record check: GPT's classify() against the memberships.tsv recorded for the blind run, all seven booleans.

    python3 -I check_reads.py GENERATOR.py READS.tsv MEMBERSHIPS.tsv
"""
import csv, importlib.util, sys
spec = importlib.util.spec_from_file_location("gpt_gen", sys.argv[1]); G = importlib.util.module_from_spec(spec); spec.loader.exec_module(G)
reads = list(csv.DictReader(open(sys.argv[2], newline=""), delimiter="\t"))
by = {s: [r["read"] or "" for r in reads if r["strand"] == s] for s in ("minus", "plus")}
rows = list(csv.DictReader(open(sys.argv[3], newline=""), delimiter="\t"))
members = sorted({int(r["member"]) for r in rows})
assert len(members) == 7 and all(sum(int(r["member"]) == m for r in rows) == 31 for m in members)
checked, wrong, inside = 0, 0, {}
for m in members:
    mine = [r for r in rows if int(r["member"]) == m]
    # which strand this member holds: the one whose D2 and S0-model pattern agrees with the file
    scores = {}
    for s, records in by.items():
        got = [G.classify(records[int(r["record"]) - 1], s) for r in mine]
        scores[s] = sum(g["d2"] == (r["d2"] == "1") and g["s0_model"] == (r["s0_model"] == "in")
                        for g, r in zip(got, mine))
    strand = max(scores, key=scores.get)
    for r in mine:
        g = G.classify(by[strand][int(r["record"]) - 1], strand)
        values = dict(d2=g["d2"], d2_repeat=g["d2"] and g["repeat"], s0_direct=g["s0_direct"], s0_model=g["s0_model"],
                      s0_anchor=g["s0_anchor"], s0_save1=g["s0_save1"], s1=g["s1"], s1_anchor=g["s1_anchor"])
        for name, value in values.items():
            want = r[name] == ("1" if name in ("d2", "d2_repeat") else "in")
            checked += 1
            inside[name] = inside.get(name, 0) + want
            if value != want:
                wrong += 1
                print("differs", m, r["record"], strand, name, value, r[name])
    print("member", m, strand, "records", len(mine))
print("records inside, all seven files:", inside)
print("values checked:", checked, "differences:", wrong)
