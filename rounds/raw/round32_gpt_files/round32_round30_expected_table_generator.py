#!/usr/bin/env python3
"""Independent expected-table generator for the 62 synthetic Round-30 reads, extended per PREREG v0.15.

Standard library only. Does not import the chemistry-to-life repository.
Input TSV columns: id, strand, read (FASTA-record orientation).
Output TSV columns: set, strand, table, key, value.

The written membership definitions are reimplemented directly:
- S0-direct: valid 74-nt authors-filter span.
- S0-direct-norepeat: S0-direct without repeated exact primer sites.
- S0-model / S1: every optimal alignment is the position-by-position one.
- S0-anchor / S1-anchor: saving = Hamming - global edit distance is zero.
- S0-save1: saving is zero or one.
The matrix is always computed position-by-position, as specified in PREREG.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
from collections import Counter
from pathlib import Path

LEFT = "GATGCCATGCCGACCC"
RIGHT = "CGGTTGGCAGCCC"
BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGT", "TGCA")
REFERENCES = {
    "minus": "GGGCTGCCAACCGGGGCGGGCTCGATTCCGTTATCAATGTCCGACTGCGCTGCCCTGCGGGTCGGCATGGCATC",
    "plus": "GGGCTGCCAACCGGGCAGGGCAGCGCAGTCGGACATTGATAACGGAATCGAGCCCGCCGGGTCGGCATGGCATC",
}
MATRIX_SETS = (
    "S0-direct", "S0-direct-norepeat", "S0-model",
    "S0-anchor", "S0-save1", "S1", "S1-anchor",
)

def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]

def occurrences(sequence: str, site: str) -> list[int]:
    found, start = [], sequence.find(site)
    while start >= 0:
        found.append(start)
        start = sequence.find(site, start + 1)
    return found

def primer_candidates(sequence: str, site: str) -> list[int]:
    half, found = len(site) // 2, set()
    for part, offset in ((site[:len(site)//2], 0), (site[len(site)//2:], len(site)//2)):
        for at in occurrences(sequence, part):
            start = at - offset
            window = sequence[start:start + len(site)] if start >= 0 else ""
            if len(window) == len(site) and sum(a != b for a, b in zip(window, site)) <= 1:
                found.add(start)
    return sorted(found)

def optimal_cost_and_path_count(reference: str, read: str) -> tuple[int, int]:
    """Global unit-cost Levenshtein distance and exact number of optimal paths."""
    n, m = len(reference), len(read)
    cost = [[0] * (m + 1) for _ in range(n + 1)]
    paths = [[1] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        cost[i][0] = i
    for j in range(m + 1):
        cost[0][j] = j
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            vals = (
                cost[i - 1][j - 1] + (reference[i - 1] != read[j - 1]),
                cost[i - 1][j] + 1,
                cost[i][j - 1] + 1,
            )
            best = min(vals)
            cost[i][j] = best
            paths[i][j] = sum(
                p for p, v in zip(
                    (paths[i - 1][j - 1], paths[i - 1][j], paths[i][j - 1]), vals
                ) if v == best
            )
    return cost[n][m], paths[n][m]

def selection_cost(reference: str, span: str) -> tuple[int, int, int]:
    """Return (Hamming, optimum edit cost, saving)."""
    if len(span) != len(reference) or set(span) - set(BASES):
        raise ValueError("selection_cost expects equal-length A/C/G/T strings")
    hamming = sum(a != b for a, b in zip(reference, span))
    optimum, _n_paths = optimal_cost_and_path_count(reference, span)
    return hamming, optimum, hamming - optimum

def strict_gap_free(reference: str, span: str) -> bool:
    hamming, optimum, _saving = selection_cost(reference, span)
    _cost, n_paths = optimal_cost_and_path_count(reference, span)
    return optimum == hamming and n_paths == 1

def authors_span(record: str) -> str | None:
    if LEFT not in record or RIGHT not in record:
        return None
    left, right = record.index(LEFT), record.index(RIGHT)
    raw = record[left:right + len(RIGHT)]
    return reverse_complement(raw) if len(raw) == 74 else None

def classify(record: str, strand: str) -> dict:
    reference = REFERENCES[strand]
    valid = bool(record) and not (set(record) - set(BASES))
    left, right = occurrences(record, LEFT), occurrences(record, RIGHT)
    repeat = len(left) > 1 or len(right) > 1
    span = authors_span(record)
    d2 = span is not None
    direct = d2 and valid
    direct_norepeat = direct and not repeat

    s0_model = s0_anchor = s0_save1 = False
    if direct_norepeat:
        h, optimum, saving = selection_cost(reference, span)
        _cost, n_paths = optimal_cost_and_path_count(reference, span)
        s0_model = (saving == 0 and n_paths == 1)
        s0_anchor = (saving == 0)
        s0_save1 = (saving <= 1)

    lc, rc = primer_candidates(record, LEFT), primer_candidates(record, RIGHT)
    s1_span, s1, s1_anchor = None, False, False
    if (
        valid and len(lc) == 1 and len(rc) == 1
        and lc[0] + len(LEFT) <= rc[0]
        and rc[0] + len(RIGHT) - lc[0] == 74
    ):
        s1_span = reverse_complement(record[lc[0]:rc[0] + len(RIGHT)])
        h, optimum, saving = selection_cost(reference, s1_span)
        _cost, n_paths = optimal_cost_and_path_count(reference, s1_span)
        s1 = (saving == 0 and n_paths == 1)
        s1_anchor = (saving == 0)

    return {
        "valid": valid, "d2": d2, "span": span, "repeat": repeat,
        "s0_direct": direct, "s0_direct_norepeat": direct_norepeat,
        "s0_model": s0_model, "s0_anchor": s0_anchor, "s0_save1": s0_save1,
        "s1": s1, "s1_span": s1_span, "s1_anchor": s1_anchor,
    }

def triplet_blocks(strand: str) -> list[list[int]]:
    starts = range(0, 45, 3) if strand == "minus" else (0,3,6,9,12,15,18,27,30,33,36,39,42)
    return [[s, s+1, s+2] for s in starts]

def matrix_rows(spans: list[str], strand: str) -> list[tuple[str, str, int]]:
    ref = REFERENCES[strand][13:58]
    codes = [
        [0 if b == ref[i] else BASES.index(b)+1 for i,b in enumerate(span[13:58])]
        for span in spans
    ]
    wrong = [[x > 0 for x in row] for row in codes]
    k_read = [sum(row) for row in wrong]
    rows: list[tuple[str,str,int]] = [("reads","all",len(codes))]
    def add(table, key, value):
        if value:
            rows.append((table,str(key),int(value)))
    for j in range(45):
        add("position_errors",j+1,sum(row[j] for row in wrong))
    for j in range(45):
        for b,base in enumerate(BASES):
            if base != ref[j]:
                add("substitution",f"{j+1}:{ref[j]}>{base}",sum(row[j] == b+1 for row in codes))
    for name,predicate in (
        ("0",lambda x:x==0),("1",lambda x:x==1),("2",lambda x:x==2),("3+",lambda x:x>=3)
    ):
        add("errors_per_read",name,sum(predicate(k) for k in k_read))
    for t,block in enumerate(triplet_blocks(strand),1):
        counts=[sum(row[j] for j in block) for row in wrong]
        for nerr in range(4):
            add("triplet_errors",f"{t}:{nerr}",sum(x==nerr for x in counts))
    if strand=="plus":
        for nerr in range(7):
            add("hexamer_errors",nerr,sum(sum(row[21:27])==nerr for row in wrong))
    for group,predicate in (
        ("1",lambda x:x==1),("2",lambda x:x==2),("3+",lambda x:x>=3)
    ):
        haps=Counter(
            tuple((j,codes[i][j]) for j in range(45) if codes[i][j]>0)
            for i,k in enumerate(k_read) if predicate(k)
        )
        sizes=list(haps.values())
        multiplicities=Counter(sizes)
        add("haplotype",f"{group}:distinct",len(sizes))
        add("haplotype",f"{group}:largest",max(sizes,default=0))
        add("haplotype",f"{group}:reads_in_repeated",sum(x for x in sizes if x>=2))
        for mult,count in sorted(multiplicities.items()):
            add("haplotype_multiplicity",f"{group}:{mult}",count)
    return rows

def generate(input_path: Path, output_path: Path, only_new: bool=False):
    with input_path.open(encoding="utf-8",newline="") as f:
        reads=list(csv.DictReader(f,delimiter="\t"))
    if len(reads)!=62 or Counter(r["strand"] for r in reads)!={"minus":31,"plus":31}:
        raise ValueError("expected exactly 62 records: 31 minus and 31 plus")
    ann=[{**r,"m":classify(r["read"],r["strand"])} for r in reads]
    sets=("S0-anchor","S0-save1","S1-anchor") if only_new else MATRIX_SETS
    selected_counts={}
    rows=[]
    for set_name in sets:
        for strand in ("minus","plus"):
            subset=[]
            for r in ann:
                if r["strand"] != strand: continue
                m=r["m"]
                include={
                    "S0-direct":m["s0_direct"],
                    "S0-direct-norepeat":m["s0_direct_norepeat"],
                    "S0-model":m["s0_model"],
                    "S0-anchor":m["s0_anchor"],
                    "S0-save1":m["s0_save1"],
                    "S1":m["s1"],
                    "S1-anchor":m["s1_anchor"],
                }[set_name]
                if include:
                    span=m["s1_span"] if set_name.startswith("S1") else m["span"]
                    if span is None or len(span)!=74:
                        raise AssertionError(f"{r['id']} entered {set_name} without a 74-nt span")
                    subset.append(span)
            selected_counts[(set_name,strand)]=len(subset)
            for table,key,value in matrix_rows(subset,strand):
                rows.append((set_name,strand,table,key,value))
    with output_path.open("w",encoding="ascii",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(("set","strand","table","key","value"))
        w.writerows(rows)
    digest=hashlib.sha256(output_path.read_bytes()).hexdigest()
    print("memberships:")
    for set_name in sets:
        print(set_name, {s:selected_counts[(set_name,s)] for s in ("minus","plus")})
    print(f"rows={len(rows)}")
    print(f"sha256={digest}")
    return len(rows),digest

def main():
    p=argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("input",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--only-new",action="store_true",help="write only S0-anchor, S0-save1 and S1-anchor")
    a=p.parse_args()
    generate(a.input,a.output,a.only_new)

if __name__=="__main__":
    main()
