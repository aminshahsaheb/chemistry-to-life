"""Re-run GPT's OPEN7-B3 check and compare it with his CSV and with the saved results of the repository.

    python3 -I reproduce_open7b3.py HIS.py STUBDIR LIB.so HIS.csv RESULTS_DIR

numba is not installed here. STUBDIR holds a numba.py whose njit leaves the function in plain Python, and LIB.so is
edit_cost.c, a translation of his one compiled function, used in its place for speed. The translation is first compared
with his own function, run unchanged in plain Python, on 1,500 reads. His generator, primer flags and statistics run
as he wrote them.
"""
import csv, ctypes, hashlib, importlib.util, json, sys
from multiprocessing import Pool
import numpy as np

his_path, stub, lib_path, his_csv, results = sys.argv[1:6]
sys.path.insert(0, stub)
spec = importlib.util.spec_from_file_location("gpt_open7", his_path); G = importlib.util.module_from_spec(spec); spec.loader.exec_module(G)
own_dp = G._edit_cost_ways
lib = ctypes.CDLL(lib_path)


def fast_dp(reads, ref):
    reads, ref = np.ascontiguousarray(reads, dtype=np.uint8), np.ascontiguousarray(ref, dtype=np.uint8)
    n, L = reads.shape
    cost, many = np.empty(n, dtype=np.int16), np.empty(n, dtype=np.uint8)
    lib.edit_cost_ways(reads.ctypes.data_as(ctypes.c_void_p), ctypes.c_int(n), ctypes.c_int(L),
                       ref.ctypes.data_as(ctypes.c_void_p), cost.ctypes.data_as(ctypes.c_void_p),
                       many.ctypes.data_as(ctypes.c_void_p))
    return cost, many


G._edit_cost_ways = fast_dp
own_seed = G.seed_of


def registered_seed(strand, rep):
    text = f"OPEN7-B3|s005-copy-q20|{strand}|{rep:02d}"
    return int.from_bytes(hashlib.sha256(text.encode("ascii")).digest()[:8], "big")


def one(job):
    seeds, strand, rep = job
    G.seed_of = own_seed if seeds == "his" else registered_seed
    spans, paired, apart, changed, mat = G.generate_s005_copy_q20(strand, rep, 50000)
    strict, anchor, save1, tied, ham, costs, ways = G.align_selection(mat, strand)
    p0, p1 = G.primer_flags(spans)
    X = mat[:, G.LO:G.HI] != np.frombuffer(G.REFS[strand][G.LO:G.HI].encode(), dtype=np.uint8)
    members = {"S0-model": p0 & strict, "S0-anchor": p0 & anchor, "S0-save1": p0 & save1,
               "S1": p1 & strict, "S1-anchor": p1 & anchor, "S0-direct": p0}
    out = {}
    for name, keep in members.items():
        st = G.within_triplet_stats(X[keep], strand)
        st.update(N=int(keep.sum()), with_pair=int((keep & paired).sum()), tied=int((keep & tied).sum()))
        out[name] = st
    out["no-pair truth"] = dict(G.within_triplet_stats(X[~paired], strand), with_pair=0, tied=None)
    return seeds, strand, rep, out


def close(a, b):
    if a is None or b is None:
        return a is None and b is None
    return abs(float(a) - float(b)) <= 1e-9 * max(1.0, abs(float(a)))


def main():
    # 1. the translation against his own function
    spans, paired, apart, changed, mat = G.generate_s005_copy_q20("minus", 1, 50000)
    ref = np.frombuffer(G.REFS["minus"].encode(), dtype=np.uint8)
    hard = np.flatnonzero((mat != ref).sum(axis=1) >= 2)[:1500]
    c1, w1 = own_dp(mat[hard], ref)
    c2, w2 = fast_dp(mat[hard], ref)
    print("translation against his function:", len(hard), "reads,",
          int((c1 != c2).sum()), "costs differ,", int((w1 != w2).sum()), "path counts differ", flush=True)
    # 2. all his rows with his seeds, and the same with the registered seeds against the saved results
    jobs = [(s, strand, rep) for s in ("his", "registered") for strand in ("minus", "plus") for rep in range(1, 11)]
    with Pool(2) as pool:
        done = {(s, strand, rep): out for s, strand, rep, out in pool.imap(one, jobs)}
    rows = list(csv.DictReader(open(his_csv, newline="")))
    bad = values = 0
    for r in rows:
        mine = done["his", r["strand"], int(r["rep"])][r["set"]]
        for col, key in (("N", "N"), ("with_pair", "with_pair"), ("gap_tied_members", "tied"), ("R0", "R0"),
                         ("R1", "R1"), ("R2", "R2"), ("E", "E"), ("SE0", "SE0"), ("SE1", "SE1"), ("SE2", "SE2")):
            values += 1
            if not close(None if r[col] == "" else r[col], mine[key]):
                bad += 1
                print("differs", r["strand"], r["rep"], r["set"], col, r[col], mine[key])
    print("his CSV:", len(rows), "rows,", values, "values,", bad, "differences")
    bad = values = 0
    for strand in ("minus", "plus"):
        for rep in range(1, 11):
            saved = json.load(open(f"{results}/s005-copy-q20_{strand}_{rep:02d}.json"))
            mine = done["registered", strand, rep]
            for name, got in mine.items():
                ref_row = saved["reads_without_pair"] if name == "no-pair truth" else saved["sets"][name]
                keys = [("N", "N"), ("R0", "R0"), ("R1", "R1"), ("R2", "R2"), ("E", "E")]
                if name != "no-pair truth":
                    keys += [("with_pair", "with_pair"), ("tied_members", "tied")]
                for a, b in keys:
                    values += 1
                    if not close(ref_row[a], got[b]):
                        bad += 1
                        print("differs", strand, rep, name, a, ref_row[a], got[b])
    print("saved results, registered seeds, repetitions 1 to 10:", values, "values,", bad, "differences")


if __name__ == "__main__":
    main()
