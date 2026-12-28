"""Differential test: GPT's membership rules against the repository's classify(), on random records.

    python3 -I differential.py REPO GENERATOR.py RECORDS_PER_STRAND SEED

All seven booleans come from GPT's classify(): in his round-32 program the three anchored sets are written by him,
from the text of PREREG v0.15.
"""
import importlib.util, random, sys
from collections import Counter
from multiprocessing import Pool
repo, gen, n, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
sys.path.insert(0, repo)
from analysis import track_b_02_sets as S  # noqa: E402
spec = importlib.util.spec_from_file_location("gpt_gen", gen); G = importlib.util.module_from_spec(spec); spec.loader.exec_module(G)


def mutate(rng, strand):
    s = list(G.REFERENCES[strand])
    for _ in range(rng.choice((0, 0, 1, 1, 2, 2, 3, 4, 8))):
        i = rng.randrange(13, 58); s[i] = rng.choice("ACGT")
    kind = rng.choices(("none", "pair", "indel", "primer", "repeat", "junk", "bad"), (30, 35, 10, 12, 6, 4, 3))[0]
    if kind == "pair":                                   # delete a block here, insert one there: length stays 74
        k = rng.choice((1, 1, 2, 3, 3))
        i = rng.randrange(13, 58 - k); block = s[i:i + k]; del s[i:i + k]
        if rng.random() < 0.5:
            block = [rng.choice("ACGT") for _ in range(k)]
        j = rng.randrange(13, 58 - k + 1); s[j:j] = block
    elif kind == "indel":
        for _ in range(rng.choice((1, 1, 2))):
            i = rng.randrange(13, 58)
            if rng.random() < 0.5:
                del s[i]
            else:
                s.insert(i, rng.choice("ACGT"))
    elif kind == "primer":
        for _ in range(rng.choice((1, 1, 2))):
            i = rng.choice(list(range(0, 13)) + list(range(58, len(s))))
            s[i] = rng.choice("ACGT")
    elif kind == "repeat":
        site = G.reverse_complement(rng.choice((G.LEFT, G.RIGHT)))
        i = rng.randrange(0, len(s) + 1); s[i:i] = list(site[rng.choice((0, 0, 1, 5)):])
    elif kind == "junk":
        if rng.random() < 0.5:
            s = [rng.choice("ACGT") for _ in range(rng.choice((0, 30, 74, 90)))]
        else:
            s = [rng.choice("ACGT") for _ in range(rng.randrange(0, 4))] + s + [rng.choice("ACGT") for _ in range(rng.randrange(0, 4))]
    elif kind == "bad":
        s[rng.randrange(len(s))] = "N"
    record = "".join(s)
    return kind, record[::-1].translate(str.maketrans("ACGT", "TGCA"))


def one(job):
    strand, kind, record = job
    g = G.classify(record, strand)
    m = S.classify(record, strand)
    names = ("d2", "s0_direct", "s0_model", "s1", "s0_anchor", "s0_save1", "s1_anchor")
    theirs = {k: g[k] for k in names}
    mine = dict(d2=m.d2, **{k: getattr(m, k) == "in" for k in names[1:]})
    return strand, kind, record, theirs, mine


if __name__ == "__main__":
    rng = random.Random(seed)
    jobs = []
    for strand in ("minus", "plus"):
        for _ in range(n):
            kind, record = mutate(rng, strand)
            jobs.append((strand, kind, record))
    inside, kinds, bad = Counter(), Counter(), []
    with Pool(2) as pool:
        for strand, kind, record, theirs, mine in pool.imap(one, jobs, chunksize=200):
            kinds[kind] += 1
            for k, v in mine.items():
                inside[k] += v
                if theirs[k] != v:
                    bad.append((strand, kind, k, theirs[k], v, record))
    print("records:", len(jobs), "seed:", seed)
    print("by kind:", dict(sorted(kinds.items())))
    print("records inside each set (repository):", dict(inside))
    print("values compared:", len(jobs) * 7, "differences:", len(bad))
    for row in bad[:12]:
        print(row)
