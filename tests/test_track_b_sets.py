"""Track B pipeline, steps 1 and 2 (PREREG sections 3 and 8): the aligner and the read sets, on synthetic reads only."""
import csv
import json
import random
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

from analysis import alignment_signature as A
from analysis import track_b_00_register as R
from analysis import track_b_01_align as AL
from analysis import track_b_02_sets as S
from analysis.track_a_authors_filter import CORRECT, LEFT, RIGHT, authors_filter, rc_dna
from test_track_b import BASE, build, expected_for

ROOT = Path(__file__).resolve().parents[1]
GPT_CASES = ROOT / "rounds/raw/round28_gpt_files/round28_track_b02_synthetic_cases.tsv"


def read_of(product):
    """A record in the orientation of the FASTA files from a sequence in the orientation of the reference."""
    return rc_dna(product)


def gpt_cases():
    with open(GPT_CASES, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_the_thirty_cases_of_the_second_analyst():
    """Expected answers written by GPT from PREREG v0.11 before the set builder existed (round 28)."""
    rows = gpt_cases()
    assert len(rows) == 30 and len({r["id"] for r in rows}) == 30
    for r in rows:
        m = S.classify(r["read"], r["strand"])
        mine = dict(rejected_class=str(m.status), D2=str(int(m.d2)), D2_repeat=str(int(m.d2_repeat)),
                    exact_primer_repeat_any=str(int(m.repeat)), S0_model=str(int(m.s0_model == "in")),
                    S1=str(int(m.s1 == "in")), S2=str(int(m.s2 == "in")),
                    extracted_span_length=str(m.span_length or ""))
        assert mine == {k: r[k] for k in mine}, r["id"]


def alignment_vectors():
    out = A.read_vectors(ROOT / "analysis/results/alignment_test_vectors.tsv")
    return out + A.read_vectors(ROOT / "rounds/raw/round28_gpt_files/holdout/holdout_vectors.tsv")


def test_aligner_agrees_with_the_reference_functions_on_all_committed_vectors():
    vectors = alignment_vectors()
    assert len(vectors) == 600
    for vid, ref, read in vectors:
        a, c = AL.align(ref, read), A.classify(ref, read)
        assert (a.overflow, a.one_class, a.one_class_nomerge) == (c["overflow"], c["usable_class"], c["usable_nomerge"]), vid
        assert a.n_opt == c["n_opt"], vid
        if not a.overflow:
            optima = A.optimal_alignments(ref, read)
            assert a.gap_free == all("I" not in o and "D" not in o for o in optima), vid


def test_aligner_limit_and_input():
    assert AL.align("AAACCCCA", "CCCCAAACC")[:2] == (64, False)
    assert AL.align("AAAAACCC", "ACACCAAA")[:2] == (65, True)
    assert AL.align("AAAAA", "AAAAAAAAAA")[:2] == (252, True)
    for bad in ("", "ACGN", "acgt"):
        with pytest.raises(ValueError):
            AL.align("ACGT", bad)


def every_alignment(ref, read):
    """Every alignment of two strings as an ops string, by plain recursion: no dynamic programme, no pipeline code."""
    if not ref and not read:
        yield ""
        return
    if ref and read:
        for rest in every_alignment(ref[1:], read[1:]):
            yield ("=" if ref[0] == read[0] else "X") + rest
    if ref:
        for rest in every_alignment(ref[1:], read):
            yield "D" + rest
    if read:
        for rest in every_alignment(ref, read[1:]):
            yield "I" + rest


def by_enumeration(ref, read):
    """(number of optima, all gap-free, one class, one class without merge moves, saving), from the definitions alone. A move
    takes one whole gap block one column past a match column; both ends of a move must be optimal alignments (an
    alignment in that set has '=' only where the letters agree, so membership is the validity of the move)."""
    everything = list(every_alignment(ref, read))
    cost = min(len(a) - a.count("=") for a in everything)
    best = {a for a in everything if len(a) - a.count("=") == cost}

    def one_class(merge):
        parent = {a: a for a in best}

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a

        for a in best:
            for block in re.finditer("I+|D+", a):
                s, e = block.span()
                moved = []
                if s and a[s - 1] == "=":
                    moved.append(a[:s - 1] + a[s:e] + "=" + a[e:])
                if e < len(a) and a[e] == "=":
                    moved.append(a[:s] + "=" + a[s:e] + a[e + 1:])
                for b in moved:
                    if b in best and (merge or len(re.findall("I+|D+", b)) == len(re.findall("I+|D+", a))):
                        parent[find(a)] = find(b)
        return len({find(a) for a in best}) == 1

    saving = sum(x != y for x, y in zip(ref, read)) - cost if len(ref) == len(read) else None
    return len(best), all("I" not in a and "D" not in a for a in best), one_class(True), one_class(False), saving


def test_aligner_against_enumeration_of_every_alignment():
    """The aligner calls the functions it was first compared with, so that comparison only checks the wrapper (GPT,
    round 29). This oracle shares no code with them: it lists every alignment and applies the definitions."""
    short = [format(n, f"0{length}b").replace("0", "A").replace("1", "C")
             for length in range(1, 5) for n in range(2 ** length)]
    pairs = [(a, b) for a in short for b in short]
    rng = random.Random(30)
    for _ in range(300):
        ref = "".join(rng.choice("ACG") for _ in range(rng.randint(3, 6)))
        read = list(ref)
        for _ in range(rng.randint(1, 3)):
            i = rng.randrange(len(read)) if read else 0
            kind = rng.choice(("sub", "ins", "del"))
            read[i:i + (kind != "ins")] = [] if kind == "del" else [rng.choice("ACG")]
        if 0 < len(read) <= 6:
            pairs.append((ref, "".join(read)))
    pairs += [("AA", "AAAA"), ("AAAA", "AAAAAC"), ("AAAAA", "AAAAAAAAAA")]
    split_without_merge = several_classes = 0
    savings = set()
    for ref, read in pairs:
        n, gap_free, one, nomerge, saving = by_enumeration(ref, read)
        got = AL.align(ref, read)
        assert got.n_opt == n and got.overflow == (n > 64) and got.saving == saving, (ref, read)
        savings.add(saving)
        if n <= 64:
            assert (got.gap_free, got.one_class, got.one_class_nomerge) == (gap_free, one, nomerge), (ref, read)
            several_classes += not one
            split_without_merge += one and not nomerge
    assert len(pairs) > 1100 and several_classes > 100 and split_without_merge > 0    # the oracle had work to do
    assert {None, 0, 1, 2} <= savings


@pytest.mark.parametrize("strand", ["minus", "plus"])
def test_the_shortcut_for_one_substitution_equals_the_full_computation(strand):
    ref = CORRECT[strand]
    reads = [ref] + [ref[:i] + b + ref[i + 1:] for i in range(len(ref)) for b in "ACGT" if b != ref[i]]
    for read in reads:
        assert A.optimum(ref, read)[1] == 1
        assert A.optimal_alignments(ref, read) == ["".join("=" if x == y else "X" for x, y in zip(ref, read))]
        assert AL.align(ref, read) == AL.Alignment(1, False, True, True, True, 0)


def test_occurrences_and_candidates_against_brute_force():
    twice = RIGHT + RIGHT[1:]                                     # the two copies share one C
    assert twice.count(RIGHT) == 1 and S.occurrences(twice, RIGHT) == [0, len(RIGHT) - 1]
    rng = random.Random(29)
    for site in (LEFT, RIGHT):
        for _ in range(3000):
            near = list(site)
            for i in rng.sample(range(len(site)), rng.randint(0, 3)):
                near[i] = rng.choice("ACGT")
            text = "".join(rng.choice("ACG") for _ in range(rng.randint(0, 9))) + "".join(near)
            text = text[rng.randint(0, 2):] + "".join(rng.choice("CGT") for _ in range(rng.randint(0, 9)))
            brute = [i for i in range(len(text) - len(site) + 1)
                     if sum(a != b for a, b in zip(text[i:i + len(site)], site)) <= 1]
            assert S.candidates(text, site) == brute
            assert S.occurrences(text, site) == [m.start() for m in re.finditer(f"(?={site})", text)]


def test_span_edges_of_s2_and_overlapping_repeat():
    """Edges that the thirty cases of round 28 do not reach."""
    product = CORRECT["minus"]
    record = read_of(product)
    assert record.startswith(LEFT) and record.endswith(RIGHT) and len(record) == 74
    for extra in (-3, -2, 2, 3):                                  # spans 71, 72, 76, 77
        body = record[:30] + record[30 - extra:] if extra < 0 else record[:30] + "A" * extra + record[30:]
        m = S.classify(body, "minus")
        assert m.span_length == 74 + extra and m.status == 7 and not m.d2 and m.s1 == "span_not_74"
        assert (m.s2 == "span_outside_72_76") == (m.span_length not in (72, 76))
    shared = record + RIGHT[1:]                                   # a second RIGHT that shares the last C of the first
    m = S.classify(shared, "minus")
    assert shared.count(RIGHT) == 1 and m.repeat and m.status == 2 and m.d2 and m.d2_repeat
    assert m.s0_model == "primer_repeat" and m.s2 == "primer_repeat" and m.s1 == "several_candidates"
    two_off = "TT" + record[2:]                                   # LEFT at distance 2: not a candidate
    assert S.classify(two_off, "minus").s1 == "no_candidate"


def test_overflow_is_its_own_reason():
    """A read with more than 64 optimal alignments: counted as overflow, never cut to 64."""
    rng = random.Random(3)
    product = CORRECT["minus"]
    for _ in range(4000):
        core = list(product[13:61])
        for _ in range(9):
            i = rng.randrange(len(core))
            kind = rng.choice(("sub", "ins", "del"))
            core[i:i + 1] = {"sub": [rng.choice("ACGT")], "ins": [core[i], rng.choice("ACGT")], "del": []}[kind]
        span = product[:13] + "".join(core) + product[61:]
        if len(span) in S.S2_SPANS and A.optimum(product, span)[1] > AL.LIMIT:
            break
    else:
        pytest.fail("no read with more than 64 optimal alignments was built")
    m = S.classify(read_of(span), "minus")
    assert m.s2 == m.s2_nomerge == "overflow"
    assert m.s0_model in ("overflow", "not_d2") and m.s1 in ("overflow", "span_not_74", "no_candidate", "several_candidates")


def random_records(n=1500, seed=5):
    """Edited copies of the two references: substitutions, indels, primer damage, repeats, odd letters."""
    rng = random.Random(seed)
    for _ in range(n):
        strand = rng.choice(("minus", "plus"))
        s = read_of(CORRECT[strand])
        for _ in range(rng.choice((0, 0, 1, 1, 2, 3, 5))):
            i = rng.randrange(len(s))
            kind = rng.choice(("sub", "sub", "ins", "del", "repeat", "cut", "odd"))
            s = (s[:i] + rng.choice("ACGT") + s[i + 1:] if kind == "sub" else
                 s[:i] + rng.choice("ACGT") + s[i:] if kind == "ins" else
                 s[:i] + s[i + 1:] if kind == "del" else
                 s + rng.choice((LEFT, RIGHT)) if kind == "repeat" else
                 s[i:] + s[:i] if kind == "cut" else s[:i] + "N" + s[i + 1:])
        yield strand, s


def test_status_and_membership_invariants_on_random_records():
    seen = Counter()
    for strand, record in random_records():
        m = S.classify(record, strand)
        seen[m.status] += 1
        assert m.d2 == (authors_filter(record) is not None)
        if m.status == 8:
            assert m.d2                                           # code 8 is always in D2
        if m.status in (3, 4, 5, 6, 7):
            assert not m.d2                                       # codes 3 to 7 never are
        assert m.d2_repeat == (m.d2 and m.repeat)
        if m.status == 1:                                         # an invalid record enters no set
            assert "in" not in (m.s0_direct, m.s0_model, m.s0_anchor, m.s0_save1, m.s1, m.s1_anchor, m.s2,
                                m.s2_nomerge)
        if m.status == 2:
            assert "in" not in (m.s0_model, m.s0_anchor, m.s0_save1, m.s1, m.s1_anchor, m.s2, m.s2_nomerge)
        assert (m.s0_direct == "in") == (m.d2 and m.status != 1)
        if m.s0_model == "in":
            assert m.s0_direct == "in" and m.status == 8 and m.s2 == "in"
        if m.s2_nomerge == "in":
            assert m.s2 == "in"
        # the rules are nested: strict within anchored within save1 within S0-direct; the same for S1
        assert (m.s0_model != "in" or m.s0_anchor == "in") and (m.s0_anchor != "in" or m.s0_save1 == "in")
        assert m.s0_save1 != "in" or m.s0_direct == "in"
        assert m.s1 != "in" or m.s1_anchor == "in"
    assert set(seen) == set(S.STATUS)                             # every code occurs


def archive_of(path, records):
    files = {}
    for name in R.SELF_FILES:
        strand = S.STRAND[name]
        mine = [r for s, r in records if s == strand]
        files[BASE + f"processed_self/{name}.fasta"] = "".join(f">r{k}\n{r}\n" for k, r in enumerate(mine)).encode()
    return build(path, files=files)


def test_registration_and_sets_from_one_end_to_the_other(tmp_path):
    records = list(random_records(n=120, seed=11)) + [("minus", "")]
    zp = archive_of(tmp_path / "a.zip", records)
    R.register(zp, tmp_path / "reg", expect=expected_for(zp))
    summary = S.build(zp, tmp_path / "reg", tmp_path / "sets", command=["x"])
    again = S.build(zp, tmp_path / "reg", tmp_path / "sets_again")
    assert summary == again
    for name in ("memberships.tsv", "sets.json"):
        assert (tmp_path / "sets" / name).read_bytes() == (tmp_path / "sets_again" / name).read_bytes()
    rows = [x.split("\t") for x in (tmp_path / "sets/memberships.tsv").read_text().splitlines()]
    assert rows[0] == list(S.COLUMNS) and list(summary["files"]) == list(R.SELF_FILES)
    for name, f in summary["files"].items():
        mine = [r for s, r in records if s == f["strand"]]
        expected = [S.classify(r, f["strand"]) for r in mine]
        got = [x for x in rows[1:] if int(x[0]) == f["member"]]
        assert f["d1"] == len(mine) == len(got) and [int(x[2]) for x in got] == [m.status for m in expected]
        assert [x[7:] for x in got] == [[m.s0_model, m.s1, m.s2, m.s2_nomerge, m.s0_anchor, m.s0_save1, m.s1_anchor]
                                        for m in expected]
        for loose, strict in (("s0_anchor", "s0_model"), ("s1_anchor", "s1")):
            assert f["gap_tied"][loose] == f["sets"][loose].get("in", 0) - f["sets"][strict].get("in", 0)
        # reconciliation: every set accounts for every record, and the status codes add up
        assert sum(f["status"].values()) == f["d1"] == f["d2"] + f["s3"]
        assert all(sum(v.values()) == f["d1"] for v in f["sets"].values())
        o = f["s0_model_and_s1"]
        assert o["both"] + o["s0_model_only"] == f["sets"]["s0_model"].get("in", 0)
        assert o["both"] + o["s1_only"] == f["sets"]["s1"].get("in", 0)
        assert f["s0_direct_in_without_d2_repeat"] <= f["s0_direct_in_with_d2_repeat"] <= f["d2"]
    report = json.loads((tmp_path / "sets/run_report.json").read_text())
    assert report["memberships_sha256"] == summary["memberships"]["sha256"] and report["command"] == ["x"]
    assert str(tmp_path) not in (tmp_path / "sets/sets.json").read_text() + (tmp_path / "sets/run_report.json").read_text()


def test_sets_refuse_another_archive_and_an_existing_folder(tmp_path):
    zp = archive_of(tmp_path / "a.zip", list(random_records(n=10, seed=1)))
    other = archive_of(tmp_path / "b.zip", list(random_records(n=10, seed=2)))
    R.register(zp, tmp_path / "reg", expect=expected_for(zp))
    with pytest.raises(R.Fatal, match="not the registered one"):
        S.build(other, tmp_path / "reg", tmp_path / "sets")
    assert not (tmp_path / "sets").exists()
    run = [sys.executable, "-I", str(ROOT / "analysis/track_b_02_sets.py"), str(zp),
           "--registration", str(tmp_path / "reg"), "--out", str(tmp_path / "sets")]
    first = subprocess.run(run, capture_output=True, text=True, cwd=tmp_path)
    assert first.returncode == 0, first.stderr
    before = (tmp_path / "sets/sets.json").read_bytes()
    second = subprocess.run(run, capture_output=True, text=True, cwd=tmp_path)
    assert second.returncode == 1 and "exists already" in second.stderr
    assert (tmp_path / "sets/sets.json").read_bytes() == before
    assert not [p for p in tmp_path.iterdir() if ".partial-" in p.name]


GPT_ROUND30 = ROOT / "rounds/raw/round30_gpt_files/round30_track_b03_synthetic_reads.tsv"


def test_the_three_alignment_rules_at_their_edges():
    """Reads that GPT built in round 30, one per edge and strand: a tie with a gapped alignment (08), a gap that saves
    one unit (19) and one that saves two (20)."""
    with open(GPT_ROUND30, encoding="utf-8") as fh:
        rows = {r["id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    want = {"08-across-triplet-23": (0, "in", "in"),
            "19-saving-1": (1, "gap_cheaper", "in"),
            "20-saving-2": (2, "gap_cheaper", "gap_cheaper_by_2_or_more")}
    for prefix, strand in (("m-", "minus"), ("p-", "plus")):
        for name, (saving, anchor, save1) in want.items():
            r = rows[prefix + name]
            assert r["strand"] == strand
            a = AL.align(CORRECT[strand], authors_filter(r["read"]))
            m = S.classify(r["read"], strand)
            assert a.saving == saving and not a.gap_free, prefix + name
            assert (m.s0_model, m.s0_anchor, m.s0_save1, m.s1_anchor) == (
                "internal_indel_or_ambiguous", anchor, save1, anchor), prefix + name
