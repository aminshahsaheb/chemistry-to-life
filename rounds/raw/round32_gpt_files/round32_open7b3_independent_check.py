#!/usr/bin/env python3
"""Independent OPEN7-B3 reproduction for arm s005-copy-q20 (synthetic reads only).

Requires numpy and numba. It does not import the chemistry-to-life repository.
Default run: both strands, 10 replicates, 50,000 reads each. Outputs a per-replicate CSV.
"""
import argparse, csv, hashlib, json, math, platform, sys, time
from pathlib import Path
import numpy as np
from numba import njit

REFS = {
 "minus":"GGGCTGCCAACCGGGGCGGGCTCGATTCCGTTATCAATGTCCGACTGCGCTGCCCTGCGGGTCGGCATGGCATC",
 "plus":"GGGCTGCCAACCGGGCAGGGCAGCGCAGTCGGACATTGATAACGGAATCGAGCCCGCCGGGTCGGCATGGCATC"
}
LO, HI = 13, 58
LEFT="GATGCCATGCCGACCC"
RIGHT="CGGTTGGCAGCCC"
BASES="ACGT"
TRANSITION={"A":"G","G":"A","C":"T","T":"C"}
TRANSVERSIONS={"A":"CT","G":"CT","C":"AG","T":"AG"}

def occ_positions(text, site):
    out=[]
    i=text.find(site)
    while i>=0:
        out.append(i)
        i=text.find(site,i+1)
    return out

def candidate_positions(text, site):
    half=len(site)//2
    found=set()
    for part,off in ((site[:half],0),(site[half:],half)):
        for i in occ_positions(text,part):
            start=i-off
            win=text[start:start+len(site)] if start>=0 else ""
            if len(win)==len(site) and sum(a!=b for a,b in zip(win,site))<=1:
                found.add(start)
    return sorted(found)

def rc_dna(seq):
    comp={"A":"T","C":"G","G":"C","T":"A"}
    return "".join(comp[b] for b in reversed(seq))

def seed_of(strand,rep):
    return int.from_bytes(hashlib.sha256(f"GPT-R32-INDEPENDENT|s005-copy-q20|{strand}|{rep:02d}".encode("ascii")).digest()[:8],"big")

def triplet_block_starts(strand):
    if strand=="minus": return list(range(0,45,3))
    return [0,3,6,9,12,15,18,27,30,33,36,39,42]

def generate_s005_copy_q20(strand,rep,n=50000):
    rng=np.random.default_rng(seed_of(strand,rep))
    ref=REFS[strand]
    window=ref[LO:HI]
    W=np.broadcast_to(np.frombuffer(window.encode(),dtype=np.uint8),(n,45)).copy()
    # Per-site independent substitutions, rate .005; transition .7, each transversion .15
    rows,cols=np.nonzero(rng.random((n,45))<0.005)
    kinds=rng.random(len(rows))
    old=W[rows,cols]
    trans=np.fromiter((ord(TRANSITION[chr(b)]) for b in old),dtype=np.uint8,count=len(old))
    tv0=np.fromiter((ord(TRANSVERSIONS[chr(b)][0]) for b in old),dtype=np.uint8,count=len(old))
    tv1=np.fromiter((ord(TRANSVERSIONS[chr(b)][1]) for b in old),dtype=np.uint8,count=len(old))
    new=np.where(kinds<0.70,trans,np.where(kinds<0.85,tv0,tv1)).astype(np.uint8)
    W[rows,cols]=new
    paired=rng.random(n)<0.20
    starts=triplet_block_starts(strand)
    pairs=[(i,j) for i in range(len(starts)) for j in range(len(starts)) if abs(i-j)>=2]
    apart=np.zeros(n,dtype=np.int16)
    changed=np.zeros(n,dtype=bool)
    for r in np.flatnonzero(paired):
        i,j=pairs[int(rng.integers(len(pairs)))]
        donor=starts[i]; receiver=starts[j]
        letters=W[r,donor:donor+3].copy()
        rest=np.concatenate((W[r,:donor],W[r,donor+3:]))
        at=receiver-3 if donor<receiver else receiver
        moved=np.concatenate((rest[:at],letters,rest[at:]))
        changed[r]=not np.array_equal(moved,W[r])
        W[r]=moved
        apart[r]=abs(i-j)
    spanmat=np.concatenate((np.broadcast_to(np.frombuffer(ref[:LO].encode(),dtype=np.uint8),(n,LO)),W,
                            np.broadcast_to(np.frombuffer(ref[HI:].encode(),dtype=np.uint8),(n,len(ref)-HI))),axis=1)
    spans=[bytes(row).decode("ascii") for row in spanmat]
    return spans, paired, apart, changed, spanmat

@njit
def _edit_cost_ways(reads, ref):
    n, L = reads.shape
    out_cost = np.empty(n, dtype=np.int16)
    out_many = np.empty(n, dtype=np.uint8)
    for r in range(n):
        prev = np.arange(L+1, dtype=np.int16)
        prevw = np.ones(L+1, dtype=np.uint8)
        for i in range(1,L+1):
            cur = np.empty(L+1, dtype=np.int16)
            curw = np.empty(L+1, dtype=np.uint8)
            cur[0] = i
            curw[0] = 1
            for j in range(1,L+1):
                d = prev[j-1] + (0 if reads[r,j-1] == ref[i-1] else 1)
                u = prev[j] + 1
                l = cur[j-1] + 1
                best = d
                if u < best: best = u
                if l < best: best = l
                ways = 0
                if d == best: ways += int(prevw[j-1])
                if u == best: ways += int(prevw[j])
                if l == best: ways += int(curw[j-1])
                if ways > 2: ways = 2
                cur[j] = best
                curw[j] = ways
            prev, prevw = cur, curw
        out_cost[r] = prev[L]
        out_many[r] = prevw[L]
    return out_cost, out_many

def align_selection(spanmat,strand):
    refarr=np.frombuffer(REFS[strand].encode(),dtype=np.uint8)
    ham=(spanmat!=refarr).sum(axis=1).astype(np.int16)
    costs=ham.copy()
    ways=np.ones(len(ham),dtype=np.uint8)
    hard=np.flatnonzero(ham>=2)
    if len(hard):
        ec, ew=_edit_cost_ways(spanmat[hard],refarr)
        costs[hard]=ec
        ways[hard]=ew
    saving=ham-costs
    strict=(saving==0)&(ways==1)
    anchor=(saving==0)
    save1=(saving<=1)
    tied=(saving==0)&(ways>1)
    return strict,anchor,save1,tied,ham,costs,ways

def primer_flags(spans):
    s0=np.zeros(len(spans),dtype=bool)
    s1=np.zeros(len(spans),dtype=bool)
    for i,span in enumerate(spans):
        rec=rc_dna(span)
        Ls,Rs=occ_positions(rec,LEFT),occ_positions(rec,RIGHT)
        s0[i]=(len(Ls)==1 and len(Rs)==1 and Rs[0]>=Ls[0] and Rs[0]+len(RIGHT)-Ls[0]==74)
        cl,cr=candidate_positions(rec,LEFT),candidate_positions(rec,RIGHT)
        s1[i]=(len(cl)==1 and len(cr)==1 and cl[0]+len(LEFT)<=cr[0] and cr[0]+len(RIGHT)-cl[0]==74)
    return s0,s1

def make_blocks(P,segments=None,size=3,shift=0):
    if segments is None: segments=[(0,P)]
    blocks=[]; used=set()
    for a,b in segments:
        i=a+shift
        while i+size<=b:
            blocks.append(list(range(i,i+size)))
            used.update(range(i,i+size))
            i+=size
    blocks += [[j] for j in range(P) if j not in used]
    return sorted(blocks,key=lambda x:x[0])

def elementary_symmetric(w,kmax):
    e=np.zeros(kmax+1,dtype=np.float64); e[0]=1.0
    for x in w:
        e[1:]+=x*e[:-1]
    return e

def block_pair_moments(w,blocks,kmax):
    tmax=sum(len(b)*(len(b)-1)//2 for b in blocks)
    D=np.zeros((kmax+1,tmax+1),dtype=np.float64)
    D[0,0]=1.0
    for b in blocks:
        e=elementary_symmetric(w[np.asarray(b)],len(b))
        new=np.zeros_like(D)
        for c in range(len(b)+1):
            t=c*(c-1)//2
            if e[c]==0 or c>kmax: continue
            new[c:,t:]+=e[c]*D[:kmax+1-c,:tmax+1-t]
        D=new
    tot=D.sum(axis=1)
    tau=np.arange(tmax+1,dtype=float)
    Ek=np.divide((D*tau).sum(axis=1),tot,out=np.zeros(kmax+1),where=tot>0)
    E2=np.divide((D*tau**2).sum(axis=1),tot,out=np.zeros(kmax+1),where=tot>0)
    Vk=np.maximum(E2-Ek**2,0.0)
    return Ek,Vk

def frame_stats(X,blocks,weights=None):
    X=np.asarray(X,dtype=bool)
    N,P=X.shape
    if N==0: return {"R":None,"se":None,"obs":0,"exp":0}
    w=np.clip(X.mean(axis=0),1e-6,0.999)
    w=w/(1.0-w)
    k=X.sum(axis=1).astype(int)
    kmax=int(k.max())
    Ek,Vk=block_pair_moments(w,blocks,kmax)
    nk=np.bincount(k,minlength=kmax+1).astype(float)
    obs=0.0
    for b in blocks:
        if len(b)>1:
            c=X[:,b].sum(axis=1)
            obs+=float((c*(c-1)/2).sum())
    exp=float(np.dot(nk,Ek))
    var=float(np.dot(nk,Vk))
    return {"R":obs/exp if exp>0 else None,"se":math.sqrt(var)/exp if exp>0 and var>0 else 0.0,
            "obs":obs,"exp":exp}

def within_triplet_stats(X,strand):
    X=np.asarray(X,dtype=bool)
    if strand=="plus":
        X=np.concatenate((X[:,0:21],X[:,27:45]),axis=1)
        segments=[(0,21),(21,39)]
    else:
        segments=[(0,45)]
    result={}
    for shift in (0,1,2):
        blocks=make_blocks(X.shape[1],segments,3,shift)
        result[shift]=frame_stats(X,blocks)
    r0,r1,r2=(result[s]["R"] for s in (0,1,2))
    den=max(r1,r2)-1.0
    E=(r0-1.0)/den if den>=0.05 else None
    return {"N":len(X),"R0":r0,"R1":r1,"R2":r2,"E":E,
            "SE0":result[0]["se"],"SE1":result[1]["se"],"SE2":result[2]["se"],
            "denominator":den}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n",type=int,default=50000)
    ap.add_argument("--reps",type=int,default=10)
    ap.add_argument("--out",type=Path,default=Path("open7b3_s005_copy_q20.csv"))
    args=ap.parse_args()
    fields=["strand","rep","seed","set","N","with_pair","pair_admission","gap_tied_members",
            "R0","R1","R2","E","SE0","SE1","SE2","no_pair_truth"]
    with args.out.open("w",encoding="utf-8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=fields)
        writer.writeheader()
        for strand in ("minus","plus"):
            refwin=np.frombuffer(REFS[strand][LO:HI].encode(),dtype=np.uint8)
            for rep in range(1,args.reps+1):
                t0=time.time()
                spans,paired,apart,changed,mat=generate_s005_copy_q20(strand,rep,args.n)
                strict,anchor,save1,tied,ham,costs,ways=align_selection(mat,strand)
                p0,p1=primer_flags(spans)
                if np.any(p0!=p1):
                    raise RuntimeError(f"{strand} rep {rep}: S0/S1 primer eligibility differs")
                X=(mat[:,LO:HI]!=refwin)
                members={"S0-model":p0&strict,"S0-anchor":p0&anchor,"S0-save1":p0&save1,
                         "S1":p1&strict,"S1-anchor":p1&anchor,"S0-direct":p0}
                pair_n=int(paired.sum())
                for name,keep in members.items():
                    st=within_triplet_stats(X[keep],strand)
                    writer.writerow({"strand":strand,"rep":rep,"seed":seed_of(strand,rep),"set":name,
                        "N":int(keep.sum()),"with_pair":int((keep&paired).sum()),
                        "pair_admission":float((keep&paired).sum()/pair_n) if pair_n else "",
                        "gap_tied_members":int((keep&tied).sum()),"R0":st["R0"],"R1":st["R1"],
                        "R2":st["R2"],"E":st["E"],"SE0":st["SE0"],"SE1":st["SE1"],"SE2":st["SE2"],
                        "no_pair_truth":False})
                st=within_triplet_stats(X[~paired],strand)
                writer.writerow({"strand":strand,"rep":rep,"seed":seed_of(strand,rep),"set":"no-pair truth",
                    "N":st["N"],"with_pair":0,"pair_admission":0,"gap_tied_members":"",
                    "R0":st["R0"],"R1":st["R1"],"R2":st["R2"],"E":st["E"],
                    "SE0":st["SE0"],"SE1":st["SE1"],"SE2":st["SE2"],"no_pair_truth":True})
                print(f"{strand} rep {rep}: N_pair={pair_n}, primer_pass={int(p0.sum())}, "
                      f"strict_pair_share={((p0&strict&paired).sum()/pair_n):.4f}, "
                      f"anchor_pair_share={((p0&anchor&paired).sum()/pair_n):.4f}, "
                      f"seconds={time.time()-t0:.2f}",flush=True)
    print(f"wrote {args.out} sha256={hashlib.sha256(args.out.read_bytes()).hexdigest()}")

if __name__=="__main__":
    main()
