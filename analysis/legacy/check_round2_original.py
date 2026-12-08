"""SUPERSEDED. Original round-2 check script, kept only so the numbers quoted in docs/supplement_fa_rev14.md (9.3-9.4) can be reproduced.
Known flaw (corrections.yaml X-11): in the Price toy the trait probability is drawn per individual, not per group, so groups have no
composition heterogeneity. Use analysis/price_check.py instead. Run: python3 analysis/legacy/check_round2_original.py"""
import math, random
random.seed(7)

# ---- Q1: triplet-clustering of errors
q_nt=0.941; L=45; T=15
for name,perfect in (("(-) NNN pool",0.109),("(+)",0.434)):
    lnp=math.log(perfect)/T          # ln(1-e_t)
    e_t=1-math.exp(lnp)
    print(name,"perfect=",perfect,"per-triplet error e_t=%.4f"%e_t, "indep-nt implied q=%.4f"%(perfect**(1/L)))
# m = mean mismatched nt per wrong triplet that reconciles 94.1% nt fidelity with 10.9% perfect
e_t=1-0.109**(1/T)
m=(1-q_nt)*3/e_t
print("m (mismatches per wrong triplet) needed for (-): %.3f"%m)
# apply same m to (+) : nt error implied
e_t_plus=1-0.434**(1/T)
print("(+) nt-level error implied with same m: %.4f -> q+=%.4f"%(e_t_plus*m/3,1-e_t_plus*m/3))
# two-step cycle
Qc=0.109*0.434
print("two-step cycle Q=%.4f sigma_min=%.1f"%(Qc,1/Qc))
print("sigma_min single strand (-) %.2f, (+) %.2f"%(1/0.109,1/0.434))

# stalling: if fidelity measured on full-length products, independent errors -> perfect = q^L exactly (no gap)
e=0.059;s=0.5
eprime=e*(1-s)/(1-e*s)
print("stall model: e'=%.4f  perfect among full-length=%.4f  (1-e')^45=%.4f"%(eprime,((1-e)/(1-e*s))**45,(1-eprime)**45))

# molecule-level heterogeneity: mixture of two classes with same mean q
for qa,qb in ((0.98,0.90),(0.97,0.91)):
    mean_q=(qa+qb)/2
    print("mixture",qa,qb,"mean q=%.3f  E[q^45]=%.4f  mean_q^45=%.4f"%(mean_q,(qa**45+qb**45)/2,mean_q**45))

# ---- Q3: multilevel Price identity with unequal group sizes, with mutation (transmission) term
G=60
groups=[]
for g in range(G):
    n=random.choice([2,3,5,8,13,21,34])
    zs=[1 if random.random()<random.betavariate(2,2) else 0 for _ in range(n)]  # z=1 cooperator
    groups.append(zs)
# fitness: within-group parasite advantage, group-level benefit of cooperators
def w_ind(z,pbar): return max(0.0, 1.0 + 0.3*(1-z) + 1.5*pbar)   # parasite (z=0) +0.3 ; benefit of group frac coop 1.5
inds=[]  # (g,z,w,dz)
for g,zs in enumerate(groups):
    pbar=sum(zs)/len(zs)
    for z in zs:
        w=w_ind(z,pbar)
        dz=random.gauss(0,0.05)  # transmission bias (mutation) of descendants' mean trait
        inds.append((g,z,w,dz))
n=len(inds)
wbar=sum(i[2] for i in inds)/n; zbar=sum(i[1] for i in inds)/n
cov_tot=sum((i[2]-wbar)*(i[1]-zbar) for i in inds)/n
trans=sum(i[2]*i[3] for i in inds)/n
# group stats
import collections
bg=collections.defaultdict(list)
for i in inds: bg[i[0]].append(i)
between=0; within=0; between_eq=0
wg_means=[];zg_means=[]
for g,lst in bg.items():
    ng=len(lst); pi=ng/n
    wg=sum(x[2] for x in lst)/ng; zg=sum(x[1] for x in lst)/ng
    between+=pi*(wg-wbar)*(zg-zbar)
    within+=pi*sum((x[2]-wg)*(x[1]-zg) for x in lst)/ng
    wg_means.append(wg); zg_means.append(zg)
# naive equal-weight between term
mw=sum(wg_means)/len(wg_means); mz=sum(zg_means)/len(zg_means)
between_eq=sum((a-mw)*(b-mz) for a,b in zip(wg_means,zg_means))/len(wg_means)
print("\nPrice identity check (unequal group sizes)")
print("Cov(w,z) total      = %.6f"%cov_tot)
print("between (pi=n_g/n)  = %.6f"%between)
print("within  (pi=n_g/n)  = %.6f"%within)
print("sum                 = %.6f  (diff %.2e)"%(between+within,cov_tot-between-within))
print("between, equal wts  = %.6f  <- does NOT close the identity: eq-weight between + pi-weighted within = %.6f"%(between_eq,between_eq+within))
print("w*dz transmission term E(w dz)=%.6f ; wbar*dzbar = %.6f"%(trans,wbar*(trans/wbar)))
print("total w_bar*Delta z_bar = %.6f"%(cov_tot+trans))
