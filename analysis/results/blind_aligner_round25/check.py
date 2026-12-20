import itertools, re
rows=[l.rstrip('\n').split('\t') for l in open('vectors.tsv')][1:]
out={l.split('\t')[0]:l.rstrip('\n').split('\t') for l in open('output.tsv')}
def valid_cost(ops,R,Q):
    i=j=0;c=0
    for ch in ops:
        if ch in '=X':
            if i>=len(R) or j>=len(Q): return None
            if (R[i]==Q[j])!=(ch=='='): return None
            i+=1;j+=1;c+= ch=='X'
        elif ch=='I':
            if j>=len(Q): return None
            j+=1;c+=1
        else:
            if i>=len(R): return None
            i+=1;c+=1
    return c if (i,j)==(len(R),len(Q)) else None
def brute(R,Q):
    best=None;al=[]
    for L in range(max(len(R),len(Q)),len(R)+len(Q)+1):
        for t in itertools.product('=XID',repeat=L):
            s=''.join(t)
            if s.count('=')+s.count('X')+s.count('D')!=len(R): continue
            c=valid_cost(s,R,Q)
            if c is None: continue
            if best is None or c<best: best=c;al=[s]
            elif c==best: al.append(s)
    return al
def nbrs(a,R,Q):
    # independent: try every full-block shift by one, and accept if result valid with same cost
    res=set()
    for m in re.finditer(r'I+|D+',a):
        s,e=m.span();blk=m.group()
        if s>0 and a[s-1]=='=': res.add(a[:s-1]+blk+'='+a[e:])
        if e<len(a) and a[e]=='=': res.add(a[:s]+'='+blk+a[e+1:])
    # keep only valid ones with same cost (valid shift <=> base-pair-valid)
    c0=valid_cost(a,R,Q)
    return {b for b in res if valid_cost(b,R,Q)==c0}
n=0
for id_,R,Q in sorted(rows,key=lambda r:len(r[1])+len(r[2])):
    if len(R)+len(Q)>11 or n>=25: continue
    al=brute(R,Q);n+=1
    o=out[id_]
    assert int(o[1])==len(al),(id_,)
    adj={a:nbrs(a,R,Q) for a in al}
    for a in al:
        for b in adj[a]: adj[b].add(a)
    seen=set();reps=[]
    for a in al:
        if a in seen: continue
        st=[a];seen.add(a);comp=[a]
        while st:
            x=st.pop()
            for y in adj[x]:
                if y not in seen: seen.add(y);st.append(y);comp.append(y)
        mp=str.maketrans('IDX=','0123')
        reps.append(min(comp,key=lambda s:s.translate(mp)))
    assert '|'.join(sorted(reps))==o[8],(id_,reps,o[8])
    assert int(o[3])==len(reps)
    print(id_,R,Q,len(al),len(reps),'ok')
print('checked',n)
