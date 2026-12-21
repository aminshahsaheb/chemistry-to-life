import csv, hashlib
from functools import lru_cache
from collections import deque

LIMIT=64
HEADER=['id','n_opt','overflow','n_class','n_class_window','n_class_window_internal','n_class_window_start','n_class_window_end','representatives']

def solve(R,Q):
    n,m=len(R),len(Q)
    # Suffix edit-distance DP and exact count of optimal operation strings.
    inf=10**9
    d=[[inf]*(m+1) for _ in range(n+1)]
    cnt=[[0]*(m+1) for _ in range(n+1)]
    d[n][m]=0; cnt[n][m]=1
    for i in range(n,-1,-1):
      for j in range(m,-1,-1):
        if i==n and j==m: continue
        opts=[]
        if i<n and j<m: opts.append((0 if R[i]==Q[j] else 1, i+1,j+1))
        if i<n: opts.append((1,i+1,j))
        if j<m: opts.append((1,i,j+1))
        best=min(c+d[x][y] for c,x,y in opts)
        d[i][j]=best
        cnt[i][j]=sum(cnt[x][y] for c,x,y in opts if c+d[x][y]==best)
    nopt=cnt[0][0]
    if nopt>LIMIT:
      return [nopt,1,'','','','','','']
    @lru_cache(None)
    def enum(i,j):
      if i==n and j==m: return ('',)
      out=[]
      opts=[]
      if i<n and j<m: opts.append(('=' if R[i]==Q[j] else 'X',0 if R[i]==Q[j] else 1,i+1,j+1))
      if i<n: opts.append(('D',1,i+1,j))
      if j<m: opts.append(('I',1,i,j+1))
      for op,c,x,y in opts:
        if c+d[x][y]==d[i][j]: out.extend(op+s for s in enum(x,y))
      return tuple(out)
    aligns=enum(0,0)
    assert len(aligns)==nopt
    aset=set(aligns)
    adj={a:set() for a in aligns}
    for ops in aligns:
      i=j=0; k=0
      while k<len(ops):
        op=ops[k]
        if op in 'ID':
          s=k; a=i; c=j
          while k<len(ops) and ops[k]==op:
            if op=='D': i+=1
            else: j+=1
            k+=1
          e=k; L=e-s
          block_bases=R[a:a+L] if op=='D' else Q[c:c+L]
          if s>0 and ops[s-1]=='=' and block_bases[-1]==(R[a-1] if op=='D' else Q[c-1]):
            v=ops[:s-1]+ops[s:e]+'='+ops[e:]
            if v in aset: adj[ops].add(v); adj[v].add(ops)
          if e<len(ops) and ops[e]=='=' and block_bases[0]==(R[a+L] if op=='D' else Q[c+L]):
            v=ops[:s]+'='+ops[s:e]+ops[e+1:]
            if v in aset: adj[ops].add(v); adj[v].add(ops)
        else:
          if op in '=X': i+=1; j+=1
          k+=1
    seen=set(); reps=[]
    for a in aligns:
      if a in seen: continue
      comp=[]; stack=[a]; seen.add(a)
      while stack:
        x=stack.pop(); comp.append(x)
        for y in adj[x]:
          if y not in seen: seen.add(y); stack.append(y)
      reps.append(min(comp,key=lambda s:tuple({'I':0,'D':1,'X':2,'=':3}[z] for z in s)))
    reps.sort()
    def events(ops):
      ev=[]; i=j=k=0
      while k<len(ops):
        op=ops[k]
        if op=='=': i+=1;j+=1;k+=1
        elif op=='X': ev.append(('X',i,Q[j]));i+=1;j+=1;k+=1
        elif op=='D':
          start=i; bases=[]
          while k<len(ops) and ops[k]=='D': bases.append(R[i]);i+=1;k+=1
          ev.append(('D',start,''.join(bases)))
        elif op=='I':
          start=i;bases=[]
          while k<len(ops) and ops[k]=='I': bases.append(Q[j]);j+=1;k+=1
          ev.append(('I',start,''.join(bases)))
      return ev
    evs=[events(x) for x in reps]
    def wc(lo,hi):
      out=[]
      for ev in evs:
        kept=[]
        for e in ev:
          typ,pos,_=e
          if typ in ('X','D') and 13<=pos<58: kept.append(e)
          elif typ=='I' and lo<=pos<=hi: kept.append(e)
        out.append(tuple(kept))
      return len(set(out))
    return [nopt,0,len(reps),wc(13,58),wc(14,57),wc(13,57),wc(14,58),'|'.join(reps)]

src='/mnt/data/files/Round 25 attachments combined.txt'
s=open(src,encoding='utf-8').read(); name='alignment test vectors.tsv'
a=s.index('===== BEGIN FILE: '+name+' =====')+len('===== BEGIN FILE: '+name+' =====')
b=s.index('===== END FILE: '+name+' =====',a)
rows=list(csv.DictReader(s[a:b].strip().splitlines(),delimiter='\t'))
assert len(rows)==200, len(rows)
out='/mnt/data/alignment_round25_gpt_crosscheck.tsv'
with open(out,'w',newline='',encoding='utf-8') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(HEADER)
 for r in rows:
  vals=solve(r['reference'],r['read'])
  w.writerow([r['id']]+vals)
data=open(out,'rb').read()
print('rows',len(rows),'sha256',hashlib.sha256(data).hexdigest(),'bytes',len(data))
print('overflow',sum(1 for line in data.decode().splitlines()[1:] if line.split('\t')[2]=='1'))
print('header',data.decode().splitlines()[0])
print('first',data.decode().splitlines()[1])
print('last',data.decode().splitlines()[-1])
