import numpy as np, time, argparse

def elem_sym(w,kmax):
    e=np.zeros(kmax+1);e[0]=1.0
    for x in w:e[1:]+=x*e[:-1]
    return e

def pi_pairs(w,kmax):
    P=len(w); ek=elem_sym(w,kmax); out=np.zeros((kmax+1,P,P))
    for i in range(P):
      for j in range(i+1,P):
        er=elem_sym(np.delete(w,[i,j]),max(kmax-2,0))
        for k in range(2,kmax+1):
          if ek[k]>0: out[k,i,j]=out[k,j,i]=w[i]*w[j]*er[k-2]/ek[k]
    return out

def make_E(k,w,blocks):
    km=int(k.max()); nk=np.bincount(k,minlength=km+1).astype(float)
    pm=(nk[:,None,None]*pi_pairs(w,km)).sum(axis=0)
    return np.array([[pm[np.ix_(blocks[a],blocks[b])].sum() if a!=b else 0.0 for b in range(len(blocks))] for a in range(len(blocks))])

def spread_from_O(O,E):
    ii=np.triu_indices(O.shape[0],1)
    return np.std(np.log((O[ii]+0.5)/(E[ii]+0.5)))

def observed_O(X,blocks):
    C=np.stack([X[:,b].sum(1) for b in blocks],axis=1).astype(np.float64)
    O=C.T@C; np.fill_diagonal(O,0)
    return O

def sample_batch(k,w,dp,rng,m):
    n=len(k);P=len(w);km=dp.shape[1]-1
    r=np.tile(k,m);Y=np.zeros((m*n,P),np.bool_)
    for j in range(P-1,-1,-1):
      rr=np.minimum(np.maximum(r,0),km)
      den=dp[j+1,rr]
      num=w[j]*dp[j,np.minimum(np.maximum(rr-1,0),km)]
      p=np.divide(num,den,out=np.zeros_like(num),where=(r>0)&(den>0))
      take=rng.random(m*n)<p
      Y[:,j]=take;r-=take
    return Y.reshape(m,n,P)

def run(X,B=1000,seed=17,batch=10):
    N,P=X.shape; blocks=[list(range(i*3,i*3+3)) for i in range(P//3)]
    q=np.clip(X.mean(0),1e-6,.999);w=q/(1-q);k=X.sum(1)
    D0=spread_from_O(observed_O(X,blocks),make_E(k,w,blocks))
    E=make_E(k,w,blocks); ii=np.triu_indices(len(blocks),1); ev=E[ii]
    ka=k[k>=2]  # reads with <2 errors cannot contribute to any cross-block pair
    km=int(ka.max());dp=np.zeros((P+1,km+1));dp[:,0]=1.0
    for j in range(1,P+1):dp[j,1:]=dp[j-1,1:]+w[j-1]*dp[j-1,:-1]
    rng=np.random.default_rng(seed);vals=np.empty(B);pos=0;st=time.time()
    while pos<B:
      m=min(batch,B-pos);Y=sample_batch(ka,w,dp,rng,m)
      C=np.stack([Y[:,:,b].sum(2) for b in blocks],axis=2).astype(np.float64)
      O=np.einsum('bni,bnj->bij',C,C,optimize=True)
      ov=O[:,ii[0],ii[1]]
      vals[pos:pos+m]=np.std(np.log((ov+.5)/(ev[None,:]+.5)),axis=1)
      pos+=m
    return dict(N=N,B=B,k_ge2=int(len(ka)),D=float(D0),null_mean=float(vals.mean()),null_sd=float(vals.std()),p975=float(np.quantile(vals,.975)),ratio=float(D0/vals.mean()),ge=int((vals>=D0).sum()),elapsed=time.time()-st,rate=float(X.mean()))

def make_X(N,rate,kind,seed):
    rng=np.random.default_rng(seed)
    if kind=='ind':return rng.random((N,45))<rate
    if kind=='trip':
      tau=.137;pi=(.8,.18,.02);wt=np.array([.2,.3,.5]);bad=rng.random((N,15))<tau
      m=rng.choice([1,2,3],size=(N,15),p=pi);sc=np.log(wt)[None,None,:]+rng.gumbel(size=(N,15,3));rank=np.argsort(np.argsort(-sc,axis=2),axis=2)
      return ((rank<m[:,:,None])&bad[:,:,None]).reshape(N,45)
    if kind=='parity':
      H=rng.random((N,15))<.5;H[:,-1]=H[:,:14].sum(1)%2==1
      return rng.random((N,45))<np.repeat(np.where(H,.15,.005),3,axis=1)
    raise ValueError(kind)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,default=50000);p.add_argument('--B',type=int,default=1000);p.add_argument('--batch',type=int,default=10);a=p.parse_args()
 for ix,(kind,rate) in enumerate([('ind',.005),('ind',.02)]):
  X=make_X(a.N,rate,kind,300+ix);print(kind,rate,run(X,a.B,700+ix,a.batch),flush=True)
