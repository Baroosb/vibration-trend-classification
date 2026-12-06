import json,math,os
from bisect import bisect_left as bl_
SNAP_GAP=9.0;SNAP_FRAC=0.35
def med(a):
 a=sorted(a);n=len(a);return a[n//2] if n%2 else 0.5*(a[n//2-1]+a[n//2])
def classify(ts,vs):
 n=len(ts);y=[math.log(v) for v in vs]
 o=sorted(range(n),key=lambda i:y[i]);sy=[y[i] for i in o];fl=set();gap=0.0;gp=-1
 for i in range(1,n):
  if sy[i]-sy[i-1]>gap:gap,gp=sy[i]-sy[i-1],i
 if gp>0 and gap>=0.4:
  be,ab=sy[:gp],sy[gp:];bm,am=med(be),med(ab)
  if am-bm>=0.75:
   btm=[ts[o[i]] for i in range(gp)];atm=[ts[o[i]] for i in range(gp,n)]
   it=sum(1 for t in btm if atm[0]<=t<=atm[-1])/max(1,len(btm))
   sg=(it<0.2 and len(be)>=15 and len(ab)>=7 and btm[-1]-btm[0]>=0 and max(btm)-min(btm)>=14 and max(atm)-min(atm)>=14 and bm>math.log(0.2))
   if not sg:fl=set(o[i] for i in range(gp) if sy[i]<=bm+0.75)
 act=[(ts[i],y[i]) for i in range(n) if i not in fl]
 if len(act)<15:return 'insufficient_data',None
 ta=[p[0] for p in act];ya=[p[1] for p in act]
 if ta[-1]-ta[0]<14:return 'insufficient_data',None
 span=ta[-1]-ta[0];w=min(3.0,max(0.25,span/240.0));nb=int(span/w)+1;bs=[[] for _ in range(nb)]
 for t,v in act:bs[min(nb-1,int((t-ta[0])/w))].append(v)
 bt,bv=[],[]
 for i,b in enumerate(bs):
  if b:bt.append(ta[0]+(i+0.5)*w);bv.append(med(b))
 m=len(bv);hf=min(21.0,max(4.0,span/24.0));sm=[]
 for i in range(m):
  lo=bl_(bt,bt[i]-hf);hi=bl_(bt,bt[i]+hf);sm.append(med(bv[lo:max(hi,i+1)]))
 ev=[]
 for i in range(m):
  lo=bl_(bt,bt[i]-5.0);hi=bl_(bt,bt[i]+5.0);sg2=sorted(bv[lo:max(hi,i+1)]);ev.append(sg2[int(0.75*(len(sg2)-1))])
 def se():
  if m<5:return None
  pk=max(range(m),key=lambda i:ev[i]);pe=ev[pk]
  if pe-L0<max(0.35,2.5*delta):return None
  ee=med([ev[i] for i in range(m) if bt[i]>=ta[0]+0.8*span])
  if ee-L0>0.45*(pe-L0):return None
  if pe-ee<0.30:return None
  rec=[ev[i] for i in range(m) if bt[pk]<bt[i]<=bt[pk]+15.0]
  if not rec or min(rec)>L0+0.55*(pe-L0):return None
  j=pk
  while j>0 and ev[j-1]>L0+0.35*(pe-L0):j-=1
  og=bl_(ta,bt[j]-0.5*w)
  if og>=len(ta):return None
  pr,po=act[:og],act[og:]
  if len(pr)<6 or pr[-1][0]-pr[0][0]<10:return None
  if len(po)<7 or po[-1][0]-po[0][0]<14:return None
  if og>0 and ta[og]-ta[og-1]<=6.0 and ya[og]>=L0+0.5*delta:return 0.5*(ta[og-1]+ta[og])
  return ta[og]
 res=[]
 for t,v in act:
  j=bl_(bt,t)
  if j==0:base=sm[0]
  elif j>=m:base=sm[-1]
  else:base=sm[j] if bt[j]-t<t-bt[j-1] else sm[j-1]
  res.append(v-base)
 rm=med(res);mad=med([abs(r-rm) for r in res]);delta=max(0.13,2.2*1.4826*mad)
 hd=[bv[i] for i in range(m) if bt[i]<=ta[0]+max(14.0,0.3*span)];L0=med(hd) if hd else bv[0];eff=delta
 sl=[0.0]*m
 for i in range(m):
  j0=bl_(bt,bt[i]-8.0)
  if bt[i]>bt[j0]:sl[i]=(sm[i]-sm[j0])/(bt[i]-bt[j0])
 def of(ci):
  fs=[sl[k] for k in range(m) if bt[ci]<=bt[k]<=bt[ci]+10.0];sr=med(fs) if fs else 0.0;st=max(0.35*sr,0.0035);j=ci
  while j>0 and sm[j-1]>L0+0.35*eff and sl[j-1]>=st:j-=1
  og=bl_(ta,bt[j]-0.5*w);return og,min(og,len(ta)-1)
 ch=None;co=None
 for ci in range(m):
  if sm[ci]<L0+eff:continue
  fw=[sm[k] for k in range(m) if bt[ci]<=bt[k]<=bt[ci]+10.0]
  if not fw or med(fw)<L0+0.85*eff:continue
  og,oi=of(ci)
  if og>=6 and ta[og-1]-ta[0]>=10:ch,co=og,oi;break
  if len(ta)-og<=7 and og<len(ta):ch,co=og,oi;break
 if ch is None:
  sp=se()
  if sp is not None:return 'spike_recovery',sp
  tc=L0+max(0.3,2.0*delta);k=len(act)
  while k>0 and ya[k-1]>=tc:k-=1
  cnt=len(act)-k
  if 2<=cnt<=5 and k>0 and ya[k-1]<L0+0.5*(tc-L0):
   mid=0.5*(ta[k-1]+ta[k]);eh=any(bv[i]>=tc-0.1 for i in range(m) if bt[i]<ta[k]-1);dc=ya[-1]<ya[k]-0.3 and ya[-1]<L0+0.5*(tc-L0)
   if ta[-1]-mid<7 and not eh and not dc:return 'insufficient_data',None
  return 'no_change',None
 oi=ch
 if co>0 and ta[co]-ta[co-1]<=SNAP_GAP and ya[co]>=L0+SNAP_FRAC*eff:onset=0.5*(ta[co-1]+ta[co])
 else:onset=ta[co]
 pre,post=act[:oi],act[oi:];el=0;k=oi
 while k<len(act):
  if ya[k]>=L0+0.7*delta:
   j=k
   while j<len(act) and ya[j]>=L0+0.7*delta:j+=1
   if j-k>=2:el+=j-k
   k=j
  else:k+=1
 if 2<=el<=5 and pre:
  mid=0.5*(pre[-1][0]+post[0][0])
  if ta[-1]-mid<7:return 'insufficient_data',None
 if len(pre)<6 or (pre and pre[-1][0]-pre[0][0]<10) or len(post)<7 or (post and post[-1][0]-post[0][0]<14):return 'no_change',None
 ps=[sm[i] for i in range(m) if bt[i]>=onset]
 if not ps:ps=[sm[-1]]
 el2=med([sm[i] for i in range(m) if bt[i]>=ta[0]+0.8*span]) if m else sm[-1];pk2=sorted(ps)[int(0.9*(len(ps)-1))];th=max(1,len(ps)//3);ml=med(ps[th:2*th]) if len(ps)>=3 else med(ps);ll=med(ps[-th:])
 if pk2-el2>=0.28 and el2-L0<=0.45*(pk2-L0):return 'spike_recovery',onset
 sp=se()
 if sp is not None:return 'spike_recovery',sp
 if ll-ml>=0.10:return 'sustained_rise',onset
 return 'step_stable',onset
def main():
 idir=os.environ.get('MAKEFUN_INPUT_DIR','/input');odir=os.environ.get('MAKEFUN_OUTPUT_DIR','/output');os.makedirs(odir,exist_ok=True)
 for nm in sorted(os.listdir(idir)):
  if not nm.endswith('.in'):continue
  with open(os.path.join(idir,nm),encoding='utf-8') as f:d=json.load(f)
  lb,on=classify(d['timestamps'],d['values'])
  with open(os.path.join(odir,nm[:-3]+'.out'),'w',encoding='utf-8') as f:f.write(json.dumps({'label':lb,'onset_time':on})+'\n')
if __name__=='__main__':main()
