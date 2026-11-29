import json, math, bisect, os
from statistics import median as M
def F(t, g):
 n=len(t); s=sorted(g)
 G=sorted(((s[i+1]-s[i], s[i+1], i+1, n-i-1) for i in range(n-1)), reverse=True)
 f=1
 for d, c, nb, na in G:
  if d<=.15: break
  if (na<5 and not (na>=3 and d>.7)) or nb<2: continue
  lo=[i for i in range(n) if g[i]<c]; hi=[i for i in range(n) if g[i]>=c]
  lb=[0 if g[i]<c else 1 for i in range(n)]
  tr=sum(1 for a, b in zip(lb, lb[1:]) if a!=b)
  lm=M([g[i] for i in lo]); hm=M([g[i] for i in hi])
  hs=t[hi[-1]]-t[hi[0]]; he=hi[-1]==n-1
  ok=d>.45 and (tr>=4 or (hs<14 and he) or lm<hm-.7)
  if not ok and f and d>.15 and tr>=4 and lm<hm-.5:
   lt=sorted(t[i] for i in lo); ni=0
   for i in hi:
    k=bisect.bisect_left(lt, t[i]-2)
    if k<len(lt) and lt[k]<=t[i]+2: ni+=1
   ok=ni>=.5*len(hi)
  f=0
  if ok: return hi
 return list(range(n))
def S(bt, sm):
 m=len(sm)
 if m<6: return [(0, m)]
 d=[abs(sm[i+1]-sm[i]) for i in range(m-1)]
 sg=max(1.4826*M(d)/1.4142, .015); pen=3*sg*sg*math.log(m)
 ps=[0.]; p2=[0.]
 for y in sm: ps.append(ps[-1]+y); p2.append(p2[-1]+y*y)
 def e(a, b):
  n=b-a; s=ps[b]-ps[a]; return p2[b]-p2[a]-s*s/n
 out=[]
 def r(a, b):
  if b-a<6: out.append((a, b)); return
  base=e(a, b); bk, bg=-1, 0.
  for k in range(a+3, b-2):
   gn=base-e(a, k)-e(k, b)
   if gn>bg: bg, bk=gn, k
  if bk>0 and bg>pen: r(a, bk); r(bk, b)
  else: out.append((a, b))
 r(0, m); out.sort(); return out
def I(bt, sm, bv, raw):
 sg=[]
 for a, b in raw: sg.append([a, b, M(bv[a:b]), bt[a], bt[b-1]])
 mg=[sg[0]]
 for s in sg[1:]:
  if abs(s[2]-mg[-1][2])<.05:
   p=mg[-1]; p[1]=s[1]; p[3]=min(p[3], s[3]); p[4]=max(p[4], s[4]); p[2]=M(bv[p[0]:p[1]])
  else: mg.append(s)
 return mg
def A(xs, ys, c):
 lo=[y for x, y in zip(xs, ys) if x<c]; hi=[y for x, y in zip(xs, ys) if x>=c]
 if len(lo)<2 or len(hi)<2: return None
 m1, m2=M(lo), M(hi)
 return sum(abs(y-m1) for y in lo)+sum(abs(y-m2) for y in hi)
def B(xs, ys, c):
 lo=[y for x, y in zip(xs, ys) if x<c]; po=[(x, y) for x, y in zip(xs, ys) if x>=c]
 if len(lo)<2 or len(po)<3: return None
 m1=M(lo); n=len(po)
 mx=sum(x for x, _ in po)/n; my=sum(y for _, y in po)/n
 dn=sum((x-mx)**2 for x, _ in po)
 sl=sum((x-mx)*(y-my) for x, y in po)/dn if dn else 0.
 if sl<0: return None
 ic=my-sl*mx
 return sum(abs(y-m1) for y in lo)+sum(abs(y-(sl*x+ic)) for x, y in po)
def C(t, v):
 n=len(t); g=[math.log10(x) for x in v]; a=F(t, g); k=[]
 for ii, i in enumerate(a):
  pr=[g[j] for j in a[max(0, ii-10):ii]]; ps=[g[j] for j in a[ii+1:ii+11]]
  if pr and ps and g[i]<M(pr)-.45 and g[i]<M(ps)-.45: continue
  k.append(i)
 if len(k)>=15: a=k
 T=[t[i] for i in a]; V=[g[i] for i in a]; m=len(T)
 if m<15 or T[-1]-T[0]<14: return "insufficient_data", None
 gl=[0]*m
 for i in range(1, m-1):
  nb=M([V[i-1], V[i+1]])
  if abs(V[i]-nb)>.35 and abs(V[i-1]-V[i+1])<.12: gl[i]=1
 bn={}
 for tt, vv in zip(T, V): bn.setdefault(int(tt//1), []).append(vv)
 bt=sorted(bn); bv=[M(bn[b]) for b in bt]; mb=len(bt)
 sm=[]; j0=j1=0
 for i, b in enumerate(bt):
  while bt[j0]<b-2: j0+=1
  while j1<mb and bt[j1]<=b+2: j1+=1
  sm.append(M(bv[j0:j1]))
 E=M(bv[-7:]) if mb>=7 else M(bv)
 sg=I(bt, sm, bv, S(bt, sm))
 th=bt[0]+(bt[-1]-bt[0])/3
 cd=[s for s in sg if s[3]<=th]
 b0=max(cd, key=lambda s: s[1]-s[0])[2] if cd else sg[0][2]
 def O(day):
  j=0
  while j<m and T[j]<day: j+=1
  if j==0: return T[0]
  if j>=m: return T[-1]
  return (T[j-1]+T[j])/2
 def R():
  th=b0+.079; j=m-1; cnt=0; fi=None
  while j>=0 and V[j]>th:
   if not gl[j]: cnt+=1; fi=j
   j-=1
  if fi is None or cnt<2 or cnt>5: return False
  pv=T[j] if j>=0 else T[0]
  return (T[-1]-(pv+T[fi])/2)<7
 if E-b0<.13:
  th=b0+.1; ev=[bv[j]>th for j in range(mb)]; rn=[]; j=0
  while j<mb:
   if ev[j]:
    k=j
    while k+1<mb and (ev[k+1] or (k+2<mb and ev[k+2])):
     k+=1
     if not ev[k] and k+1<mb and ev[k+1]: k+=1
    rn.append((j, k)); j=k+1
   else: j+=1
  for a, b in rn:
   rd=[i for i in range(m) if bt[a]<=T[i]<=bt[b]+1]
   sp=(T[rd[-1]]-T[rd[0]]) if rd else 0.
   pk=M(bv[a:b+1])
   pr=[bv[j] for j in range(max(0, a-7), a)]; pb=[bv[j] for j in range(b+1, min(mb, b+8))]
   op=(not pr) or M(pr)<b0+.13; oq=bool(pb) and M(pb)<b0+.13
   nb=sum(1 for j in range(a, b+1) if bv[j]>th)
   if len(rd)>=4 and nb>=2 and sp>=2 and pk-b0>.15 and op and oq:
    po=[k for k in range(m) if T[k]>=bt[a]]
    if len(po)>=7 and T[-1]-T[po[0]]>=14: return "spike_recovery", O(bt[a])
 if len(sg)>=3 and E-b0<.13:
  for i in range(1, len(sg)-1):
   lv=sg[i][2]; nb=max(sg[i-1][2], sg[i+1][2]); du=sg[i][4]-sg[i][3]+1
   if lv-nb>.15 and du>=2:
    po=[k for k in range(m) if T[k]>=sg[i][3]]
    if len(po)>=7 and T[-1]-T[po[0]]>=14: return "spike_recovery", O(sg[i][3])
 if E-b0>.06:
  t2=None
  for j, b in enumerate(bt):
   fw=sm[j:j+5]
   if fw and M(fw)>b0+.25: t2=b; break
  if t2 is None: t2=bt[-1]
  pl=None
  for s in sg:
   if s[4]-s[3]+1>=10 and s[2]<min(b0+.1, E-.06): pl=s
  lw=pl[3] if pl is not None else bt[0]; hw=min(bt[-1], t2+21)
  xs=[b for b in bt if lw<=b<=hw]; ys=[bv[j] for j, b in enumerate(bt) if lw<=b<=hw]
  bs=(None, None); br=(None, None)
  for c in xs:
   cs=A(xs, ys, c)
   if cs is not None and (bs[1] is None or cs<bs[1]): bs=(c, cs)
   cr=B(xs, ys, c)
   if cr is not None and (br[1] is None or cr<br[1]): br=(c, cr)
  if bs[0] is None and br[0] is None: return "no_change", None
  cs=bs[0] if bs[0] is not None else br[0]; ce=br[0] if br[0] is not None else cs
  pr=[y for x, y in zip(xs, ys) if x<cs]; pl2=[y for x, y in zip(xs, ys) if x>=cs]
  if not pr or not pl2 or M(pl2)-M(pr)<.06:
   if R(): return "insufficient_data", None
   return "no_change", None
  pp=[(b, bv[j]) for j, b in enumerate(bt) if b>=ce+3]; gr=0.
  if len(pp)>=5:
   nn=len(pp); mx=sum(x for x, _ in pp)/nn; my=sum(y for _, y in pp)/nn
   dn=sum((x-mx)**2 for x, _ in pp)
   sl=sum((x-mx)*(y-my) for x, y in pp)/dn if dn else 0.
   gr=sl*(pp[-1][0]-pp[0][0])
  if gr>.1: c, lab=ce, "sustained_rise"
  else: c, lab=cs, "step_stable"
  pk=sorted(sm)[int(.9*(len(sm)-1))]
  if M(bv[-7:])-b0<.13 and pk-b0>.18: lab="spike_recovery"
  po=[k for k in range(m) if T[k]>=c]
  if len(po)>=7 and T[-1]-T[po[0]]>=14: return lab, O(c)
  if len(po)>=2 and R(): return "insufficient_data", None
  if len(po)>=6: return lab, O(c)
  return "no_change", None
 if R(): return "insufficient_data", None
 return "no_change", None
def main():
 inp=os.environ.get("MAKEFUN_INPUT_DIR", "/input"); out=os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
 os.makedirs(out, exist_ok=True)
 for name in sorted(os.listdir(inp)):
  if not name.endswith(".in"): continue
  with open(os.path.join(inp, name), "r", encoding="utf-8") as fh: d=json.loads(fh.read())
  lab, on=C(d["timestamps"], d["values"])
  with open(os.path.join(out, name[:-3]+".out"), "w", encoding="utf-8") as fh:
   fh.write(json.dumps({"label": lab, "onset_time": on})+"\n")
if __name__=="__main__": main()
