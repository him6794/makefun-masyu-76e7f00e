#!/usr/bin/env python3
import os,sys
sys.setrecursionlimit(10000)
M=(0,5,10,3,6,9,12); FULL=127
BY=[sum(1<<i for i,m in enumerate(M) if m>>d&1) for d in range(4)]
NB=[FULL^x for x in BY]
TE=[sum(1<<i for i,m in enumerate(M) if m in(3,6,9,12) and m>>((d+2)&3)&1) for d in range(4)]; SD=[2,4,2,4]
MO=[-1]*128; SG=[bool(x) and x==x&-x for x in range(128)]
for _i in range(7): MO[1<<_i]=M[_i]
def solve(g):
 H=len(g); W=len(g[0]) if H else 0; N=H*W
 if not H or not W: return None
 pear=[0]*N; nbdir=[]
 for r in range(H):
  for c in range(W):
   i=r*W+c; pear[i]=1 if g[r][c]=='W' else 2 if g[r][c]=='B' else 0
   row=[-1]*4
   for d,(dr,dc) in enumerate(((-1,0),(0,1),(1,0),(0,-1))):
    if 0<=(nr:=r+dr)<H and 0<=(nc:=c+dc)<W: row[d]=nr*W+nc
   nbdir.append(tuple(row))
 nbrd=[tuple((j,BY[d],NB[d],BY[(d+2)&3],NB[(d+2)&3],1<<((d+2)&3),d) for d,j in enumerate(nbdir[i]) if j>=0) for i in range(N)]
 dom0=[]
 for i in range(N):
  r,c=divmod(i,W); dom=6 if pear[i]==1 else 120 if pear[i]==2 else FULL
  for d,(dr,dc) in enumerate(((-1,0),(0,1),(1,0),(0,-1))):
   if not(0<=r+dr<H and 0<=c+dc<W): dom&=NB[d]
  dom0.append(dom)
 def prop(dom):
  while True:
   changed=False
   for i in range(N):
    di=dom[i]
    if not di: return False
    if not SG[di]:
     nd=di
     for j,wm,wom,nwm,nwom,ob,d in nbrd[i]:
      dj=dom[j]
      if SG[dj]: nd&=wm if MO[dj]&ob else wom
      elif not dj&nwm: nd&=wom
      elif not dj&nwom: nd&=wm
      if not nd: return False
     if nd!=di: dom[i]=nd; di=nd; changed=True
    p=pear[i]
    if p==2:
     for d,j in enumerate(nbdir[i]):
      if j>=0 and not di&NB[d]:
       ndj=dom[j]&SD[d]
       if ndj!=dom[j]:
        if not ndj: return False
        dom[j]=ndj; changed=True
    elif p==1 and SG[di]:
     dirs=[d for d in range(4) if MO[di]>>d&1]
     if len(dirs)!=2: return False
     for a,b in ((dirs[0],dirs[1]),(dirs[1],dirs[0])):
      j=nbdir[i][a]
      if j>=0 and not dom[j]&TE[a]:
       oj=nbdir[i][b]; ndj=dom[oj]&TE[b]
       if ndj!=dom[oj]:
        if not ndj: return False
        dom[oj]=ndj; changed=True
   if not changed: return True
 def dfs(dom):
  if not prop(dom): return None
  best=-1; bp=8
  for i,di in enumerate(dom):
   if not SG[di]:
    pc=di.bit_count()
    if pc<bp: best,bp=i,pc
    if bp==2: break
  if best<0:
   masks=[MO[d] for d in dom]; tot=sum(m>0 for m in masks)
   if not tot: return None
   start=next(i for i,m in enumerate(masks) if m>0); seen={start}; prev=-1; cur=start
   while True:
    nxt=-1
    for d in range(4):
     if masks[cur]>>d&1:
      j=nbdir[cur][d]
      if j>=0 and j!=prev: nxt=j; break
    if nxt<0 or nxt==start: return dom if len(seen)==tot else None
    if nxt in seen: return None
    seen.add(nxt); prev,cur=cur,nxt
  d=dom[best]
  while d:
   b=d&-d; t=list(dom); t[best]=b; r=dfs(t)
   if r is not None: return r
   d^=b
  return None
 res=dfs(dom0)
 return [MO[d] for d in res] if res else None
def solve_text(data):
 lines=data.splitlines(); pos=0; out=[]
 while pos<len(lines):
  if not lines[pos].strip(): pos+=1; continue
  T=int(lines[pos]); pos+=1
  for _ in range(T):
   while pos<len(lines) and not lines[pos].strip(): pos+=1
   R,C=map(int,lines[pos].split()); pos+=1
   grid=[(lines[pos+k]+'.'*C)[:C] if pos+k<len(lines) else '.'*C for k in range(R)]; pos+=R
   sol=solve(grid)
   if sol is None: out.extend(['.'*(C-1)]*R); out.extend(['.'*C]*(R-1))
   else:
    out.extend(''.join('-' if sol[r*C+c]&2 else '.' for c in range(C-1)) for r in range(R))
    out.extend(''.join('|' if sol[r*C+c]&4 else '.' for c in range(C)) for r in range(R-1))
 return '\n'.join(out)+('\n' if out else '')
def main():
 in_dir=os.environ.get('MAKEFUN_INPUT_DIR'); out_dir=os.environ.get('MAKEFUN_OUTPUT_DIR')
 names=[]
 if in_dir and out_dir:
  try: names=sorted(n for n in os.listdir(in_dir) if n.endswith('.in'))
  except OSError: pass
 if names:
  os.makedirs(out_dir,exist_ok=True)
  for name in names:
   with open(os.path.join(in_dir,name),'rb') as f: data=f.read().decode()
   with open(os.path.join(out_dir,name[:-3]+'.out'),'w') as f: f.write(solve_text(data))
  return
 sys.stdout.write(solve_text(sys.stdin.read()))
if __name__=='__main__': main()
