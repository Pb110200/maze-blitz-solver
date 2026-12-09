# 64-Maze Blitz solver. Main engine: bidirectional BFS on bipartite
# half-size bitboards (checkerboard colour classes as separate boards).
# Phase 1 expands both ends alternately manhattan-1 levels; phase 2
# expands S against E's visited ball (first contact is exact).
# Fallbacks (full-board bitset with crop, cell BFS, run-Dijkstra for
# serpentine mazes) live in a string compiled only on first use.
import os
_TAB=bytes.maketrans(b'#\n.SE',b'00111')
_masks={}
_loaded=False
def _load():
 global _loaded
 if not _loaded:exec(_T2,globals());_loaded=True
def solve(data):
 out=[];ap=out.append;nl=data.find(b'\n');t=int(data[:nl]);pos=nl+1
 for _ in range(t):
  nl=data.find(b'\n',pos);sp=data.find(b' ',pos,nl)
  r=int(data[pos:sp]);c=int(data[sp+1:nl]);pos=nl+1
  end=pos+r*(c+1);ap(str(solve_one(data[pos:end],r,c)));pos=end
 return '\n'.join(out)+'\n'
def solve_one(b,r,c):
 cells=r*c;w=c+1
 sy,sx=divmod(b.find(b'S'),w);ey,ex=divmod(b.find(b'E'),w)
 man=abs(sx-ex)+abs(sy-ey);op=0
 if cells>1000 and r>=8 and c>=8 and _serp(b,r,c):
  _load();a=run_engine(b,r,c)
  if a is not None:return a
 if cells>=2500:
  y=r//4;z=3*r//4
  op=(b.count(46,y*w,y*w+c)+b.count(46,(y+1)*w,(y+1)*w+c)+b.count(46,z*w,z*w+c)+b.count(46,(z+1)*w,(z+1)*w+c))*100//(4*c)+2
  if 45<op<60 and r>=8 and c>=8:
   _load();a=serp_try(b,r,c)
   if a is not None:return a
  if op<50 and cells>4000:
   _load();return cell_bfs(b,r,c)
 if cells>=6000 and man>=80 and op<=80 or cells<2000 and not _loaded:
  a=_bip(b,r,c,man,sy,sx,ey,ex)
  if a is None:_load();return cell_bfs(b,r,c)
  return a
 _load();return full_solve(b,r,c,man,op,sy,sx,ey,ex)
def _serp(b,r,c):
 w=c+1
 for y in(r//2,r//4,3*r//4):
  a=b.count(35,y*w,y*w+c);d=b.count(35,(y+1)*w,(y+1)*w+c)
  if not((a*20<c and d*100>c*93)or(d*20<c and a*100>c*93)):return False
 return True
def _raw(f,p,W,EV):
 fe=f&EV;fo=f^fe
 return f|((fe<<1)|(fo>>1)if p==0 else(fe>>1)|(fo<<1))|(f<<W)|(f>>W)
def _bip(b,r,c,man,sy,sx,ey,ex):
 pad=1+(c&1);tb=b.replace(b'\n',b'#'*pad+b'\n').translate(_TAB);cc=c+pad
 W=(cc+1)//2;N=r*W
 P=int(tb[::2],2);Q=int(tb[1::2],2)
 EV=_masks.get((r,W))
 if EV is None:
  EV=(1<<W)-1;s=2*W
  while s<N:EV|=EV<<s;s*=2
  if r%2==0:EV<<=W
  _masks[(r,W)]=EV
 oA=(P&EV)|(Q&~EV);oB=(Q&EV)|(P&~EV)
 op=(oA.bit_count()+oB.bit_count())*100//(r*c)
 if op<52 and r*c>4000:return None
 ps=(sx+sy)&1;pe=(ex+ey)&1
 fs=1<<(N-1-(sy*W+sx//2));fe_=1<<(N-1-(ey*W+ex//2))
 avs=[oA,oB];ave=[oA,oB];avs[ps]^=fs;ave[pe]^=fe_
 da=db=i=0;n=man-1;cells=r*c
 while i<n:
  nf=_raw(fs,ps,W,EV)&avs[1-ps]
  if not nf:return -1
  avs[1-ps]^=nf;fs=nf;ps=1-ps;da+=1;i+=1
  if i==11 and op<70 and cells>8000 and man<50 and fs.bit_count()+fe_.bit_count()<8:return None
  if i==21 and op<70 and cells>5000 and man<70 and fs.bit_count()+fe_.bit_count()<8:return None
  if i>=n:break
  nf=_raw(fe_,pe,W,EV)&ave[1-pe]
  if not nf:return -1
  ave[1-pe]^=nf;fe_=nf;pe=1-pe;db+=1;i+=1
 if op<70 and cells>6000 and man<50 and fs.bit_count()+fe_.bit_count()<16:return None
 vis=(oA^ave[0],oB^ave[1]);f=fs;p=ps;tot=da+db+1
 while f:
  raw=_raw(f,p,W,EV)
  if raw&vis[1-p]:return tot
  tot+=1;nf=raw&avs[1-p];avs[1-p]^=nf;f=nf;p=1-p
 return -1
_T2='''
from _heapq import heappush,heappop
_T0=bytes.maketrans(b'.#\\nSE',b'\\x00\\x01\\x01\\x02\\x04')
_TR=bytes.maketrans(b'#\\nSE',b'  ..')
def serp_try(b,r,c):
 w=c+1;ok=True
 for y in(r//2,r//4,3*r//4):
  a=b.count(35,y*w,y*w+c);d=b.count(35,(y+1)*w,(y+1)*w+c)
  if not((a*20<c and d*100>c*93)or(d*20<c and a*100>c*93)):ok=False;break
 if ok:
  a=run_engine(b,r,c)
  if a is not None:return a
 for x in(c//2,c//4,3*c//4):
  a=b[x::w].count(35);d=b[x+1::w].count(35)
  if not((a*20<r and d*100>r*93)or(d*20<r and a*100>r*93)):return None
 return run_engine(b'\\n'.join([b[x::w]for x in range(c)])+b'\\n',c,r)
def full_solve(b,r,c,man,op,sy,sx,ey,ex):
 cells=r*c;w=c+1
 ps=sy*w+sx;pe=ey*w+ex
 if _iso(b,ps,sy,sx,r,c,w)or _iso(b,pe,ey,ex,r,c,w):return -1
 if cells>=4000 and op>=75:
  y0=max(0,min(sy,ey)-2);y1=min(r,max(sy,ey)+3)
  x0=max(0,min(sx,ex)-2);x1=min(c,max(sx,ex)+3)
  if (y1-y0)*(x1-x0)*5<cells*3:
   sub=b[y0*w:y1*w]if x0==0 and x1==c else b'\\n'.join([b[y*w+x0:y*w+x1]for y in range(y0,y1)])+b'\\n'
   a=_full(sub,y1-y0,x1-x0,man)
   if a is not None and 0<=a<=man+6:return a
 a=_full(b,r,c,man,sy,sx,ey,ex)
 return cell_bfs(b,r,c)if a is None else a
def _iso(b,p,y,x,r,c,w):
 return(x==0 or b[p-1]==35)and(x==c-1 or b[p+1]==35)and(y==0 or b[p-w]==35)and(y==r-1 or b[p+w]==35)
def _full(b,r,c,man,sy=-1,sx=0,ey=0,ex=0):
 w=c+1;om=int(b.translate(_TAB),2);cells=r*c;op=om.bit_count()*100//cells
 if op<52 and cells>4000:return None
 if sy<0:
  sy,sx=divmod(b.find(b'S'),w);ey,ex=divmod(b.find(b'E'),w)
 fs=1<<((r-1-sy)*w+c-sx);fe_=1<<((r-1-ey)*w+c-ex)
 avs=om^fs;ave=om^fe_;da=db=i=0;n=man-1
 while i<n:
  fs=((fs<<1)|(fs>>1)|(fs<<w)|(fs>>w))&avs;avs^=fs
  if not fs:return -1
  da+=1;i+=1
  if i==11 and op<70 and cells>8000 and man<50 and fs.bit_count()+fe_.bit_count()<10:return None
  if i==21 and op<70 and cells>5000 and man<70 and fs.bit_count()+fe_.bit_count()<10:return None
  if i>=n:break
  fe_=((fe_<<1)|(fe_>>1)|(fe_<<w)|(fe_>>w))&ave;ave^=fe_
  if not fe_:return -1
  db+=1;i+=1
 if op<70 and cells>6000 and man<50 and fs.bit_count()+fe_.bit_count()<20:return None
 vis=om^ave;tot=da+db+1;f=fs
 while f:
  raw=(f<<1)|(f>>1)|(f<<w)|(f>>w)
  if raw&vis:return tot
  tot+=1;f=raw&avs;avs^=f
 return -1
def cell_bfs(b,r,c):
 w=c+1;bd=b'\\x01'*w
 g=bytearray(bd+b.translate(_T0)+bd)
 qa=[g.find(2),-1];qb=[g.find(4),-1]
 ia=iter(qa);ib=iter(qb);da=db=0;sa=sb=1;ma,mb=2,4
 while True:
  if sa>sb:
   qa,qb=qb,qa;ia,ib=ib,ia;da,db=db,da;sa,sb=sb,sa;ma,mb=mb,ma
  da+=1;before=len(qa);ap=qa.append
  for p in ia:
   if p<0:break
   q=p-1;v=g[q]
   if not v:g[q]=ma;ap(q)
   elif v==mb:return da+db
   q=p+1;v=g[q]
   if not v:g[q]=ma;ap(q)
   elif v==mb:return da+db
   q=p-w;v=g[q]
   if not v:g[q]=ma;ap(q)
   elif v==mb:return da+db
   q=p+w;v=g[q]
   if not v:g[q]=ma;ap(q)
   elif v==mb:return da+db
  sa=len(qa)-before
  if not sa:return -1
  ap(-1)
def run_engine(b,r,c):
 w=c+1;tb=b.translate(_TR);adj=[];prev=[];cur=[];cy=-1;py=-2;pos=0
 ps=b.find(b'S');pe=b.find(b'E');sid=eid=-1;sx=ex=0
 for seg in tb.split():
  a=tb.find(seg,pos);ln=len(seg);e=a+ln;pos=e;y,x0=divmod(a,w);x1=x0+ln
  if y!=cy:
   if cur and prev and py==cy-1:_link(adj,prev,cur)
   prev,py,cur,cy=cur,cy,[],y
  rid=len(adj)
  if rid>900:return None
  adj.append([]);cur.append((x0,x1,rid))
  if a<=ps<e:sid,sx=rid,ps-a+x0
  if a<=pe<e:eid,ex=rid,pe-a+x0
 if cur and prev and py==cy-1:_link(adj,prev,cur)
 ent=[[]for _ in adj];ent[sid].append((sx,0));heap=[(0,sid,sx)];ans=1<<30
 while heap:
  d,rid,x=heappop(heap)
  if d>=ans:break
  for x2,d2 in ent[rid]:
   if d2+abs(x2-x)<d:break
  else:
   if rid==eid:
    cand=d+abs(ex-x)
    if cand<ans:ans=cand
    continue
   for a,bb,nid in adj[rid]:
    y=x if a<=x<=bb else(a if x<a else bb);nd=d+abs(y-x)+1
    if nd>=ans:continue
    for x2,d2 in ent[nid]:
     if d2+abs(x2-y)<=nd:break
    else:ent[nid].append((y,nd));heappush(heap,(nd,nid,y))
 return ans if ans<(1<<30)else -1
def _link(adj,prev,cur):
 i=j=0;la=len(prev);lb=len(cur)
 while i<la and j<lb:
  ax0,ax1,aid=prev[i];bx0,bx1,bid=cur[j]
  lo=ax0 if ax0>bx0 else bx0;hi=ax1 if ax1<bx1 else bx1
  if lo<hi:adj[aid].append((lo,hi-1,bid));adj[bid].append((lo,hi-1,aid))
  if ax1<bx1:i+=1
  else:j+=1
'''
if __name__=='__main__':
 d=os.environ.get('MAKEFUN_INPUT_DIR','/input');o=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
 name=os.listdir(d)[0]
 with open(os.path.join(d,name),'rb')as f:data=f.read()
 os.makedirs(o,exist_ok=True)
 with open(os.path.join(o,name[:-3]+'.out'),'w')as f:f.write(solve(data))
