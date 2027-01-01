import sys,json,itertools,math
from functools import lru_cache

def shape(N,e):
    b=1<<e
    K=(N+b**3-1)//b**3
    h=3
    while math.comb(h,3)<K:h+=1
    T=[(i,j,k) for k in range(h) for j in range(k) for i in range(j)][:K]
    T[-1],T[0]=T[0],T[-1]
    assert {j for triple in T[:-1] for j in triple}==set(range(h))
    return h,b,K,T

def gate(t,a,b,M):
    return (((~a&~b) if t&1 else 0)|((~a&b) if t&2 else 0)|
            ((a&~b) if t&4 else 0)|((a&b) if t&8 else 0))&M

def columns(K):
    return [sum(((i>>j)&1)<<i for i in range(K)) for j in range((K-1).bit_length())]

def truth(inputs,G,M):
    V=list(inputs)
    for t,a,b in G:V.append(gate(t,V[a],V[b],M))
    return V

def rank_target(T,h):
    return [sum((j in tri)<<r for r,tri in enumerate(T)) for j in range(h)]

def verify_rank(T,h,G,O):
    K=len(T)
    V=truth(columns(K),G,(1<<K)-1)
    assert [V[o] for o in O]==rank_target(T,h)
    live=set(O)
    d=(K-1).bit_length()
    for i in reversed(range(len(G))):
        assert i+d in live
        live.update(G[i][1:])
    return len(G)

def mod(a,p):
    while a.bit_length()>=p.bit_length():a^=p<<(a.bit_length()-p.bit_length())
    return a

@lru_cache(None)
def field(e):
    for p in range((1<<e)+1,2<<e,2):
        if all(mod(p,d) for d in range(3,1<<(1+e//2),2)):return p
    raise AssertionError

def letter_masks(h,e):
    # F(0), nucleus, F(infinity), F(1), F(X), ...
    assert h<=e+3
    p=field(e)
    yield from ([1<<(j*e+i) for i in range(e)] for j in range(3))
    for s in range(h-3):
        rows=[1<<i for i in range(e)]
        for k in (1,2):
            for t in range(e):
                word=mod(1<<(s*k+t),p)
                for i in range(e):
                    if word>>i&1:rows[i]|=1<<(k*e+t)
        yield rows

def letters(h,e):
    seen={}
    G=[];out=[]
    for rows in letter_masks(h,e):
        W=[]
        for row in rows:
            a=row&-row
            u=a.bit_length()-1
            key=a
            while row!=key:
                v=row^key
                low=v&-v
                key|=low
                if key not in seen:
                    seen[key]=3*e+len(G)
                    G.append((6,u,low.bit_length()-1))
                u=seen[key]
            W.append(u)
        out.append(W)
    return G,out

def dec(e):
    if e==1:return 0
    return (1<<e)+dec(e//2)+dec(e-e//2)

def overhead(e):
    a=e//2
    return dec(a)+dec(e-a)+(1<<a)

def pairs(tri):
    a,b,c=tri
    def color(u):return (u//2)%2 if u<4 else u%2
    if color(a)==color(b):return a,b,c
    if color(a)==color(c):return a,c,b
    return b,c,a

def npairs(N,T,b):
    P={pairs(t)[:2] for t in T[:-1]}
    assert (0,1) in P
    return len(P)*b*b

def rank_scan(T,h,G,O):
    K=len(T);M=(1<<K)-1
    d=(K-1).bit_length()
    verify_rank(T,h,G,O)
    V=truth(columns(K),G,M)
    fan=[[] for _ in V]
    for i,(_,a,b) in enumerate(G,d):
        assert 0<=a<i and 0<=b<i
        fan[a].append(i);fan[b].append(i)
    for i in range(d,len(V)):
        reach={i};q=[i]
        for u in q:
            for v in fan[u]:
                if v not in reach:reach.add(v);q.append(v)
        W=V.copy();W[i]^=M
        for u in sorted(q[1:]):
            t,a,b=G[u-d];W[u]=gate(t,W[a],W[b],M)
        obs=0
        for o in O:obs|=V[o]^W[o]
        assert 0<(obs&V[i])<obs
        for j,x in enumerate(V):
            if j not in reach:
                assert 0<((x^V[i])&obs)<obs
    return len(G)

def point(k,e,R):
    N=10**k
    h,b,K,T=shape(N,e);m=h*b
    assert e>=2 and K>=4
    U=verify_rank(T,h,*R)
    A=len(letters(h,e)[0])
    P=npairs(N,T,b)
    GA=4*(N+P)-2
    GQ=U+A+h*overhead(e)+2*m-1
    GR=3*m-1
    blocks=(N+32767)//32768
    side=list(map(str,(N,blocks,blocks,N,GA,0,m-1,m)))
    name='conic-'+str(k)+'-'+str(e)
    p=dict(id=name,n0=str(N),s1=side,s2=side,gq=str(GQ),gr=str(GR),kc='p',kp='p')
    scores=dict(W=blocks*32768+GA,S=N,C=2*m-1,L=GQ+GR,P=N)
    return p,{key:str(val) for key,val in scores.items()}

class Net:
    def __init__(self,n):
        self.n=n
        self.g=[]
    def put(self,t,a,b):
        self.g.append((t,a,b));return self.n+len(self.g)-1
    def copy(self,ins,G,O):
        wires=list(ins)
        for t,a,b in G:wires.append(self.put(t,wires[a],wires[b]))
        return [wires[o] for o in O]
    def parity(self,W,neg=False):
        assert len(W)>=2 or not neg
        z=W[0]
        for j,u in enumerate(W[1:]):z=self.put(9 if j==0 and neg else 6,z,u)
        return z
    def run(self,X,O,M):
        assert len(X)==self.n
        V=truth(X,self.g,M)
        return [V[o] for o in O]

def both(C,a,b):
    u,s=a;v,t=b
    return C.put(1<<(s*2+t),u,v),1

def decode(C,W):
    if len(W)==1:return [(W[0],0),(W[0],1)]
    i=len(W)//2
    lo=decode(C,W[:i]);hi=decode(C,W[i:])
    return [both(C,u,v) for v in hi for u in lo]

def group(C,W,f):
    i=len(W)//2
    lo=[both(C,u,(f,1)) for u in decode(C,W[:i])]
    hi=decode(C,W[i:])
    return [both(C,u,v)[0] for v in hi for u in lo]

def query(N,e,R):
    h,b,K,T=shape(N,e);m=h*b
    w=(N-1).bit_length()
    C=Net(w+m-1)
    F=C.copy(range(3*e,w),*R)
    G,O=letters(h,e)
    A=C.copy(range(3*e),G,list(itertools.chain(*O)))
    E=[]
    for j in range(h):E.extend(group(C,A[j*e:(j+1)*e],F[j]))
    Q=[C.put(6,w+j-1,E[j]) for j in range(1,m)]
    assert len(C.g)==len(R[0])+len(G)+h*overhead(e)+2*m-1
    return C,E,Q

def support(i,e,T):
    b=1<<e;p=field(e)
    x,y,z=((i>>(e*k))%(1<<e) for k in range(3))
    def val(j):
        if j<3:return (x,y,z)[j]
        s=j-3
        return mod(x^(y<<s)^(z<<(2*s)),p)
    return tuple(j*b+val(j) for j in T[i//b**3])

def answer(N,e,side):
    h,b,K,T=shape(N,e);m=h*b
    # First N inputs are literal live data wires obtained from consecutive block reads.
    C=Net(N+m-1)
    Q=list(range(N,N+m-1))
    Y=[C.parity(Q,side==1)]+Q
    sums=[[] for _ in Y];D={}
    for i in range(N):
        u,v,w=support(i,e,T)
        a,c,d=pairs((u//b,v//b,w//b))
        loc={j//b:j for j in (u,v,w)}
        pair=(loc[a],loc[c]);l=loc[d]
        if pair not in D:D[pair]=(C.put(8,Y[pair[0]],Y[pair[1]]),[])
        prod,L=D[pair]
        sums[l].append(C.put(8,i,prod))
        L.append(C.put(8,i,Y[l]))
    assert len(D)==npairs(N,T,b)
    for (u,v),(_,L) in D.items():
        d=C.parity(L)
        sums[u].append(C.put(8,d,Y[v]))
        sums[v].append(C.put(8,d,Y[u]))
    O=[C.parity(L) for L in sums]
    assert len(C.g)==4*(N+len(D))-2
    return C,O

def recon(m):
    C=Net(3*m)
    out=C.parity([C.put(8,j,C.put(6,m+j,2*m+j)) for j in range(m)])
    assert len(C.g)==3*m-1
    return C,[out]

def allbits(w):
    M=(1<<(1<<w))-1
    return M,[M//((1<<(1<<j))+1)<<(1<<j) for j in range(w)]

def tiny():
    # Rank words 00,01,10,11 omit groups 0,2,1,3 respectively.
    return 201,2,([(14,0,1),(13,0,1),(11,0,1),(7,0,1)],[2,3,4,5])

def small_case_test():
    N,e,R=tiny()
    h,b,K,T=shape(N,e);m=h*b
    rank_scan(T,h,*R)
    C,E,Q=query(N,e,R)
    A,U=answer(N,e,0);B,V=answer(N,e,1)
    H,J=recon(m)
    M,Z=allbits(m-1)
    # One column per mask, batch all valid indices.
    w=(N-1).bit_length()
    for i in range(N):
        x=[M if i>>j&1 else 0 for j in range(w)]
        y=C.run(x+Z,E+Q,M)
        S=support(i,e,T)
        expected=[M if j in S else 0 for j in range(m)]
        assert y[:m]==expected and y[m:]==[u^v for u,v in zip(Z,expected[1:])]
        D=[M if (j*j+j*19+3)%13<6 else 0 for j in range(N)]
        a=A.run(D+Z,U,M)
        b2=B.run(D+y[m:],V,M)
        assert H.run(y[:m]+a+b2,J,M)==[D[i]]
    # All basis records x all masks, each server separately.
    for C0,W,side in [(A,U,0),(B,V,1)]:
        P=M if side else 0
        for z in Z:P^=z
        q=[P]+Z
        for i in range(N):
            D=[0]*N;D[i]=M
            a=C0.run(D+Z,W,M)
            want=[0]*m
            u,v,w=support(i,e,T)
            want[u],want[v],want[w]=q[v]&q[w],q[u]&q[w],q[u]&q[v]
            assert a==want
    # Exhaust the reconstruction circuit on the attainable differences
    # by testing each possible target against each basis record.
    for i in range(N):
        E0=[M if j in support(i,e,T) else 0 for j in range(m)]
        r=[x^y for x,y in zip(q,E0)]
        for j in range(N):
            u,v,w=support(j,e,T)
            a=[0]*m;c=[0]*m
            a[u],a[v],a[w]=q[v]&q[w],q[u]&q[w],q[u]&q[v]
            c[u],c[v],c[w]=r[v]&r[w],r[u]&r[w],r[u]&r[v]
            assert H.run(E0+a+c,J,M)==[M if i==j else 0]
    # Recursive decoders and polynomial reduction for nontrivial field points.
    for width in (4,5,8):
        D=Net(width+1);O=group(D,list(range(width)),width)
        M0,X=allbits(width+1)
        assert D.run(X,O,M0)==[1<<((1<<width)+i) for i in range(1<<width)]
        assert len(D.g)==overhead(width)+(1<<width)
    h,e=6,3
    G,O=letters(h,e)
    X=columns(1<<(3*e))
    Y=truth(X,G,(1<<(1<<(3*e)))-1)
    for i in range(1<<(3*e)):
        for j in range(h):
            val=sum(((Y[u]>>i)&1)<<k for k,u in enumerate(O[j]))
            assert val==support(i,e,[(j,j,j)])[0]%(1<<e)
    count=0
    for k,(exp,R) in RANKS.items():
        real_h,_,_,triples=shape(10**k,exp)
        count+=rank_scan(triples,real_h,*R)
        point(k,exp,R)
    return dict(passed=True,indices=N,masks=1<<(m-1),basis_records=N,rank_gates=count)

def native_points():
    out=[]
    for k,(e,R) in RANKS.items():
        p,s=point(k,e,R)
        side=dict(zip('S R B U GA GP Cq Ca'.split(),map(int,p['s1'])))
        out.append(dict(n0=10**k,params=dict(k=k,e=e),servers=[side,side.copy()],
                        GQ=int(p['gq']),GR=int(p['gr']),kc='perfect',kp='perfect'))
    return out

def nominations():return []

def main():
    arg=json.load(sys.stdin)
    assert arg['k'] in RANKS
    if arg['mode']=='small_case_test':
        print(json.dumps(small_case_test()))
    else:
        assert arg['mode']=='size'
        pts=native_points()
        print(json.dumps([dict(point=p,scores=point(k,e,R)[1])
                          for p,(k,(e,R)) in zip(pts,RANKS.items())]))

RANKS={
14:[13,[[[4,0,1],[1,2,3],[8,8,9],[1,4,5],[1,6,7],[8,11,12],[8,10,13],[2,0,1],[8,15,9],[8,16,13],[1,0,1],[4,2,3],[8,18,19],[8,20,13],[14,17,21],[14,14,22],[8,8,19],[8,24,13],[8,0,1],[8,26,19],[8,27,13],[2,2,3],[8,15,29],[8,30,13],[14,28,31],[14,25,32],[14,23,33],[8,26,29],[8,35,13],[8,2,3],[8,8,37],[8,38,13],[8,18,9],[4,4,5],[8,41,12],[8,40,42],[14,39,43],[14,36,44],[8,20,42],[8,24,42],[8,27,42],[14,47,48],[14,46,49],[14,45,50],[14,34,51],[8,30,42],[8,15,37],[8,54,42],[8,26,9],[2,4,5],[8,57,12],[8,56,58],[14,55,59],[14,53,60],[8,20,58],[8,15,19],[8,63,58],[8,8,29],[8,65,58],[14,64,66],[14,62,67],[14,61,68],[8,38,58],[8,4,5],[8,71,12],[8,16,72],[8,18,29],[8,74,72],[14,73,75],[14,70,76],[8,65,72],[8,35,72],[14,78,79],[8,54,72],[8,11,6],[8,16,82],[14,81,83],[14,80,84],[14,77,85],[14,69,86],[14,52,87],[8,27,82],[8,38,82],[8,41,6],[8,20,91],[14,90,92],[14,89,93],[8,24,91],[8,27,91],[8,30,91],[14,96,97],[14,95,98],[14,94,99],[8,54,91],[8,57,6],[8,56,102],[8,65,102],[14,103,104],[14,101,105],[8,71,6],[8,40,107],[8,74,107],[14,108,109],[8,65,107],[8,35,107],[14,111,112],[14,110,113],[14,106,114],[14,100,115],[8,54,107],[8,11,7],[8,16,118],[8,27,118],[14,119,120],[14,117,121],[8,38,118],[8,41,7],[8,20,124],[8,18,37],[8,126,124],[14,125,127],[14,123,128],[14,122,129],[8,57,7],[8,24,131],[8,63,131],[8,74,131],[14,133,134],[14,132,135],[8,35,131],[8,26,37],[8,138,131],[14,137,139],[8,71,7],[8,20,141],[8,24,141],[14,142,143],[14,140,144],[14,136,145],[14,130,146],[14,116,147],[14,88,148],[8,40,13],[8,56,13],[14,14,151],[14,150,152],[8,63,13],[8,74,13],[14,154,155],[14,21,156],[14,153,157],[8,126,13],[8,54,13],[14,159,160],[14,31,161],[8,10,42],[8,63,42],[14,46,164],[14,163,165],[14,162,166],[14,158,167],[8,74,42],[8,35,42],[8,138,42],[14,170,171],[14,169,172],[8,24,58],[8,27,58],[14,174,175],[14,59,176],[14,173,177],[8,30,58],[8,54,58],[8,56,72],[14,180,181],[14,179,182],[8,30,72],[14,75,184],[8,126,72],[8,138,72],[14,186,187],[14,185,188],[14,183,189],[14,178,190],[14,168,191],[8,56,82],[8,74,82],[8,54,82],[14,194,195],[14,193,196],[8,63,91],[8,74,91],[14,198,199],[14,92,200],[14,197,201],[8,35,91],[8,138,91],[8,20,102],[14,204,205],[14,203,206],[8,30,102],[8,10,107],[14,208,209],[8,30,107],[14,109,211],[14,210,212],[14,207,213],[14,202,214],[8,126,107],[8,138,107],[8,56,118],[14,217,218],[14,216,219],[8,74,118],[8,54,118],[8,24,124],[14,222,223],[14,221,224],[14,220,225],[8,38,124],[8,27,131],[14,132,228],[14,227,229],[8,65,131],[8,126,131],[14,231,232],[8,40,141],[14,234,143],[14,233,235],[14,230,236],[14,226,237],[14,215,238],[14,192,239],[14,151,25],[14,17,241],[8,65,13],[14,243,36],[14,154,244],[14,242,245],[8,138,13],[8,16,42],[14,247,248],[14,159,249],[8,65,42],[14,164,251],[14,47,252],[14,250,253],[14,246,254],[8,126,42],[8,40,58],[14,257,62],[14,256,258],[8,74,58],[8,35,58],[14,260,261],[14,174,262],[14,259,263],[8,138,58],[8,20,72],[14,266,78],[14,265,267],[8,38,72],[14,184,269],[8,40,82],[8,20,82],[14,271,272],[14,270,273],[14,268,274],[14,264,275],[14,255,276],[8,65,82],[8,138,82],[14,279,95],[14,278,280],[8,65,91],[8,126,91],[14,282,283],[14,198,284],[14,281,285],[8,40,102],[8,24,102],[8,35,102],[14,288,289],[14,287,290],[8,16,107],[14,111,211],[14,292,293],[14,291,294],[14,286,295],[8,38,107],[8,40,118],[8,20,118],[14,298,299],[14,297,300],[8,65,118],[8,138,118],[8,63,124],[14,303,304],[14,302,305],[14,301,306],[8,54,124],[14,133,228],[14,308,309],[8,30,131],[8,38,131],[14,311,312],[8,10,141],[14,314,143],[14,313,315],[14,310,316],[14,307,317],[14,296,318],[14,277,319],[14,17,151],[14,14,321],[14,155,243],[14,28,323],[14,322,324],[14,160,247],[14,39,326],[8,56,42],[14,48,169],[14,328,329],[14,327,330],[14,325,331],[8,38,42],[8,10,58],[14,333,334],[14,251,335],[14,175,260],[14,64,337],[14,336,338],[8,126,58],[8,40,72],[8,24,72],[14,341,342],[14,340,343],[14,79,186],[8,10,82],[14,269,346],[14,345,347],[14,344,348],[14,339,349],[14,332,350],[8,24,82],[8,30,82],[8,40,91],[14,353,354],[14,352,355],[14,199,282],[14,96,357],[14,356,358],[8,38,91],[8,10,102],[8,63,102],[14,361,362],[14,360,363],[8,126,102],[8,56,107],[14,366,112],[14,365,367],[14,364,368],[14,359,369],[8,10,118],[14,297,371],[14,216,372],[8,24,118],[8,30,118],[8,40,124],[14,375,376],[14,374,377],[14,373,378],[8,27,124],[8,138,124],[14,381,134],[14,380,382],[14,231,311],[8,54,131],[8,16,141],[14,385,386],[14,384,387],[14,383,388],[14,379,389],[14,370,390],[14,351,391],[14,25,154],[14,21,393],[14,394,324],[14,163,248],[14,43,396],[14,53,170],[14,328,398],[14,397,399],[14,395,400],[8,16,58],[14,333,402],[14,256,403],[14,179,261],[14,66,405],[14,404,406],[8,10,72],[8,63,72],[14,408,409],[14,340,410],[14,81,187],[14,271,346],[14,412,413],[14,411,414],[14,407,415],[14,401,416],[8,63,82],[8,35,82],[8,10,91],[14,419,420],[14,418,421],[14,203,283],[14,97,423],[14,422,424],[8,16,102],[8,27,102],[14,426,427],[14,360,428],[8,38,102],[8,20,107],[14,431,117],[14,430,432],[14,429,433],[14,425,434],[14,298,371],[14,217,436],[8,63,118],[8,35,118],[8,10,124],[14,439,440],[14,438,441],[14,437,442],[8,74,124],[8,40,131],[14,445,137],[14,444,446],[14,232,312],[8,56,141],[14,385,449],[14,448,450],[14,447,451],[14,443,452],[14,435,453],[14,417,454],[14,36,159],[14,31,456],[14,457,327],[14,171,257],[14,55,459],[14,328,460],[14,397,461],[14,458,462],[14,334,402],[14,180,265],[14,70,465],[14,464,466],[8,27,72],[14,408,468],[14,341,469],[14,83,193],[14,272,352],[14,471,472],[14,470,473],[14,467,474],[14,463,475],[8,126,82],[8,16,91],[14,477,478],[14,418,479],[14,204,287],[14,101,481],[14,480,482],[8,74,102],[14,426,484],[14,361,485],[8,54,102],[8,24,107],[14,488,119],[14,487,489],[14,486,490],[14,483,491],[14,299,374],[14,218,493],[8,126,118],[8,16,124],[14,495,496],[14,438,497],[14,494,498],[8,65,124],[8,10,131],[14,501,139],[14,500,502],[14,234,314],[14,386,449],[14,504,505],[14,503,506],[14,499,507],[14,492,508],[14,476,509],[14,150,46],[14,164,48],[14,47,512],[14,511,513],[14,251,53],[14,169,515],[14,170,404],[14,516,517],[14,514,518],[14,334,73],[14,460,520],[14,266,342],[14,181,522],[14,468,89],[14,409,524],[14,523,525],[14,521,526],[14,519,527],[14,278,353],[14,194,529],[8,56,91],[14,477,531],[14,419,532],[14,530,533],[14,288,362],[14,205,535],[14,103,536],[14,427,484],[14,537,538],[14,534,539],[8,138,102],[8,63,107],[14,542,120],[14,541,543],[14,302,375],[14,221,545],[14,544,546],[8,56,124],[14,495,548],[14,439,549],[8,30,124],[8,16,131],[14,552,142],[14,551,553],[14,550,554],[14,547,555],[14,540,556],[14,528,557],[14,59,62],[14,174,338],[14,559,560],[14,340,70],[14,406,562],[14,561,563],[14,408,73],[14,341,565],[14,465,566],[14,468,90],[14,409,568],[14,523,569],[14,567,570],[14,564,571],[14,195,279],[14,420,478],[14,354,574],[14,573,575],[14,531,104],[14,208,289],[14,430,487],[14,365,579],[14,578,580],[14,577,581],[14,576,582],[8,27,107],[14,541,584],[14,222,303],[14,123,586],[14,585,587],[14,440,496],[14,376,589],[8,35,124],[8,56,131],[14,591,592],[14,548,593],[14,590,594],[14,588,595],[14,583,596],[14,572,597],[14,75,78],[14,184,345],[14,599,600],[14,269,412],[14,602,82],[14,601,603],[14,108,209],[14,531,605],[14,366,431],[14,292,607],[14,606,608],[14,576,609],[14,542,584],[14,488,611],[14,223,304],[14,125,613],[14,612,614],[14,444,500],[14,380,616],[8,20,131],[14,591,618],[14,551,619],[14,617,620],[14,615,621],[14,610,622],[14,604,623],[14,92,95],[14,198,358],[14,625,626],[14,360,101],[14,424,628],[14,627,629],[14,481,102],[14,630,631],[14,605,608],[14,227,308],[14,127,634],[14,612,635],[14,445,501],[14,381,637],[14,592,618],[14,552,639],[14,638,640],[14,636,641],[14,633,642],[14,632,643],[14,109,111],[14,112,216],[14,211,646],[14,645,647],[14,117,217],[14,297,649],[14,650,118],[14,648,651],[14,124,641],[14,652,653],[14,150,132],[14,655,309],[14,134,231],[14,311,137],[14,657,658],[14,656,659],[14,385,139],[14,448,661],[14,449,142],[14,386,663],[14,504,664],[14,662,665],[14,660,666]],[149,240,320,392,455,510,558,598,624,644,654,667]]]}

if __name__=="__main__":main()
