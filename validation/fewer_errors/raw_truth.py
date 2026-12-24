"""Truth per sample from the raw HPRC release 2 pangenome VCF (not decomposed): its top-level alleles
(LV=0) are the assembly sequences themselves. Research use only.

    raw_truth.py REF.fa RAW.chr13.vcf.gz RAW.chr17.vcf.gz SAMPLES.txt OUTDIR

REF.fa: GRCh38 chr13 and chr17. RAW: the lines of hprc-v2.0-mc-grch38.raw.vcf.gz in the two genes.
Differences of one chromosome closer than 25 bp are aligned again as one sequence with the fewest
events; indels are left-aligned within the chromosome, never across another event of it.
Variants of 50 bp and more and missing alleles are left out of the evaluated region.
"""
import gzip,sys,os
from functools import lru_cache
GENES=(("chr17",43044294,43170327),("chr13",32315076,32400268)); SV=50; SLOP=150
ref={}
REF,RAW,LIST,OUT=sys.argv[1],{'chr13':sys.argv[2],'chr17':sys.argv[3]},sys.argv[4],sys.argv[5]
for l in open(REF):
    if l[0]=='>': c=l[1:].split()[0]; ref[c]=[]
    else: ref[c].append(l.strip())
off={'chr17':43030000,'chr13':32300000}
R={c:''.join(ref[c])[off[c]:off[c]+160000].upper() for c in off}; del ref
@lru_cache(None)
def prim(r,a):
    """primitives (offset, ref, alt) of a against r: affine global alignment"""
    p=0
    while p<min(len(r),len(a)) and r[p]==a[p]: p+=1
    q=0
    while q<min(len(r),len(a))-p and r[-1-q]==a[-1-q]: q+=1
    r2,a2=r[p:len(r)-q],a[p:len(a)-q]
    if not r2 or not a2: return ((p,r2,a2),) if r2 or a2 else ()
    if len(r2)==1 and len(a2)==1: return ((p,r2,a2),)
    n,m=len(r2),len(a2); INF=10**9; X,O,E=4,6,1
    M=[[INF]*(m+1) for _ in range(n+1)]; D=[[INF]*(m+1) for _ in range(n+1)]; I=[[INF]*(m+1) for _ in range(n+1)]
    M[0][0]=0
    for i in range(n+1):
        for j in range(m+1):
            if i: D[i][j]=min(min(M[i-1][j],I[i-1][j])+O+E,D[i-1][j]+E)
            if j: I[i][j]=min(min(M[i][j-1],D[i][j-1])+O+E,I[i][j-1]+E)
            if i and j: M[i][j]=min(M[i-1][j-1],D[i-1][j-1],I[i-1][j-1])+(0 if r2[i-1]==a2[j-1] else X)
    i,j=n,m; s=min((M[n][m],0),(D[n][m],1),(I[n][m],2))[1]; ops=[]
    while i or j:
        if s==0:
            ops.append('=' if r2[i-1]==a2[j-1] else 'X'); i-=1;j-=1
            s=min((M[i][j],0),(D[i][j],1),(I[i][j],2))[1] if i or j else 0
        elif s==1:
            ops.append('D'); v=D[i][j]; i-=1; s=1 if D[i][j]+E==v else min((M[i][j],0),(I[i][j],2))[1]
        else:
            ops.append('I'); v=I[i][j]; j-=1; s=2 if I[i][j]+E==v else min((M[i][j],0),(D[i][j],1))[1]
    ops.reverse(); out=[]; i=j=0; k=0
    while k<len(ops):
        o=ops[k]; e=k
        if o in '=X':
            if o=='X': out.append((p+i,r2[i],a2[j]))
            i+=1;j+=1;k+=1; continue
        while e<len(ops) and ops[e]==o: e+=1
        L=e-k
        if o=='D': out.append((p+i,r2[i:i+L],'')); i+=L
        else: out.append((p+i,'',a2[j:j+L])); j+=L
        k=e
    return tuple(out)
def realign(c,v):
    """events of one haplotype closer than 25 bp are put into one sequence and aligned again: the fewest events"""
    G=R[c]; o=off[c]; v=sorted(v); out=[]; i=0
    while i<len(v):
        j=i+1; e=v[i][0]+len(v[i][1])
        while j<len(v) and v[j][0]-e<25: e=max(e,v[j][0]+len(v[j][1])); j+=1
        if j-i==1: out.append(v[i]); i=j; continue
        s0=v[i][0]-30; e0=e+30; cur=s0; h=''; bad=False
        for p,r,a in v[i:j]:
            if p<cur: bad=True; break
            h+=G[cur-o:p-o]+a; cur=p+len(r)
        if bad: out+=v[i:j]
        else: out+=[(s0+x,y,z) for x,y,z in prim(G[s0-o:e0-o],h+G[cur-o:e0-o])]
        i=j
    return out
def left(c,v):
    v=realign(c,v)
    """left-align indels of one haplotype, never across another event of it"""
    G=R[c]; o=off[c]; out=[]; end=0
    for p,r,a in sorted(v):
        if bool(r)!=bool(a):
            s=r or a
            while p-1>=end+0 and G[p-1-o]==s[-1] and p-1>o:
                s=s[-1]+s[:-1]; p-=1
            if r: r=s
            else: a=s
        if out and p==end and (bool(r)!=bool(a) or bool(out[-1][1])!=bool(out[-1][2])):
            q=out.pop(); p,r,a=q[0],q[1]+r,q[2]+a   # touching events: one record, the anchor base is changed itself
        out.append((p,r,a)); end=p+len(r)
    return out
recs=[]; names=None
for c in ('chr13','chr17'):
    for l in gzip.open(RAW[c],'rt'):
        if l.startswith('##'): continue
        f=l.rstrip('\n').split('\t')
        if l[0]=='#': names=f; continue
        if 'LV=0' not in f[7].split(';'): continue
        recs.append((c,int(f[1])-1,f[3].upper(),[x.upper() for x in f[4].split(',')],f))
want=open(LIST).read().split(); os.makedirs(OUT,exist_ok=True)
for s in want:
    col=names.index(s); exc=[]; hap={(c,h):[] for c in off for h in (0,1)}
    for c,p,r,alts,f in recs:
        g=f[col].split(':')[0].replace('/','|').split('|')
        if len(g)!=2 or '.' in g: exc.append((c,p-10,p+len(r)+11)); continue
        for h in (0,1):
            if g[h]=='0': continue
            a=alts[int(g[h])-1]
            pr=prim(r,a) if max(len(r),len(a))<3000 else None
            if pr is None or any(abs(len(x[1])-len(x[2]))>=SV for x in pr) or abs(len(a)-len(r))>=SV:
                exc.append((c,p-SLOP,p+len(r)+SLOP)); continue
            hap[c,h]+= [(p+x,y,z) for x,y,z in pr]
    rows={}
    for (c,h),v in hap.items():
        for e in left(c,v): rows.setdefault((c,)+e,[0,0])[h]=1
    with open(f'{OUT}/{s}.truth.vcf','w') as o:
        o.write('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+s+'\n')
        for (c,p,r,a),g in sorted(rows.items()):
            if bool(r)!=bool(a): p-=1; b=R[c][p-off[c]]; r=b+r; a=b+a
            o.write(f'{c}\t{p+1}\t.\t{r}\t{a}\t.\tPASS\t.\tGT\t{g[0]}|{g[1]}\n')
    with open(f'{OUT}/{s}.truth.bed','w') as o:
        for c,b,e in GENES:
            at=b
            for x,y in sorted((max(x,b),min(y,e)) for cc,x,y in exc if cc==c and y>b and x<e):
                if x>at: o.write(f'{c}\t{at}\t{x}\n')
                at=max(at,y)
            if at<e: o.write(f'{c}\t{at}\t{e}\n')
