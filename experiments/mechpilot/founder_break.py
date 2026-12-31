#!/usr/bin/env python3
"""Can a founder become a self-copier by one change? (README.md, "Why only orig"). usage: founder_break.py   (on aida; reads the t2c configs)"""
import os,collections,subprocess,gzip,glob,sys
from multiprocessing import Pool
H=os.path.expanduser('~');T=H+'/gpuruns/tango/t2c/';X=H+'/smol-mech-det/target/release/smol-mech'
C=collections.Counter
F={'orig':'WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$BLUBO^B>C$=?>$$BLUBO%}OYHOB','sr4':'$^$?$^$?$$$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH',
'P16':'WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$Z>B$BLUBO^B>C$=?UBO>?UBO>?UBO>$BLUBO===%}OYHOB','S16':'WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$Z>B$BLUBO>C$=?UBO>?UBO>?UBO>$BLUBO===%}OYHOB'}
AL='ABCDEFGHIJKLMNOPQRSTUVWXYZ$?^>%=}'
conf=lambda f:f'{T}{f}/I2R2W2F2_WORLD1_RND01/run.conf'
def run(a):
    f,P,n=a
    o=subprocess.run([X,conf(f),'--seeds',str(n)],input=''.join('\t'.join(p).replace('\t',' ')+'\n' for p in P),capture_output=True,text=True,timeout=100).stdout
    r=collections.defaultdict(list)
    for l in o.splitlines():
        c=l.split('\t');r[c[0]].append(c)
    return r
def cls(rows,L):
    k=C()
    for c in rows:
        pr=c[5].split(',') if c[2]=='ok' else ['x']
        rd={m[0] for m in c[8].split(',')} if c[2]=='ok' and c[8]!='-' else set()
        k['+'.join(sorted({'a':'side1','p':'side0'}[x] for x in rd)) or 'none',c[5],c[4]]+=1
    return k
if __name__=='__main__':
    print('--- break ^B / remove ^ in founders, self-reaction, and against the intact founder')
    for f in('orig','P16'):
        s=F[f];i=s.index('^B')
        V={'intact':s,'^B->LB':s[:i]+'L'+s[i+1:],'^ deleted':s[:i]+s[i+1:],'^B deleted':s[:i]+s[i+2:]}
        P=[(f'{n}|self'.replace(' ','_'),v,v) for n,v in V.items()]+[(f'{n}|side1_v_founder'.replace(' ','_'),v,s) for n,v in V.items()]+[(f'{n}|side0_v_founder'.replace(' ','_'),s,v) for n,v in V.items()]
        for k,r in run((f,P,20)).items(): print(f,k,dict(cls(r,0)))
    print('--- all single changes of each founder (self-reaction, 5 seeds)')
    J=[]
    for f,s in F.items():
        V=set()
        for i in range(len(s)):
            V.add(s[:i]+s[i+1:])
            for a in AL: V.add(s[:i]+a+s[i+1:])
        for i in range(len(s)+1):
            for a in AL: V.add(s[:i]+a+s[i:])
        V.discard(s);V=sorted(V)
        for k in range(0,len(V),400):J.append((f,[(str(i),v,v) for i,v in enumerate(V[k:k+400])],5))
    R=collections.defaultdict(C);ex=collections.defaultdict(list)
    with Pool(12) as p:
        for (f,P,_),r in zip(J,p.map(run,J)):
            for t,v,_ in P:
                q=[c for c in r[t] if c[2]=='ok' and 'A' in c[5].split(',')]
                rd=C()
                for c in q: rd['+'.join(sorted({m[0] for m in c[8].split(',')}))]+=1
                k='no copy' if len(q)<3 else {'a':'copies itself','p':'copies partner'}.get(rd.most_common(1)[0][0],'both')
                R[f][k]+=1
                if f=='orig' and k in('copies itself','both'): ex[k].append(v)
    for f in F:n=sum(R[f].values());print(f,n,{k:f'{x} ({x/n:.1%})' for k,x in R[f].items()})
    print({k:(len(v),v[:4]) for k,v in ex.items()})
    print('--- the end of the copy loop, orig with other loops, ^B intact or broken')
    o=F['orig'];lo='$=?>$$BLUBO%';assert lo in o
    def var(l,br): 
        s=o.replace(lo,l); return s.replace('^B','LB') if br else s
    LOOPS={'orig loop':lo,'P16 loop and ===':'$=?UBO>?UBO>?UBO>$BLUBO===%','P16 loop, no ===':'$=?UBO>?UBO>?UBO>$BLUBO%','one labelled test, no ===':'$=?UBO>$BLUBO%','one labelled test, $$':'$=?UBO>$$BLUBO%','one labelled test, =':'$=?UBO>$BLUBO=%','one labelled test, ===':'$=?UBO>$BLUBO===%','orig test, $ and ===':'$=?>$BLUBO===%'}
    P=[((k+('|broken' if b else '|intact')).replace(' ','_'),var(l,b),var(l,b)) for k,l in LOOPS.items() for b in(0,1)]
    for k,r in run(('orig',P,20)).items(): print(k,dict(cls(r,0)),'steps',r[0][3],'symbols',r[0][9])
