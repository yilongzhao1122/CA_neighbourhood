from core import *
d=Path('scanner')
assert (d/'templates.json').exists()
assert sha('bin/arrange.cpp')==load(d/'INDEX.json')['cpp']
s=Path('bin/arrange.cpp').read_text()
s=s.replace('strand,fid,flags;', 'strand,fid,flags,flank,quality;').replace('sizeof(gene)==24','sizeof(gene)==32')
s=s[:s.index('inline void emit')]+Path('bin/score.inc').read_text()+'''
int ktype=0;
inline void emit(int pid,int mask,int dl=0,int dr=0,bool exact=true,bool translated=true,int gaps=0){
 bool extra=(mode!=1&&ktype)||(mode>=3&&!((mask&1023)&&(mask>>10)));
 grade(pid,mask,dl,dr,exact,translated,gaps,extra);
}
'''+s[s.index('void go('):]
s=s.replace('if(mode==1){','{ktype=1;').replace('idx[n++]=i;', 'ktype=0;idx[n++]=i;').replace('auto z=two.find','ktype=0;auto z=two.find')
s=s.replace('if(mode>2&&l!=1)continue;','').replace('A[i]=0;','A[i]=F[i]=Q[i]=0;').replace('A[i]=r[k].fid','F[i]=r[k].flank*dir*r[k].strand;Q[i]=r[k].quality;A[i]=r[k].fid').replace('if(count<1||(mode>1&&count<2))continue;','if(count<1)continue;')
s=s.replace('load(argv[1]);','init();load(argv[1]);').replace('cerr<<"embeddings "','cerr<<"compared "<<steps<<" both "<<both<<" original "<<original<<" embeddings "')
atomic(d/'reverse.cpp',s)
cmd=['g++','-std=c++14','-O3','-march=native','-Wall','scanner/reverse.cpp','-o','scanner/reverse']
subprocess.run(cmd,check=True)
put(d/'reverse.json',dict(utc=now(),command=cmd,sha=sha(d/'reverse.cpp'),binary=sha(d/'reverse')))
