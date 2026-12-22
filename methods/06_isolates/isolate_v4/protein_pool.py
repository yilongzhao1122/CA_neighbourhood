from core import *
assert Path('state/manifest.OK').exists()
d=Path('query');d.mkdir(exist_ok=True)
c=db(10,25);e=c.execute
# retain every original positive representative, exact lookup separately against all v4 hashes
p=d/'reference.parquet'
if not p.exists():
 e("""create temp table history as select distinct fid from 'panel/history_keys.parquet'where fid is not null""")
 e(f"""create temp table outside as select distinct fid from '{B}/s5/members/local.parquet' anti join 'panel/family_map.parquet'using(fid) where abs(relative_ORF)<=2""")
 e(f"""create temp table foil as select m.family_id aa_sha256,m.fid from '{B}/s2/union/dict.parquet'm semi join outside using(fid)""")
 e("""create temp table diverse as select aa_sha256,fid,representative,focal,source_member,near_primary,row_number() over(partition by fid order by aa_sha256) rn from 'panel/components.parquet'""")
 sqlcopy(e,"""with x as (select aa_sha256,fid,'family' role0,representative,source_member,near_primary,focal from diverse where representative or source_member or near_primary or rn<=if(focal,32,12)
 union all select aa_sha256,fid,'alternative',true,false,false,false from foil)
 select row_number()over(order by aa_sha256) ref_id,* from x""",p)
assert e("select count(distinct fid) from 'query/reference.parquet'where role0='family'").fetchone()[0]==25008
lookup={x[0].encode():x[1:]for x in e("select aa_sha256,ref_id,fid,role0,source_member,representative,near_primary from 'query/reference.parquet'").fetchall()}
assert len(lookup)==e("select count(*) from 'query/reference.parquet'").fetchone()[0]
valid=set();nh=0;found=0;counter=collections.Counter();to=0
def emit(name,aa):
 global found
 z=lookup.get(name)
 if not z:return
 ref,fid,role,src,rep,near=z
 assert hashlib.sha256(aa).hexdigest().encode()==name
 assert name not in valid
 valid.add(name)
 h=b'>'+str(ref).encode()+b'\n'+aa+b'\n'
 queries.write(h)
 # specificity challenge omits the queries themselves when comparing homology. A distinct subset of alternatives is omitted too.
 flag=not rep and ((src and ref%31==0) or (near and ref%7==0))
 alt=role=='alternative'and ref%79==0
 if flag or alt:challenge.write(h)
 else:train.write(h)
 if (src and ref%359==0) or src and near and ref%143==0:known.write(h)
 counter[role]+=1;counter['holdout']+=int(flag);counter['foiltest']+=int(alt);found+=1
h=hashlib.sha256();name=None
with (B/'s2/dictionary/pool.faa').open('rb',buffering=4*1024**2)as f,(d/'refs.partial').open('wb')as queries,(d/'challenge.partial').open('wb')as challenge,(d/'train.partial').open('wb')as train,(d/'known.partial').open('wb')as known:
 for row in f:
  h.update(row)
  if row.startswith(b'>'):
   if name:emit(name,b''.join(buf))
   name=row[1:].split()[0];nh+=1;buf=[]
   if nh%2000000==0:print(now(),nh,found,flush=True)
  elif name in lookup:buf.append(row.strip())
 if name:emit(name,b''.join(buf))
assert found==len(lookup) and nh==18359750,(nh,found,len(lookup))
expected=next(i['sha256']for i in read(B/'s6/audit/release_files.tsv')if i['path']=='s2/dictionary/pool.faa')
assert h.hexdigest()==expected
for q in ('refs','challenge','train','known'):(d/(q+'.partial')).replace(d/(q+'.faa'))
put(d/'QUERY.json',dict(utc=now(),pool=nh,sha=expected,total=found,counts=counter,reference=sha(p),fa=sha(d/'refs.faa')));print(counter)
diamond=os.environ['TA']+'/diamond'
for k in ('train','refs'):
 subprocess.run([diamond,'makedb','--threads','8','--in',str(d/(k+'.faa')),'--db',str(d/k)],check=True)
for query,db in [('challenge','train'),('known','refs')]:
 s=[diamond,'blastp','--threads','10','--sensitive','--evalue','1e-5','-k','40','--masking','seg','-d',str(d/db),'-q',str(d/(query+'.faa')),'-f','6','qseqid','sseqid','pident','length','qlen','slen','qstart','qend','sstart','send','bitscore','evalue','-o',str(d/(query+'.tsv'))];print(now(),s);subprocess.run(s,check=True)
