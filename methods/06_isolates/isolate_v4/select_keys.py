from core import *
assert load('qc/BASELINE.json')['centers']==274
d=Path('panel');d.mkdir(exist_ok=True)
c=db(10,37);e=c.execute
def save(n,sql):
 x=d/(n+'.parquet');z=sqlcopy(e,sql,x)
 e(f"create view {n} as from '{x}'");return z
def tab(n,s):e(f'create table {n} as {s}')
def tsv(n,path):
 e(f"""create view {n} as from read_csv('{path}',delim='\t',header=true,all_varchar=true,quote='',nullstr='^NULL^')""")
for i in range(1,8):tsv(f'z{i}',next(Path('inputs').glob(f'0{i}_*tsv')))
tsv('strong4',B/'s6/guide/split_check.tsv');tsv('testq','inputs/v4_queue.tsv')
sets=['single','single_pos','fixed','cooccurrence','order','flexible']
cols='pid,stratum,kind,pos_t,pos_b,n_t,n_b,info,projects_t,genera_t,phyla_t,delta_pp,bh,by_q'
for level,p in [('fullc','primary/class'),('fullb','primary/branch'),('highq','quality90/class')]:
 tab(level,' union all '.join(f"select {cols},'{z}' orig_test from '{B}/s3/union/{p}/{z}.parquet'"for z in sets))
tab('br',"select a.*,b.strong_all_four::boolean strong4,b.sh::float sh,b.uf::float uf,b.scf::float scf from fullb a join strong4 b on split_part(a.stratum,'/',2)=b.branch")
print(now(),e('select count(*),count(distinct stratum),count(*) filter(where strong4 and by_q<=0.05) from br').fetchone())
assert e('select count(*) from br').fetchone()==e('select count(*) from fullb').fetchone()
a=e('select count(*),count(*)filter(where by_q<=.05),count(*)filter(where kind in (3,4)and by_q<=.05) from fullc').fetchone()
b=e('select count(*),count(*)filter(where strong4 and by_q<=.05),count(*)filter(where kind in (3,4) and strong4 and by_q<=.05) from br').fetchone();print(a,b)
assert a==(8257759,239327,27999) and b[1:]==(31461,2790)
tab('book',f"select pid,stratum,pos_t,pos_b,n_t,n_b,by_q,bh,kind,n_core,genera_t,projects_t from '{B}/s5/fixed/book.parquet'")
tab('question',"""select panel,cast(unnest(string_split(trim(pids),' '))as bigint) pid from z1 where trim(pids)<>''""")
tab('focus','select a.* from book a semi join question using(pid) where pos_t>0')
tab('longer',"select * from book where by_q<=.05 and kind=4 and n_core>=3 and genera_t>=2 and projects_t>=2")
tab('shared',"select * from book where pos_t>=2 qualify count(*)over(partition by pid)>=2")
tab('master','from focus union from longer union from shared')
checks=[]
for table,z,where,nt in [('focus',2,'true',99),('master',3,'true',1607),('book',6,'by_q<=.05',27999),('br',7,'kind in (3,4) and strong4 and by_q<=.05',2790)]:
 val='pos_t,pos_b,n_t,n_b' if z==7 else 'target_hits,background_hits,targets,backgrounds'
 s1=f"select stratum,pid,pos_t,pos_b,n_t,n_b from {table} where {where}"
 s2=f"select stratum,pid::bigint,"+','.join(x+'::bigint'for x in val.split(','))+f" from z{z}"
 rows=e(f"({s1} except {s2}) union all ({s2} except {s1})").fetchall()
 n=e(f'select count(*),count(distinct pid) from ({s1})').fetchone()
 print(table,n,len(rows),rows[:3])
 checks.append(dict(table=table,panel=z,actual=n[0],unique_pids=n[1],expected=nt,differences=len(rows)))
 if rows:put('qc/'+table+'_difference.json',rows)
write('qc/panel_check.tsv',checks)
assert not any(i['differences']for i in checks)
assert e("select (select count(*)from longer),(select count(*)from shared),(select count(distinct pid)from shared),(select count(*)from (select pid from shared where by_q<=.05 group by pid having count(*)>1))").fetchone()==(839,712,353,11)
print('queued',e("select origin,count(distinct module_id)from testq group by origin").fetchall())
assert e("select count(*) from testq anti join question on question.pid=testq.module_id::bigint").fetchone()[0]==0
tab("priortags",f"""select a.*,b.original_row,b.source_file,b.layer,b.interpretation from '{B}/s5/historical/changes.parquet'a join z5 b using(ver,old_id)""")
save("history_keys","from priortags")
save("sbt_variants",f"""select a.*,x.fid f1,y.fid f2 from z4 a left join '{B}/s2/union/dict.parquet'x on x.family_id=a.new1 left join '{B}/s2/union/dict.parquet'y on y.family_id=a.new2""")
tab('knownsingle',f"""select distinct p.pid,p.kind,h.fid from '{B}/s2/union/patterns.parquet'p join '{B}/s2/union/tokens.parquet't on p.rep=t.wid and 1::bigint<<(if(t.relative_ORF<0,t.relative_ORF+10,t.relative_ORF+9))::bigint=p.mask join (select distinct fid from priortags where fid is not null)h on abs(t.token)=h.fid where p.kind in (1,2)""")
write('qc/history_key_counts.tsv',[dict(kind=i,pids=n) for i,n in e('select kind,count(*) from knownsingle group by kind').fetchall()])
tab('other',f"""select pid, string_agg(distinct reason,',' order by reason) specific_tag from (
 select distinct pid,'panel_union' reason from master union all select distinct pid,'C24' from knownsingle
 union all select distinct pid,'cross_flank' from '{B}/s5/slots/bridge.parquet' where both_flanks and same_tokens>=6
 union all select pid::bigint, 'C07' from sbt_variants where pid<>'NA'
 union all select distinct pid::bigint,'v4_example' from read_csv_auto('{B}/s6/guide/atlas_examples.tsv',delim='\t')
 ) group by pid""")
tab('key_level',f"""select a.*,z.exclusion_risk,z.reason zero_state,z.forced,z.suspected,z.pool_delta_pp,h.delta_pp d90,s.specific_tag,t.selection,coalesce(a.genera_t>=2 and a.projects_t>=2,false) broad_hit,coalesce(h.delta_pp>0 and z.pool_delta_pp>0 and a.delta_pp>0,false) same_direction,coalesce(a.by_q<=.05,false) by_main from fullc a join '{B}/s3/resampling/zeros/tested.parquet'z using(pid,stratum)
 left join highq h using(pid,stratum) left join other s using(pid) left join z3 t on t.pid::bigint=a.pid and t.stratum=a.stratum
 where a.bh<=.05 or s.pid is not null or a.pid in (select pid from br where strong4 and bh<=.05)""")
tab('branchkeys',"""select b.*,coalesce(b.genera_t>=2 and b.projects_t>=2,false) broad_hit,coalesce(a.same_direction,false) same_direction,a.d90,a.pool_delta_pp,a.forced,a.suspected,a.exclusion_risk,a.zero_state,a.specific_tag,a.selection from br b left join key_level a on a.pid=b.pid and a.stratum=split_part(b.stratum,'/',1) where b.strong4 and b.bh<=.05""")
tab('chosen',"""select pid from key_level where by_main or (bh<=.05 and (broad_hit or same_direction)) or specific_tag is not null
 union select pid from branchkeys where by_q<=.05 or broad_hit or same_direction or specific_tag is not null""")
print('candidate pids',e('select count(*) from chosen').fetchone())
save('bh_trace',"""select a.stratum,a.pid,a.kind,bh,by_q,broad_hit,same_direction,specific_tag,coalesce(c.pid is not null,false) retained_pid,d90,pool_delta_pp from key_level a left join chosen c using(pid) where bh<=.05 and by_q>.05""")
save('keys_v4',"""with x as (select a.* from fullc a semi join chosen using(pid) where a.pos_t>0), y as (
select 'main' key_level,x.*,x.stratum code,coalesce(s.broad_hit,x.genera_t>=2 and x.projects_t>=2) broad_hit,s.same_direction,s.d90,s.pool_delta_pp,s.forced,s.suspected,s.exclusion_risk,s.zero_state,s.specific_tag,s.selection,null::boolean strong4,null::float sh,null::float uf,null::float scf
from x left join key_level s using(pid,stratum)
union all by name select 'branch' key_level,b.*,split_part(stratum,'/',1) code from branchkeys b where by_q<=.05 or broad_hit or same_direction or specific_tag is not null)
select *,concat_ws(',',if(by_q<=.05,key_level||'_BY',null),if(bh<=.05 and by_q>.05 and broad_hit,'BH_diverse',null),if(bh<=.05 and by_q>.05 and same_direction,'BH_905_and_pool',null),specific_tag,selection,if(bh>.05 and specific_tag is null,'positive_group_of_selected_pid',null)) selected_because from y""")
assert e('select count(*)=count(distinct (pid,stratum)) from keys_v4').fetchone()[0]
write('qc/selected_summary.tsv',[dict(level=a,kind=b,rows=n,orig_by=by,extra=n-by)for a,b,n,by in e("select key_level,kind,count(*),count(*)filter(where by_q<=.05) from keys_v4 group by all order by 1,2").fetchall()])
print(e("select key_level,count(*),count(*)filter(where by_q<=.05)from keys_v4 group by 1").fetchall())
print(now())
