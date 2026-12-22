from common import *
from collections import Counter
st={}
for p in sorted(Path('state').glob('*.json')):
 j=load(p)
 if not isinstance(j,dict) or j.get('stage')!=p.stem:continue
 if j['status']=='running':
  try:
   h=psutil.Process(j['pid'])
   assert h.username()==j['owner'] and h.cmdline()==j['argv'] and abs(h.create_time()-j['created'])<.05
  except (psutil.Error,AssertionError):j['status']='check_exit'
 st[j['stage']]=j
progress={f.stem:load(f) for f in Path('state').glob('progress*.json')}
msg=Path('state/NEXT_CN.md').read_text() if Path('state/NEXT_CN.md').exists() else '核对 S1 原始 ORF 与配对。'
data=dict(run_id='CA4_20261215_1512Z',utc=now(),root=str(N),v31_readonly=str(V),config_sha=digest('CA_context_v4/inputs/design.json'),zip_sha='__CA_SHA256_005__',S0=Path('state/S0.OK').exists(),jobs=st,progress=progress,next=msg,read_on_resume=['STATUS_CN.md','run_state.json','WORKLOG.md','state/NEXT_CN.md','CA_context_v4/README_CN.md','CA_context_v4/0*.md','CA_context_v4/inputs/design.json','state/checks.json','bin/resume.py','bin/env.sh'])
terminal=Path('s6/FINAL.json')
if terminal.is_file():
 data['release']=load(terminal);data['read_on_resume'].extend(['s6/FINAL.json','s6/audit/release_files.json','s6/audit/tree_check.json','s6/guide/ROBUSTNESS.json'])
put('run_state.json',data)
doc=['# CA 环境排列 v4','',data['run_id'],data['utc'],'','S0 深度复算及 10 份逐文件比较通过。原版只读。','', '作业 | 状态 | 退出码 | 日志','---|---|---|---']
if 'release' in data:
 doc[5:5]=['S0–S6 已完成。以 s6/FINAL.json 及 s6/audit/release.sha256 为准。中文主报告、检索页和技术附录在 s6/CA_context_v4_reader.zip 内。未启动培养株筛查。','']
for name,v in st.items():doc.append('|'.join([name,v['status'],str(v.get('exit','')),v['log']]))
doc.extend(['','## 分片快照（各作业终态见上表）',json.dumps(progress,ensure_ascii=False),'','## 后续',msg,'','## 恢复','先检查 run_state.json 中的身份和退出码。核实 PID、属主、创建时刻、完整命令和分片回执后，只续缺项。','```bash',f'cd {N}','source bin/env.sh','"$P" -B bin/resume.py','"$P" -B bin/status.py','cat STATUS_CN.md','```','各作业命令在 run_state.json 中的 resume 字段。已成功的步骤禁止重新提交。'])
atomic('STATUS_CN.md','\n'.join(doc)+'\n')
print({k:v['status'] for k,v in st.items()},progress)
