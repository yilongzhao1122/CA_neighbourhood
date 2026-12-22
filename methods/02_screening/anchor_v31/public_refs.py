import requests,concurrent.futures as cf,hashlib,sys,pathlib,json
wd=pathlib.Path(__file__).resolve().parents[1]/'public_refs';wd.mkdir(exist_ok=True)
urls={k+'.faa':'https://www.rcsb.org/fasta/entry/'+k+'/display'for k in ['2F86','5IG4','5IG0']}
def up(k,q):urls[k+'.tsv']='https://rest.uniprot.org/uniprotkb/search?'+requests.compat.urlencode(dict(query=q,fields='accession,id,protein_name,gene_names,organism_name,length,sequence',format='tsv',size=180))
up('cup','(gene:cupA OR gene:cupB OR gene:cupS OR gene:sll1734 OR gene:slr1302 OR gene:sll1735) AND (taxonomy_id:1117)')
up('ndh','(gene:sll1734 OR gene:slr1302 OR gene:sll1733 OR gene:sll1732 OR gene:sll0027 OR gene:sll0026 OR gene:sll1735)')
up('LCIB','xref:pfam-PF18599 AND (organism_name:"Flavobacterium johnsoniae" OR organism_name:"Cyanothece" OR organism_name:"Crocosphaera" OR organism_name:"Cyanothece sp. PCC 7425")')
up('LCIB2','xref:pfam-PF18599 AND (taxonomy_id:376686 OR taxonomy_id:395963 OR taxonomy_id:395961 OR taxonomy_id:395962 OR taxonomy_id:395960)')
def get(k):
 p=wd/k
 if p.exists():return
 try:
  r=requests.get(urls[k],timeout=24);print(k,r.status_code,len(r.content),r.text[:78],flush=True);r.raise_for_status()
  if not r.text.startswith(('>','Entry')):return
  p.write_bytes(r.content)
 except Exception as ex:print(k,str(ex)[:120])
with cf.ThreadPoolExecutor(5)as pool:list(pool.map(get,urls))
(wd/'sources.json').write_text(json.dumps({k:[u,hashlib.sha256((wd/k).read_bytes()).hexdigest() if (wd/k).exists() else None]for k,u in urls.items()},indent=2))
