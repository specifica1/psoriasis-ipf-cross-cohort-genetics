from pathlib import Path
import sqlite3, csv, math, sys
ref, d, o = (Path(arg).resolve() for arg in sys.argv[1:])
def read(p):
 with p.open(newline='',encoding='utf-8-sig') as f:
  return list(csv.DictReader(f,delimiter='\t'))
for tissue in (d/'tissue_names.txt').read_text().splitlines():
 full=ref/f'en_{tissue}.db'
 slim=d/f'{tissue}.db'
 with sqlite3.connect(full.as_uri()+'?mode=ro',uri=True) as src,sqlite3.connect(slim) as dst:
  for tab,sql in src.execute("select name,sql from sqlite_master where type='table'"):
   if tab not in ('extra','weights'):continue
   items=src.execute(f"select * from {tab} where gene LIKE 'ENSG00000174672.%'").fetchall()
   assert items
   dst.execute(f'drop table if exists {tab}')
   dst.execute(sql)
   dst.executemany(f'insert into {tab} values ({",".join(["?"]*len(items[0]))})',items)

marginal={x['SNP']:x for x in read(d/'original_z.tsv')}
orig_ma={x['SNP']:x for x in read(d/'IPF_11p15p5.ma')}
scenarios=['MUC5B','original_lead','selected','selected_n_eff']
def write(p,records):
 with p.open('w',encoding='utf8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=['SNP','A1','A2','Z'],delimiter='\t',lineterminator='\n')
  w.writeheader();w.writerows(records)
for name in scenarios:
 matched=[]
 for x in read(o/f'cojo_{name}_cond.cma.cojo'):
  snp=x['SNP']
  if snp not in marginal or x['bC']=='NA' or x['bC_se']=='NA':continue
  b=float(x['bC'])
  se=float(x['bC_se'])
  if not math.isfinite(b) or not math.isfinite(se) or se<=0:continue
  original=orig_ma[snp]
  assert x['refA'] in (original['A1'],original['A2'])
  other=original['A2'] if x['refA']==original['A1'] else original['A1']
  matched.append({'SNP':snp,'A1':x['refA'],'A2':other,'Z':b/se})
 write(d/f'{name}_cond_z.tsv',matched)
 write(d/f'{name}_marginal_matched_z.tsv',[marginal[x['SNP']] for x in matched])
