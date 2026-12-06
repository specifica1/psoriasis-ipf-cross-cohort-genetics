from pathlib import Path
import csv, gzip, sqlite3, sys
tissues_file, eqtl_dir, ref, out, data, gwas = (Path(x).resolve() for x in sys.argv[1:])
with tissues_file.open(newline='', encoding='utf-8-sig') as f:
    tissues = [x['tissue'] for x in csv.DictReader(f, delimiter='\t') if x['trait']=='IPF']
assert len(tissues)==7
(data/'tissue_names.txt').write_text('\n'.join(tissues)+'\n',encoding='ascii',newline='\n')
weights=[]
tops=[]
for tissue in tissues:
 model=ref/f'en_{tissue}.db'
 with sqlite3.connect(model.as_uri()+'?mode=ro',uri=True) as con:
  dat=con.execute("SELECT gene,rsid,varID,ref_allele,eff_allele,weight FROM weights WHERE gene LIKE 'ENSG00000174672.%'").fetchall()
 assert len(dat)>0 and len({x[0] for x in dat})==1
 gene=dat[0][0]
 weights.extend([(tissue,*rec) for rec in dat])
 with gzip.open(ref/f'en_{tissue}.txt.gz','rt') as stream,(data/f'{tissue}.cov').open('w',encoding='ascii',newline='\n') as cov:
  cov.write(next(stream))
  for row in stream:
   if row.startswith(gene+' '): cov.write(row)
 assert (data/f'{tissue}.cov').stat().st_size>30
 qtl=eqtl_dir/f'{tissue}.BRSK2.tsv'
 with qtl.open(newline='',encoding='utf-8-sig') as f:
  best=min(csv.DictReader(f,delimiter='\t'),key=lambda x:float(x['pvalue']))
 tops.append((tissue,best['rsid'],best['variant'],best['pvalue'],best['beta'],best['se']))
def write(path,header,rows):
 with path.open('w',newline='',encoding='utf8') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header);w.writerows(rows)
write(out/'BRSK2_GTEx_model_weights.tsv',['tissue','gene','rsID','varID','REF','EA','weight'],weights)
write(out/'BRSK2_GTEx_top_cis_eQTL.tsv',['tissue','rsID','variant_GRCh38','P','beta','SE'],tops)
with (out/'cojo_selected.jma.cojo').open(newline='',encoding='utf-8-sig') as f:
 selected=[x['SNP'] for x in csv.DictReader(f,delimiter='\t')]
assert 'rs35705950' in selected
leads=sorted(set(selected)|{'rs35705950','rs138978923','rs111521887','rs5743894','rs5743890'})
ids={x for x in set(leads)|{x[2] for x in weights}|{x[1] for x in tops} if x and x.startswith('rs')}
for name,vals in {'selected':selected,'MUC5B':['rs35705950'],'original_lead':['rs138978923'],'ld_leads':leads,'ld_variants':sorted(ids)}.items():
 (data/f'{name}.snps').write_text('\n'.join(vals)+'\n',encoding='ascii',newline='\n')
with gzip.open(gwas,'rb') as f,(data/'original_z.tsv').open('wb') as dest:
 positions=next(f).split()
 index=[positions.index(x) for x in (b'SNP',b'A1',b'A2',b'Z')]
 dest.write(b'SNP\tA1\tA2\tZ\n')
 ids_b={s.encode() for s in ids}
 for line in f:
  if line.split(b'\t',1)[0] not in ids_b: continue
  row=line.rstrip().split(b'\t')
  dest.write(b'\t'.join(row[i] for i in index)+b'\n')
