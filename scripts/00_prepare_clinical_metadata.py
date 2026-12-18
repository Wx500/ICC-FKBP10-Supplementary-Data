from pathlib import Path
import re,csv,json
ROOT=Path(__file__).resolve().parents[1]
text=(ROOT/'data/metadata/GSE107943_sample_metadata.soft').read_text(encoding='utf-8')
rows=[]
for block in text.split('^SAMPLE = ')[1:]:
    title=re.search(r'!Sample_title = ([^\r\n]+)',block).group(1).strip()
    if not title.endswith('T'):continue
    traits={}
    for s in re.findall(r'!Sample_characteristics_ch1 = ([^\r\n]+)',block):
        if ': ' in s:
            k,v=s.split(': ',1);traits[k.lower()]=v.strip()
    rows.append({'sample_id':title,'patient_id':title[:-1],
      'OS_months':traits.get('survival(mo)','NA'),'OS_event':traits.get('death','NA'),
      'DFS_months':traits.get('dsfree(mo)','NA'),'recurrence':traits.get('recurr','NA'),
      'age':traits.get('age','NA'),'sex':traits.get('sex','NA'),'stage':traits.get('stageajcc','NA'),
      'vascular_invasion':traits.get('vas_inv','NA'),'CA19_9':traits.get('ca19-9','NA'),
      'pathologic_type':traits.get('pathologic type','NA')})
with (ROOT/'data/metadata/GSE107943_clinical.tsv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
print('GSE107943_TUMORS',len(rows),'DEATHS',sum(x['OS_event']=='1' for x in rows))
print('E-MTAB-SDRF already includes OS in months, event death, sex and vascular invasion; retain original column names.')
