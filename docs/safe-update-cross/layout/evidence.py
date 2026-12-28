from pathlib import Path
import csv
files=sorted(Path('exp/traces-bufferf').glob('*.csv'))
with open('buffer_traces.csv','w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('ds size rank q prefix baseline new outcome old_status old_count old_pos old_sha256 new_status new_count new_pos new_sha256'.split())
    for p in files:
        row=next(csv.reader(p.open()))
        assert row[7]!='mismatch' and row[8] in ('ok','timeout') and row[12] in ('ok','timeout'),row
        w.writerow(row)
assert len(files)==2*sum(r['ds'] in ('LJ','OK') and int(r['rank'])<3 and r['valid']=='ok' for r in csv.DictReader(open('catalog.csv')))
with open('buffer_tests.txt','w') as f:
    for stage in ('buffersuite','buffer-wedge','buffer-asan'):
        f.write('### '+stage+'\n'+Path('exp/'+stage+'.log').read_text())
