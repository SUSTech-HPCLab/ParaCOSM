"""Validate a completed rank tranche and all results available on both sides."""
import csv, json, sys
from pathlib import Path

name, lo, hi, repeats = sys.argv[1:]
folder = Path("exp") / name
inputs = {r['ds']: int(r['updates']) for r in csv.DictReader(open('audit.csv'))}
bases = {r['ds']: int(r['base']) for r in csv.DictReader(open('audit.csv'))}
n = completed = 0
for row in csv.DictReader(open('catalog.csv')):
    if row['valid']=='disconnected' or not (int(lo)<=int(row['rank'])<int(hi)):
        continue
    ds=row['ds']
    expected=None
    for rep in range(int(repeats)):
        for t in ('16','32'):
            for b in ('reff','candidatef'):
                f=folder/f"{ds}-{row['size']}-{row['rank']}-{b}-{t}-{rep}.json"
                r=json.loads(f.read_text())
                assert r['t']==t and r['binary']==b and r['sha256']==row['sha256'] and r['rep']==rep, f
                assert r['status'] in ('ok','timeout') and r['limit']=='0' and r['cap']=='6', (f,r)
                assert int(r['input'])==inputs[ds], f
                n+=1
                if r['status']=='timeout':
                    continue
                completed+=1
                values=tuple(int(r[k]) for k in ('pos','neg','changed','applied','edges','final'))
                p,neg,c,a,e,final=values
                assert neg==0 and 0<=c<=a<=e==inputs[ds] and p<=c*4294967295, (f,values)
                assert final==bases[ds]+a and int(r['jobs'])==a, (f,values)
                assert not expected or expected==values, (f,expected,values)
                expected=values
print(name,lo,hi,'trials',n,'completed',completed,'censored',n-completed,'all available counts agree')
