from pmu_summary import CORE,parse
from pathlib import Path
from tempfile import TemporaryDirectory
with TemporaryDirectory() as folder:
    for mode in ['core','imc']:
        p=Path(folder)/(mode+'-1-16-1-base.csv')
        p.with_suffix('.log').write_text('team_ms=1000\n1 positive matches.')
        if mode=='core':
            p.write_text(''.join(f'{n};;{ev}:u;1000000000;100.00;;\n' for ev,n in zip(CORE,[500,300,100])))
            assert parse(p)['remote_fraction']==0.25
        else:
            for count in ('1024;MiB','16777216;'):
                p.write_text(''.join(f'{count};uncore_imc_{i}/cas_count_{op}/;1000000000;100.00;;\n' for i in range(6) for op in ['read','write']))
                assert parse(p)['read_GiB_s']==parse(p)['write_GiB_s']==6
        p.write_text('\n'.join(p.read_text().splitlines()[:-1]))
        try:parse(p)
        except (KeyError,ValueError):pass
        else:raise AssertionError('accepted missing event')
print('PASS synthetic perf CSV units and rejection of missing events')
