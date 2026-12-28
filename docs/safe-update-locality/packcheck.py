"""Check packing around the bit boundaries with the expressions in the compiled source."""
from pathlib import Path
import itertools,random
src=Path('safe_updates.cpp').read_text()
for stmt in ('x ^= z;', 'x |= z << 21;', 'y |= (z >> 11) << 21;', 'rows.vertices <= (1u << 21)'):
    assert stmt in src
mask=(1<<21)-1
def check(a,b,c):
    x=(a ^ c | c << 21) & (2**32-1)
    y=b | (c >> 11) << 21
    z=(x >> 21) | ((y >> 21)<<11)
    assert ((x&mask)^z,y&mask,z)==(a,b,c)
s=[0,1,2,1023,1024,2047,2048,2049,65535,65536,mask-1,mask]
for v in itertools.product(s,repeat=3):check(*v)
rng=random.Random(722)
for _ in range(100000):check(*(rng.randrange(mask+1) for _ in range(3)))
print('PASS',100000+len(s)**3,'packing roundtrips')
