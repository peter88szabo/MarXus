"""Reproduce the full G13 Case 2 on the same T,p grid as Case 1.

Only the original 300 K, 760 Torr result at 12.7 is in the November
MESS output. Other points are new calculations. Vary only the saddle,
holding the two Eckart depth parameters fixed as in the older scans.
The unmodified November source and its results stay read-only.
"""
import os
from pathlib import Path
here=Path(os.environ['G'])
data=here/'model'
dest=here/'extended'
dest.mkdir(exist_ok=True)
original,=Path(os.environ['M2']).glob('*11_05_12.7kcal_with_5Ring-channel.inp')
grid='\n'.join((data/'zz_case1_steady.inp').read_text().splitlines()[6:8])
ref=original.read_text()
assert ref.count('12.7 ')==1
for suffix,barrier in [('',12.7),('_low',11.7),('_high',13.7)]:
    stem='zz_case2'+suffix
    # Retain exactly the molecular model of the November source. Suppress
    # legacy files unrelated to k(T,p) so MESS cannot overwrite shared data.
    raw=grid+'\n'+'\n'.join(ref.splitlines()[2:7])+'\nReactant R\nModel\n'+ref.split('\nModel\n',1)[1]
    raw=raw.replace('12.7 ',str(barrier)+' ')
    assert 'Output' not in raw and 'G13' in raw
    (dest/(stem+'.inp')).write_text(raw)
    for method in (['steady','cse'] if not suffix else ['steady']):
        source=(data/('zz_ring_'+method+'.inp')).read_text().splitlines()
        source[0]=f'! Gamma Case 2, Z,Z-allyl + O2. Five wells, B4P5 = {barrier} kcal/mol from G2.'
        source[3]='! November 2025 G13 model. Expanded T,p grid. Original bath at 300 K and 760 Torr, B4P5 at 12.7.'
        if suffix:
            source[3]+=' New B4P5 variant. Fixed Eckart depths.'
        source[6:8]=grid.splitlines()
        deck='\n'.join(source)+'\n'
        assert deck.count('12.7\n')==1
        deck=deck.replace('12.7\n',str(barrier)+'\n')
        (dest/(stem+'_'+method+'.inp')).write_text(deck)
print('Prepared G13 grid for both solvers.')
