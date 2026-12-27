"""Independent MESS reference tables for the complete five-well cases.

Run in the MarXus calculation directory. By default generate just the
original references. Supply --replay to include the new G13 grid runs.
Write to the calculation directory only. Compare the rebuilt numbers
with the bundled records. The native output file may include run times.
"""
from pathlib import Path
import csv, io, os, sys
import numpy as np
from originals import ROOT, PRODUCTS, EXITS, digest, evaluate, read_mess

LAB=Path(os.environ['G'])
dest=LAB/'references'
dest.mkdir(exist_ok=True)


def publish(stem, inp, out, original=True):
    """Retain the MESS signs and identify the physical observable in each table.

    The native finite-pressure diagonal is total outward flux. It does not
    belong in the denominator of the direct branching or the off-diagonal
    well matrix. R -> escape can be negative and is a diagnostic only.
    """
    baths=read_mess(out)
    assert len(baths)==(1 if stem=='zz_case2' else 21), (stem,len(baths))
    assert all(len(wells)==5 and 'G13' in wells for wells,_ in baths.values())
    assert all(np.isfinite(v) for _,table in baths.values() for row in table.values() for v in row.values())
    recs={key:evaluate(wells,table) for key,(wells,table) in baths.items()}
    text=io.StringIO()
    text.write('# source: '+('Original MESS output' if original else 'New five-well MESS calculation')+'\n')
    text.write('# source-input: '+inp.name+'\n# source-output: '+out.name+'\n')
    text.write('# source-input-sha256: '+digest(inp)+'\n# source-output-sha256: '+digest(out)+'\n')
    text.write('# note: Signed phenomenological rates are diagnostic. Overall yields are reconstructed from printed MESS rates.\n\n')
    writer=csv.writer(text,lineterminator='\n')

    def block(title,columns,measure):
        """Columns keep physical names so the viewer never pairs by position."""
        text.write('# '+title+'\n')
        writer.writerow(['T[K]','P[Torr]',*columns])
        for (t,p),(_,table) in sorted(baths.items()):
            vals=measure(table,recs[t,p])
            assert len(vals)==len(columns)
            writer.writerow([f'{t:g}',f'{p:g}',*vals])
        text.write('\n')

    wells=next(iter(baths.values()))[0]
    targets=list(EXITS[1:])
    labels=lambda names: ['R->'+x for x in names]
    for title in ['final steady state: Bimolecular-to-bimolecular yields, overall (% of eventual net reaction)',
                  'CSE: Long-time yields, total (% of eventual net reaction)']:
        block(title,labels(targets),lambda t,d:[d['net_percent_'+x] for x in targets])
    block('final steady state: Bimolecular-to-bimolecular rate coefficients, overall (cm^3/s)',
          labels(targets),lambda t,d:[d['k_direct_'+x]+d['k_via_wells_'+x] for x in targets])
    for key,name in [('k_direct_','direct'),('k_via_wells_','through the wells')]:
        block('CSE: Long-time yields, '+name+' (% of eventual net reaction)',labels(targets),
              lambda t,d:[100*d[key+x]/d['net_cm3_s'] for x in targets])
    block('MESS: Direct species branching (% of direct transitions to wells and product pairs)',
          labels([*wells,*PRODUCTS]),
          lambda t,d: [100*t['R'][x]/d['sheet_denominator'] for x in [*wells,*PRODUCTS]])
    block('CSE: Bimolecular-to-bimolecular rate coefficients (cm^3/s)',labels(targets),
          lambda t,d: [t['R'][x] for x in targets])
    block('CSE: Bimolecular-to-well rate coefficients (cm^3/s)', labels(wells),
          lambda t,d: [t['R'][x] for x in wells])
    for w in wells:
        species=[x for x in wells+list(EXITS) if x!=w]
        block('CSE: Rate coefficients from '+w+' (1/s)',[w+'->'+x for x in species]+[w+' loss'],
              lambda t,d:[t[w][x] for x in species+[w]])
    path=dest/(stem+'.csv')
    path.write_text(text.getvalue(),encoding='utf-8')
    print(stem,len(baths),digest(path)[:14])


for stem,case,suffix in [('zz_case1',1,'*barrier-11.5.inp'),('zz_case1_low',1,'*barrier-10.5.inp'),
                         ('zz_case1_high',1,'*barrier-12.5.inp'),
                         ('zz_case2',2,'*11_05_12.7kcal_with_5Ring-channel.inp')]:
    raw,=(ROOT/f'Case-{case}_from_ZZ-allyl+O2').glob(suffix)
    publish(stem,raw,raw.with_suffix('.out'))
if '--replay' in sys.argv:
    for suffix in ([''] if '--central-only' in sys.argv else ['','_low','_high']):
        stem='zz_case2'+suffix
        path=LAB/'mess20'/(stem+'_mess.inp')
        publish(stem if suffix else 'zz_case2_scan',path,path.with_suffix('.out'),False)
