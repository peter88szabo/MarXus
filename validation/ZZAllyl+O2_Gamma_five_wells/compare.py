"""Compare the five-well GUI cases, the September control and the native MESS rates.

Run after originals.py from the supplied calculation directory. Select
all records by source basename, exact T,p, and named, directed channel.
Do not confuse a stored direct CSE coefficient, a workbook percentage
and an integrated product fraction conditional on net reaction.
"""
import csv, os
from pathlib import Path
from originals import read_mess, evaluate, write_csv, POINT

LAB=Path(os.environ['G'])
EXAMPLES=Path(os.environ['SRC'])/'examples/workbench'
OUT=LAB/'comparison'
OUT.mkdir(exist_ok=True)
PRODUCTS=('P1','P5','P7','escape(G4)')


def block(path,title):
    """Read one specifically titled output. Reject repeated headers and baths."""
    piece,=[s for s in path.read_text().split('\n\n') if '# '+title in s]
    lines=csv.reader(l for l in piece.splitlines() if not l.startswith('#') and l)
    names=next(lines)
    assert names[:2]==['T[K]','P[Torr]'] and len(set(names))==len(names)
    data={}
    for row in lines:
        assert len(row)==len(names)
        tp=tuple(map(float,row[:2]))
        assert tp not in data
        data[tp]=dict(zip(names[2:],map(float,row[2:])))
    return data


def solver_results(folder,stem):
    """Return all original rate, yield and status columns. Do not clip signs."""
    steady=folder/(stem+'_steady_tables.csv')
    a=block(steady,'final steady state: Bimolecular-to-bimolecular yields, overall')
    b=block(steady,'final steady state: Bimolecular-to-bimolecular rate coefficients, overall')
    cap=block(steady,'final steady state: Capture, return')
    assert a.keys()==b.keys()==cap.keys()
    assert all(abs(sum(v.values())-100.)<2e-5 for v in a.values())
    case={key:{'total':a[key],'rate':b[key],'k':cap[key]} for key in a}
    cse=folder/(stem+'_cse_tables.csv')
    if cse.is_file():
        c=block(cse,'CSE: Bimolecular-to-bimolecular rate coefficients')
        d=block(cse,'CSE: Bimolecular-to-well rate coefficients')
        e=block(cse,'CSE: Long-time yields, total')
        f=block(cse,'CSE: Diagnostics of the CSE solution')
        y=block(cse,'CSE: Yield chain diagnostics')
        assert c.keys()==d.keys()==e.keys()==f.keys()==y.keys()==a.keys()
        for key in case:
            denom=sum(d[key].values())+sum(c[key]['R->'+p] for p in PRODUCTS[:-1])
            assert denom>0 and all(name.startswith('R->G') for name in d[key])
            status,=[v for name,v in f[key].items() if name.startswith('CSE status')]
            case[key].update(cse=e[key],direct=c[key],sheet_denom=denom,cse_status=int(status),
                             chain_status=int(y[key]['status']),separation=f[key]['separation'])
    return case


def percent(measured,ref):
    """Signed relative difference, not a difference in percentage points."""
    return 100*(measured/ref-1) if ref else ''


def compare(solver,ref,label,source,barrier,records):
    """Only compare corresponding baths and like definitions."""
    assert ref.keys()<=solver.keys()
    for (t,p),values in sorted(ref.items()):
        computed=solver[t,p]
        assert values['n_wells']==(4 if label=='Sep' else 5)
        for product in PRODUCTS:
            column='R->'+product
            mx=computed['total'][column]
            mess=values['net_percent_'+product]
            y=dict(network=label,reference=source,B4P5_kcal_mol=barrier,T_K=t,p_Torr=p,product=product,
                   mess_overall_percent=mess,marxus_overall_percent=mx,overall_delta_pp=mx-mess,
                   overall_delta_relative_percent=percent(mx,mess),
                   mess_overall_k=values['k_direct_'+product]+values['k_via_wells_'+product],
                   marxus_overall_k=computed['rate'][column],marxus_capture=computed['k']['capture'],
                   mess_direct_k=values['k_direct_'+product],mess_sheet_percent=values.get('sheet_percent_'+product,''))
            y.update({k:'' for k in ('marxus_direct_k','direct_delta_relative_percent','marxus_sheet_percent',
                'marxus_cse_total_percent','cse_vs_steady_relative_percent','cse_status','chain_status','separation')})
            if 'direct' in computed:
                direct=computed['direct'][column]
                y.update(marxus_direct_k=direct,direct_delta_relative_percent=percent(direct,y['mess_direct_k']),
                         marxus_sheet_percent=100*direct/computed['sheet_denom'] if product!='escape(G4)' else '',
                         marxus_cse_total_percent=computed['cse'][column],
                         cse_vs_steady_relative_percent=percent(computed['cse'][column],mx),
                         cse_status=computed['cse_status'],chain_status=computed['chain_status'],
                         separation=computed['separation'])
            records.append(y)


def run(complete=False):
    """Read historical tables independently of freshly computed replays."""
    raw={}
    with (LAB/'originals.csv').open() as source:
        for record in csv.DictReader(source):
            name=record.pop('source')
            key=float(record.pop('T_K')),float(record.pop('p_Torr'))
            raw.setdefault(name,{})[key]={k:float(v) for k,v in record.items()}
    files=EXAMPLES/'results'
    rows=[]
    for suffix,b in [('',0),('_low',-1),('_high',1)]:
        one=solver_results(files,'zz_case1'+suffix)
        two=solver_results(files,'zz_case2'+suffix)
        old=solver_results(LAB/'final','zz_case2'+suffix)
        for tag,calculated,height,ending in [
            ('Case1',one,11.5+b,f'barrier-{11.5+b}.inp'),
            ('Sep',old,12.7+b,f'09_29_{12.7+b}kcal.inp')]:
            data,=[v for k,v in raw.items() if k.endswith(ending)]
            compare(calculated,data,tag,'original',height,rows)
        if b==0:
            anchor,=[v for k,v in raw.items() if k.endswith('11_05_12.7kcal_with_5Ring-channel.inp')]
            compare(two,anchor,'Case2','original',12.7,rows)
            compare(solver_results(LAB/'final','zz_ring'),anchor,'Nov_single','original',12.7,rows)
        for tag,stem,calc,height in [('Case1','zz_case1',one,11.5),('Case2','zz_case2'+suffix,two,12.7+b)]:
            if tag=='Case1' and b!=0:
                continue
            path=LAB/'mess20'/(stem+'_mess.out')
            if not complete and (not path.exists() or 'KiB' not in path.with_suffix('.err').read_text()):
                continue
            native=read_mess(path)
            assert len(native)==21 and native.keys()==calc.keys()
            compare(calc,{k:evaluate(*entry) for k,entry in native.items()},tag,'replay',height,rows)
    write_csv(OUT/'comparison.csv',rows)
    write_csv(OUT/'at_300K_760Torr.csv',[r for r in rows if (r['T_K'],r['p_Torr'])==POINT])
    for key in sorted({(x['network'],x['reference'],x['B4P5_kcal_mol']) for x in rows}):
        if key[0]=='Sep' and key[-1]!=12.7: continue
        for product in ('P5','P7'):
            pts=[r for r in rows if (r['network'],r['reference'],r['B4P5_kcal_mol'])==key and r['product']==product]
            pick,=[r for r in pts if (r['T_K'],r['p_Torr'])==POINT]
            diffs=[r['overall_delta_relative_percent'] for r in pts]
            print(*key,product,len(pts),f"{pick['mess_overall_percent']:.7g}",f"{pick['marxus_overall_percent']:.7g}",
                  f'delta {min(diffs):+.4g}% to {max(diffs):+.4g}%')
    if complete:
        assert len(rows)==4*(63+63+2+84)
    return rows

if __name__=='__main__':
    import sys
    run('--complete' in sys.argv)
