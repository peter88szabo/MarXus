"""Read the native MESS species tables for both Z,Z-OH-allyl + O2 Gamma families.

All originals are opened read-only. Work from /home/peter/RunQuantumChem/MarXus.
The final well column in legacy Case 2 is a second 'G4'. It represents the
escape channel. Keep the two columns distinct before converting to a dict.
"""
from pathlib import Path
import csv, hashlib, os, re
import numpy as np
from xml.etree import ElementTree as ET
from zipfile import ZipFile

ROOT = Path(os.environ["M1"]).resolve().parent
BASE = Path(os.environ["G"]).resolve()
if ROOT != Path(os.environ["M2"]).resolve().parent:
    raise ValueError("Both input folders must belong to the same Gamma archive.")
PRODUCTS = ('P1', 'P5', 'P7')
EXITS = ('R', *PRODUCTS, 'escape(G4)')
POINT = (300., 760.)


def digest(path):
    """Fingerprint the exact bytes beside each selected reference."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_mess(path):
    """Read finite-pressure tables by channel name, preserving signs.

    MESS reports well rates in s^-1 and pair rates in cm^3 molecule^-1
    s^-1. Select the species-to-species tables only, not pressure limits
    or a second layout of the same entries elsewhere in the report.
    """
    lines = path.read_text().splitlines()
    points = {}
    for i, line in enumerate(lines):
        match = re.fullmatch(r'Temperature = (\S+) K\s+Pressure = (\S+) torr\s*', line)
        if not match:
            continue
        key = tuple(map(float, match.groups()))
        j = i + 1
        while not lines[j].strip():
            j += 1
        cols = lines[j].split()
        assert cols[0] == r'From\To' and cols[-1] in ('G4/0','G4'), (path, line, cols)
        names = cols[1:-1] + ['escape(G4)']
        assert len(set(names)) == len(names) and key not in points
        wells = [x for x in names if x not in EXITS]
        assert set(wells) in ({'G2','G3','G4','G6'}, {'G2','G3','G4','G6','G13'})
        table = {}
        for row in lines[j+1:j+1+len(names)-1]:
            source, *numbers = row.split()
            assert len(numbers) == len(names) and source not in table
            table[source] = dict(zip(names, map(float, numbers)))
        assert set(table) == set(names[:-1])
        points[key] = (wells, table)
    if not points:
        raise ValueError(f'No finite pressure records in {path}')
    return points


def evaluate(wells, table):
    """Compute three distinct quantities from the supplied printed rates.

    (1) k(R->Pi), signed direct phenomenological rate.
    (2) Direct branching using the same denominator as the user's original
        spreadsheets, sum over all actual species other than R, excluding
        loss, capture, the separate escape column and R's diagonal.
    (3) Eventual net yield. Write M = diag(total outward loss) - K_ww
        with zero diagonal in K_ww. Solve M B = K_w,exit. B is the
        well-to-exit branching matrix. Include return to R in this solve,
        add k_R,w B to the direct rate vector, and remove return only in
        the final denominator. Equivalent to the historical comparison in
        validation/ZZAllyl+O2_Gamma_Case2/compare_with_mess.py. A projected
        direct escape may be negative. Never clip it or double-count the
        rounded loss on the diagonal. Avoid assigning probability meaning
        to individual signed phenomenological entries.
    """
    kw = np.array([[0. if w==v else table[w][v] for v in wells] for w in wells])
    ke = np.array([[table[w][x] for x in EXITS] for w in wells])
    loss = kw.sum(axis=1) + ke.sum(axis=1)
    assert np.all(loss > 0)
    # Row-scale M to limit sensitivity to very different lifetimes.
    b = np.linalg.solve(np.eye(len(wells))-kw/loss[:,None], ke/loss[:,None])
    np.testing.assert_allclose(b.sum(axis=1), 1., atol=1e-10, rtol=0.)
    r = table['R']
    direct = np.array([0.] + [r[x] for x in EXITS[1:]])
    from_wells = np.array([r[w] for w in wells]) @ b
    total = direct + from_wells
    sheet_denom = sum(r[x] for x in (*wells,*PRODUCTS))
    net = total[1:].sum()
    assert net > 0 and sheet_denom > 0
    values = {'n_wells':len(wells),'sheet_denominator':sheet_denom,'net_cm3_s':net}
    for i, name in enumerate(EXITS[1:], start=1):
        values[f'k_direct_{name}'] = direct[i]
        if name in PRODUCTS:
            values[f'sheet_percent_{name}'] = 100.*direct[i]/sheet_denom
        values[f'k_via_wells_{name}'] = from_wells[i]
        values[f'net_percent_{name}'] = 100.*total[i]/net
    return values


def write_csv(path, records):
    """Write all significant digits and keep pressure in Torr."""
    with path.open('w', newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=records[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)


def xlsx_p5(path):
    """Extract the actual P5 fractions for each T,p from the archived workbooks.

    Read the worksheet XML without evaluating macros, external links or
    the older Python scripts. The first header row merges each pressure
    group. The second row names the specific directed transition.
    """
    with ZipFile(path) as book:
        names=[''.join(t.text or '' for t in s.findall('.//{*}t')) for s in ET.fromstring(book.read('xl/sharedStrings.xml'))] if 'xl/sharedStrings.xml' in book.namelist() else []
        rows = ET.fromstring(book.read('xl/worksheets/sheet1.xml')).findall('.//{*}row')
    def fields(row):
        """Index cached XML cell values by their spreadsheet column name."""
        out={}
        for cell in row.findall('{*}c'):
            v=cell.findtext('{*}v')
            if cell.get('t')=='inlineStr':
                v=''.join(t.text or '' for t in cell.findall('.//{*}t'))
            if v is not None:
                out[re.sub(r'\d+', '', cell.attrib['r'])]=names[int(v)] if cell.get('t')=='s' else v
        return out
    pressures=fields(rows[0])
    reactions=fields(rows[1])
    columns={}
    p=None
    for col,name in reactions.items():
        p=pressures.get(col,p)
        if name=='R->P5':
            columns[col]=float(p)
    assert set(columns.values())=={500.,600.,760.}
    return {(float(row['A']),p):float(row[col]) for row in map(fields,rows[2:]) if 'A' in row for col,p in columns.items()}


def original_runs():
    """Enumerate all paired files, retaining the holes in the inventory."""
    records, sources = [], []
    for case in [1,2]:
        folder=ROOT/f'Case-{case}_from_ZZ-allyl+O2'
        for inp in sorted(folder.glob('*.inp')):
            out=inp.with_suffix('.out')
            points=read_mess(out) if out.is_file() and out.stat().st_size else {}
            sources.append(dict(case=case,input=inp.name,input_sha256=digest(inp),
                                output_sha256=digest(out) if out.is_file() else '',
                                status='tables' if points else 'empty' if out.exists() else 'absent',
                                conditions=len(points)))
            if not points:
                continue
            values={key:evaluate(*entry) for key,entry in points.items()}
            for (T,p),value in values.items():
                records.append(dict(case=case,source=inp.name,T_K=T,p_Torr=p,**value))
            if POINT in values:
                x=values[POINT]
                print(inp.stem.split('_202')[-1],len(values),'300 K 760 Torr',
                      *(f'{x[key]:.7g}' for key in ['sheet_percent_P5','sheet_percent_P7','net_percent_P5','net_percent_P7']))
            sheet=None
            if inp.stem.endswith('barrier-11.5'):
                sheet='Table_R_to_others_TS45_11.5kcal.xlsx'
            if inp.stem.endswith('09_29_12.7kcal'):
                sheet='Table_R_to_others_12.7kcal.xlsx'
            if sheet:
                book=xlsx_p5(folder/'analyis_of_yields/MESS_RateExtractor'/sheet)
                assert book.keys()==values.keys()
                maxerr=max(abs(100.*fraction-values[key]['sheet_percent_P5']) for key,fraction in book.items())
                print('Workbook',sheet,len(book),'max absolute error in percentage points',maxerr)
                assert maxerr < 1e-10
    write_csv(BASE/'originals.csv', records)
    write_csv(BASE/'sources.csv', sources)
    return records


if __name__ == '__main__':
    original_runs()
