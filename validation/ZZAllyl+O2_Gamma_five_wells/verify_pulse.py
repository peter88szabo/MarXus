"""Check convergence of a unit-pulse calculation against the R-source solve.

Run in the calculation directory after replay.sh or the equivalent two
time integrations. The final net fractions exclude the return to R and
include G4 escape. Intermediate cumulative yields are fractions of a
single formed adduct, with no renormalization at each output time.
"""
import csv
import re
from pathlib import Path

from compare import block, EXAMPLES, LAB, OUT, PRODUCTS
from originals import write_csv, POINT


def time_trace(path, case):
    """Select the actual 300 K, 760 Torr trace, mapping G4/G6 by its target."""
    title = re.compile(r'^# time evolution: T = (\S+) K, p = (\S+) Torr$', re.M)
    blocks = [b for b in path.read_text().split('\n\n')
              if (m := title.search(b)) and tuple(map(float, m.groups())) == POINT]
    section, = blocks
    data = csv.DictReader(s for s in section.splitlines() if s and not s.startswith('#'))
    keys = [x for x in data.fieldnames if x.startswith('N(')]
    assert len(keys) == 5 and 'N(G13)' in keys
    p7 = 'G4->P7' if case == 1 else 'G6->P7'
    trace = []
    for row in data:
        counts = {k:float(v) for k,v in row.items()}
        mass = sum(v for k,v in counts.items() if k != 't[s]')
        assert abs(mass - 1.) <= 3e-7, (case,counts['t[s]'],mass)
        trace.append(dict(case=case, time_s=counts['t[s]'],
                          wells=sum(counts[k] for k in keys), return_R=counts['G2->R'],
                          P1=counts['G4->P1'], P5=counts['G4->P5'], P7=counts[p7],
                          escape=counts['escape(G4)'], mass=mass))
    assert trace[0]['time_s'] == 1.e-12 and trace[-1]['time_s'] == 1.e4
    return trace


def check_case(case):
    """Compare every bath, not just the nearest-temperature sample.

    An integrated formed-adduct pulse solves the same discretized master
    equation as the time-integrated linear system. The check is independent
    of projection onto a reduced species chain, but it shares the density of
    states, transfer kernel and grain discretization. Use an absolute balance
    tolerance at printed precision and a separate relative yield tolerance
    so an almost invisible P7 cannot pass merely because it is tiny.
    """
    stem = f'zz_case{case}'
    pulse = LAB / 'pulse' / f'grid_{stem}_tables.csv'
    reference = EXAMPLES / 'results' / f'{stem}_steady_tables.csv'
    title = 'Bimolecular-to-bimolecular yields, overall'
    target = block(reference, 'final steady state: ' + title)
    result = block(pulse, 'time integration: ' + title)
    mass = block(pulse, 'time integration: Total: populations + yields')
    left = block(pulse, 'time integration: Populations left in the wells')
    assert set(target) == set(result) == set(left) == set(mass) and len(target) == 21
    rows = []
    for (t,p), actual in sorted(result.items()):
        remaining = sum(abs(v) for v in left[t,p].values())
        assert len(left[t,p]) == 5 and remaining < 1.e-6, (case,t,p,remaining)
        assert abs(mass[t,p]['total'] - 100.) < 2.e-5
        assert abs(sum(actual.values()) - 100.) < 2.e-5
        for product in PRODUCTS:
            name = 'R->' + product
            y, ref = actual[name], target[t,p][name]
            assert min(y,ref) > 0.
            delta = y / ref - 1.
            assert abs(delta) < 2.e-6, (case,t,p,product,y,ref,delta)
            rows.append(dict(case=case,T_K=t,p_Torr=p,product=product,steady_percent=ref,
                             pulse_percent=y,relative_percent=100. * delta,
                             remaining_percent=remaining,mass_percent=mass[t,p]['total']))
    print(stem, len(rows), 'values. Max relative difference (%)',
          max(abs(r['relative_percent']) for r in rows),
          'max remaining (%)', max(r['remaining_percent'] for r in rows))
    return rows, time_trace(LAB / 'pulse' / f'grid_{stem}.csv', case)


if __name__ == '__main__':
    rows, traces = [], []
    for case in (1, 2):
        data, path = check_case(case)
        rows.extend(data)
        traces.extend(path)
    write_csv(OUT / 'pulse_check.csv', rows)
    write_csv(OUT / 'pulse_300K_760Torr.csv', traces)
