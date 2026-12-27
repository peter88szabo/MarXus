"""Adapt the verified input records in the two Gamma folders for MarXus.

Set G to a calculation directory, M1 and M2 to the two read-only MESS
directories. Omit the legacy output requests, hot states and time-evolution job,
retain all molecular data, all tunneling parameters and channel endpoints.
Keep the original B12 and B6P7 energy records exactly, including their
user-specified values. Make global conventions explicit in the new deck.
"""
from pathlib import Path
import os, re,hashlib
here=Path(os.environ['G'])
data=here/'model'
data.mkdir(exist_ok=True)
for case,stem,title,suffix in [
    (1,'zz_case1_low','19 April 2026, B4P5 = 10.5','*barrier-10.5.inp'),
    (1,'zz_case1_high','19 April 2026, B4P5 = 12.5','*barrier-12.5.inp'),
    (2,'zz_case2_low','29 September 2025, B4P5 = 11.7','*09_29_11.7kcal.inp'),
    (2,'zz_case2_high','29 September 2025, B4P5 = 13.7','*09_29_13.7kcal.inp'),
    (1,'zz_case1','19 April 2026, B4P5 = 11.5','*barrier-11.5.inp'),
    (2,'zz_case2','29 September 2025, B4P5 = 12.7','*09_29_12.7kcal.inp'),
    (2,'zz_ring','5 November 2025, five wells, B4P5 = 12.7','*11_05_12.7kcal_with_5Ring-channel.inp'),
]:
    path,=Path(os.environ[f'M{case}']).glob(suffix)
    before=path.read_bytes()
    text=before.decode()
    single=stem=='zz_ring'
    origin=f"""! Gamma Case {case}, Z,Z-allyl + O2. MESS, {title} kcal/mol from G2.
! {path.name}
! Source SHA-256 {hashlib.sha256(before).hexdigest()}
! {'300 K and 760 Torr.' if single else 'Seven temperatures and three pressures.'} All energies and connections as supplied.
! MESS exponential kernel (full grid), TST level E, MESS Eckart and CSE. Requests for
! MESS eigenvectors, hot states and time evolution are omitted from this rate run.
"""
    head,body=text.split('\nModel\n',1)
    head=head.split('MicroRateOutput')[0].rstrip()
    body=body.replace("    Exponential\n","    MessExponential\n",1)
    assert 'MessExponential' in body
    body=re.sub(r'(?m)^([ \t]*)Core[ \t]+PhaseSpaceTheory\b[^\n]*',r'\g<0>\n\1  TSTLevel E',body)
    assert len(re.findall(r'(?m)^\s*Tunneling\s+Eckart\b',body))==(7 if single else 8 if case==1 else 6)
    output=origin+head+'\nReactant R\nMarXus\n  EckartModel Mess\n  Method ChemicallySignificantEigenvalues\n  EigenSolver Lapack\nEnd\nModel\n'+body
    output='\n'.join(l.rstrip() for l in output.splitlines()).rstrip()+'\n'
    assert output.count('TSTLevel E')==case
    if not stem.endswith(('_low','_high')):
        (data/f'{stem}_cse.inp').write_text(output)
    steady=output.replace('MESS Eckart and CSE','MESS Eckart and final steady state').replace('Method ChemicallySignificantEigenvalues\n  EigenSolver Lapack','Method SteadyStateOlzmann')
    if case==1:
        steady=steady.replace('  Method SteadyStateOlzmann','  Method SteadyStateOlzmann\n  ThermalFates Off  ! R entrance only. Auxiliary G3 thermal-source solve fails residual checks.')
    (data/f'{stem}_steady.inp').write_text(steady)
    print(case,len(output),hashlib.sha256(output.encode()).hexdigest())
