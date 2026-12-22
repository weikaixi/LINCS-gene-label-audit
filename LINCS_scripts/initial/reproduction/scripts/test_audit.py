"""Deterministic software tests. All records here are synthetic unit-test fixtures."""
from pathlib import Path
import sys, csv, copy
sys.path.insert(0,str(Path(__file__).resolve().parent))
from audit import assess_matrix
cases=[]
def check(area,name,want,fun):
    try:out=fun()
    except ValueError as exc: out=str(exc)
    if out!=want:raise AssertionError((area,name,out,want))
    cases.append(['Synthetic',area,name,want,out])
ids=['1','10','2','22','3']
sym=['a','b','c','d','e']
x=[[1,11],[2,12],[3,13],[4,14],[5,15]]
y=[x[j][:] for j in (0,2,4,1,3)]
def test(name,expected,**kwargs):
    args=dict(ids=ids,symbols=sym,profiles=['u','v'],source=x,export_symbols=sym,
              export_profiles=['u','v'],export=x)
    args.update(kwargs);args=copy.deepcopy(args)
    check('Expression',name,expected,lambda:assess_matrix(**args)['decision'])
test('Displayed sequence','DISPLAYED_ONLY')
test('Integer permutation','NUMERIC_ONLY',export=y)
test('Coincident key orders','NONIDENTIFIABLE',ids=list('12345'))
test('Equal signal rows','NONIDENTIFIABLE',source=[[1,11]]*5,export=[[1,11]]*5)
test('One deviant element','NEITHER',export=[[1.002,11]]+x[1:])
test('One column per order','NEITHER',export=[[a[0],b[1]] for a,b in zip(x,y)])
test('Duplicate numeric ID','DUPLICATE_ID',ids=['1','1','2','22','3'])
test('Inconsistent label order','LABEL_MISMATCH',export_symbols=sym[::-1])
test('Duplicate symbols but distinct IDs','NUMERIC_ONLY',symbols=list('abccd'),export_symbols=list('abccd'),export=y)
test('Missing value','NONFINITE_VALUE',export=[[float('nan'),11]]+x[1:])
test('Missing numeric column','INVALID_SHAPE',export=[a[:1] for a in x])
test('Zero padded collision','DUPLICATE_ID',ids=['1','01','2','22','3'])
test('Different profile ID','PROFILE_MISMATCH',export_profiles=['u','w'])
test('Noninteger key','NONNUMERIC_ID',ids=['1','foo','2','22','3'])
test('Subthreshold rounding','DISPLAYED_ONLY',export=[[1.000002,11]]+x[1:])
test('Duplicate profile','INVALID_PROFILES',profiles=['u','u'])
test('Zero columns','INVALID_SHAPE',profiles=[])
test('Negative tolerance','INVALID_SHAPE',atol=-1)
test('Column swap','PROFILE_MISMATCH',export_profiles=['v','u'])
test('Inconsistent scale','NEITHER',export=[[2*p,2*q] for p,q in x])
if __name__=='__main__':print(len(cases),'synthetic matrix checks passed.')
