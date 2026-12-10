"""JSON-level form of the chem170_column.esm Join edit (for case copies)."""
import json, sys
P=sys.argv[1]; d=json.load(open(P)); j=d['models']['Join']
eqs=j['equations']; i=next(n for n,e in enumerate(eqs) if e['lhs']=='dvdt')
rhs=eqs[i]['rhs']; coef=rhs['expr']['args'][0]['args'][0]['expr']['args'][1]['args'][0]; fac=rhs['expr']['args'][0]['args'][1]; cair=rhs['expr']['args'][1]
ix=lambda *a: {"op":"index","args":list(a)}
e1={"lhs":"dvol_dry","rhs":{"op":"faq","output_idx":["g"],"args":[],"ranges":{"g":{"from":"gas"}},"expr":{"op":"*","args":[ix(coef,"g"),fac]}}}
e2={"lhs":"dvdt","rhs":{"op":"faq","output_idx":["k","b"],"args":[],"ranges":{"k":{"from":"lev"},"b":{"from":"bin"}},
   "expr":{"op":"/","args":[{"op":"faq","output_idx":[],"args":[],"ranges":{"g":{"from":"gas"}},"expr":{"op":"*","args":[ix("daer","k","b","g"),ix("dvol_dry","g")]},"reduce":"+"},cair]}}}
eqs[i:i+1]=[e1,e2]
j['variables']['dvol_dry']={"type":"unknown","units":"m^3/nmol","shape":["gas"],"description":"dry volume per nmol/m3 condensed"}
json.dump(d,open(P,'w'),indent=1); print('ok')
