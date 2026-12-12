import json, sys
P=sys.argv[1]; mode=sys.argv[2]  # json or text
ix=lambda *a: {"op":"index","args":list(a)}
s=open(P).read(); d=json.loads(s)
j=d['models']['Join']
e=next(e for e in j['equations'] if e['lhs']=='q_ms')
old=e['rhs']
vals=old['expr']['args'][0]['values']
assert old['op']=='faq' and old['expr']['args'][0]['op']=='makearray' and len(vals)==12
r_name=vals[0]['args'][0]; h=vals[10]; w=vals[11]
new={"op":"faq","output_idx":old['output_idx'],"args":[],"ranges":old['ranges'],
 "expr":{"op":"ifelse","args":[{"op":"<=","args":["m",10]}, ix(r_name,"k","b",{"op":"min","args":["m",10]}),
   {"op":"ifelse","args":[{"op":"==","args":["m",11]}, h, w]}]}}
print(json.dumps(old['ranges']), r_name, h, w)
if mode=='json':
    e['rhs']=new; json.dump(d,open(P,'w'),indent=1)
else:
    o=json.dumps(old,indent=2,ensure_ascii=False)
    # locate the text block: find the q_ms equation in the file text by re-serialising at its nesting
    lines=s.split('\n'); i=next(n for n,l in enumerate(lines) if l.strip()=='"lhs": "q_ms",')
    ind=len(lines[i])-len(lines[i].lstrip())
    assert lines[i+1].strip()=='"rhs": {'
    # find the end of rhs: matching closing brace at same indent
    k=i+2
    while not (lines[k].startswith(' '*ind+'}') and len(lines[k])-len(lines[k].lstrip())==ind): k+=1
    blk=json.loads('{'+'\n'.join(lines[i+1:k+1])+'}')
    assert blk['rhs']==old
    nt=json.dumps(new,indent=2,ensure_ascii=False).split('\n')
    nt=[' '*ind+'"rhs": '+nt[0]]+[' '*ind+x for x in nt[1:]]
    trail=lines[k][len(lines[k].rstrip(',')) :]
    nt[-1]+=trail
    lines[i+1:k+1]=nt
    s2='\n'.join(lines); json.loads(s2); open(P,'w').write(s2)
print('ok')
