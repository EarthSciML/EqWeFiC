"""Copy a plan directory and point its output sinks at another directory: retarget_plan.py <plan> <copy> <out dir>.

The XLA run integrates the same plan as the native tape run (`esm run --compiler xla` changes how each operator's
right-hand side is evaluated, not the plan), but writes its own output. Each sink keeps its file name; states.json
records the plan's new hash, which `esm run` checks."""
import hashlib
import json
import os
import shutil
import sys

src, dst, out = (os.path.abspath(a) for a in sys.argv[1:4])
if os.path.exists(dst):
    shutil.rmtree(dst)
shutil.copytree(src, dst)
path = os.path.join(dst, 'plan.json')
with open(path) as f:
    plan = json.load(f)
for sink in plan['output']['sinks']:
    sink['path'] = os.path.join(out, os.path.basename(sink['path']))
with open(path, 'w') as f:
    json.dump(plan, f)
states = os.path.join(dst, 'states.json')
with open(states) as f:
    s = json.load(f)
with open(path, 'rb') as f:
    s['plan_sha256'] = hashlib.sha256(f.read()).hexdigest()
with open(states, 'w') as f:
    json.dump(s, f, indent=2)
