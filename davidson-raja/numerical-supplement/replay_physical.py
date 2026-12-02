from fractions import Fraction as F
from pathlib import Path
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'work'))
from hard_energy import certify
def read(name):return json.loads((Path(__file__).resolve().parent/name).read_bytes())
p=read('three/prime-input.json');v=read('three/physical.json');g=p['grid']
x=certify(3,[(F(a,g),F(b,g)) for a,b in p['windows']],F(p['d'],g),v['terms'],F(v['beta']))
print(json.dumps(x,indent=2))
