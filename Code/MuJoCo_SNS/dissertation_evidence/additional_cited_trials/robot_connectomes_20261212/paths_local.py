from pathlib import Path
import sys,json,hashlib,os
sp=Path('D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal')
appdir=sp.parent/'connectome_app'
out=Path('D:/Users/Ben Bolen/Connectome_Editor_Projects/Robot_controllers')
out.mkdir(parents=True,exist_ok=True)
here=Path(__file__).parent
y7=Path('C:/Users/Ben Bolen/Dissertation_Handoff/Advisor_Scoring/Dec11_CAD_Stepping/y7')
origin=Path('D:/temp/cad_dec11_placement/runs/y7/executed_cad_source.json')
frozen=Path('D:/temp/biw2l_lumbar_campaign_dec10/cad/frozen_modules')
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,d):p.write_text(json.dumps(d,ensure_ascii=False,indent=2,default=lambda x:x.tolist() if hasattr(x,'tolist') else str(x),allow_nan=False),encoding='utf-8')
def checkpoint(s):
    with (out/'CHECKPOINT.md').open('a',encoding='utf-8') as f:f.write(s+'\n\n')
meta=read(y7/'joint/native_bpa.json')
xml=Path(meta['model_path'])

