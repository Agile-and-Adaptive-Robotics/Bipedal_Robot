from paths_local import *
from layout import verify
os.environ['QT_QPA_PLATFORM']='offscreen'
os.environ['QTWEBENGINE_CHROMIUM_FLAGS']='--disable-gpu'
os.environ['QT_OPENGL']='software'
from app import Window,QApplication,QFileDialog,QTimer
import traceback
from xml.etree import ElementTree as ET
from PySide6.QtCore import qVersion
key=sys.argv[1]
prj=out/(key+'.sns.json')
app=QApplication([])
w=Window(str(prj))
w.resize(1850,1050);w.show()
dest=out/'editor_exports';dest.mkdir(exist_ok=True)
destinations=[dest/(key+i+'.svg') for i in ['','_RG','_PF']]
sent=[]
def pick(*a,**kw):
 path=destinations[len(sent)]
 sent.append(path)
 return str(path),'SVG (*.svg)'
QFileDialog.getSaveFileName=pick
def end(ok):
 w.allow_close=True
 w.close()
 app.exit(0 if ok else 1)
def run():
 w.page.runJavaScript("typeof desktopBridge!=='undefined' && !!desktopBridge && nodes.some(n=>n.id==='RG_Right') && !ctxStack.length",ready)
def ready(value):
 if not value: QTimer.singleShot(200,run);return
 w.page.runJavaScript("JSON.stringify(modelSpec())",check)
def check(raw):
 try:
  stats=verify(json.loads(raw),key)
  print('Qt',qVersion(),'verified in editor',stats,flush=True)
  save(here/(key+'_check.json'),dict(qt=qVersion(),**stats,project_sha256=digest(prj)))
  render(0)
 except Exception:traceback.print_exc();end(False)
def render(i):
 js=["","enterSub(nodes.find(n=>n.id==='RG_Right'));","exitSub();enterSub(nodes.find(n=>n.id==='PF_Right'));"][i]
 w.page.runJavaScript(js+"clearSel();redrawEdges();document.getElementById('dSvg').click();nodes.map(n=>n.label).join(' / ')",lambda r:print(str(r)[:95],flush=True))
 QTimer.singleShot(350,lambda:finish(i))
def finish(i):
 if len(sent)<=i:QTimer.singleShot(150,lambda:finish(i));return
 try:
  e=ET.parse(sent[i]).getroot()
  print(sent[i].name,e.get('viewBox'))
  assert len(e.findall(".//{*}g[@class='node']"))==[15,4,6][i]
  if i<2:render(i+1);return
  checkpoint('Opened '+key+' in Connectome Editor, checked the graph returned by the editor against the compiled data, and exported the bilateral, right RG, and right PF drawings with its SVG command.')
  end(True)
 except Exception:traceback.print_exc();end(False)
QTimer.singleShot(40000,lambda:end(False))
QTimer.singleShot(550,run)
sys.exit(app.exec())

