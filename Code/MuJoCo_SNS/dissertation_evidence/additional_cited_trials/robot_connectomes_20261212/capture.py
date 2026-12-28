from paths_local import *
os.environ['QT_QPA_PLATFORM']='offscreen'
os.environ['QTWEBENGINE_CHROMIUM_FLAGS']='--disable-gpu'
os.environ['QT_OPENGL']='software'
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QTimer,QUrl
from PySide6.QtWebEngineWidgets import QWebEngineView
import cards
a=QApplication([])
v=QWebEngineView()
v.resize(1640,1580)
v.show()
keys=list(cards.keys)
def snap(h):
 assert h and h<1550
 print(key,h)
 pix=v.grab().copy(0,0,1640,h)
 assert pix.save(str(out/(key+'.png')))
 if keys:load()
 else:a.exit(0)
def load():
 global key
 key=keys.pop(0)
 v.load(QUrl.fromLocalFile(str(out/(key+'.html'))))
def capture(ok):
 assert ok
 QTimer.singleShot(600,lambda:v.page().runJavaScript("Math.ceil(document.querySelector('main').getBoundingClientRect().height)",snap))
v.loadFinished.connect(capture)
load()
QTimer.singleShot(30000,lambda:a.exit(1))
sys.exit(a.exec())

