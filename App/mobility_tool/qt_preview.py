"""Optional read-only comparison desktop. Does not load the main window or submit jobs."""
import sys
from pathlib import Path
from collections import Counter
import numpy as np
from PySide6 import QtCore as C, QtGui as G, QtWidgets as W
from . import scene3d as S, __version__
from .studio import COLORS

Qt=C.Qt

def read(path):
    path=Path(path)
    if path.suffix.lower()=='.cif':
        from .cell_edit import load
        return load(path)
    if path.suffix.lower()=='.xyz':
        from .gaussian_io import read_xyz
        from .viewer import bonds_for
        rows=read_xyz(path)
        if not rows or len(rows)!=int(path.read_text().split()[0]):raise ValueError('XYZ 原子数不符')
        sym=[r[0] for r in rows]
        x=np.array([r[1:] for r in rows])
        if not np.isfinite(x).all():raise ValueError('坐标无效')
        return dict(x=x,symbols=sym,bonds=bonds_for(sym,x),colors=dict(COLORS,C='#7395ab')),[]
    raise ValueError('请选择 CIF 或 XYZ')

class Paint(C.QThread):
    done=C.Signal(object)
    def __init__(self,params):
        super().__init__()
        self.params=params
    def run(self):
        try:
            im=S.software(*self.params).convert('RGB')
            result=G.QImage(im.tobytes(),im.width,im.height,im.width*3,G.QImage.Format_RGB888).copy()
        except Exception as e:result=str(e)
        self.done.emit(result)

class View(W.QWidget):
    def __init__(self,owner):
        super().__init__()
        self.owner=owner
        self.image=self.worker=self.scene=self.start=None
        self.pending=False
        self.timer=C.QTimer(self,singleShot=True)
        self.timer.timeout.connect(self.paint_scene)
        self.setMinimumSize(250,200)
        self.setCursor(Qt.OpenHandCursor)
        self.reset()
    def reset(self):
        self.yaw=self.pitch=0
        self.zoom=1.
        self.update_view()
    def update_view(self):
        self.pending=True
        self.timer.start(18)
    def paint_scene(self):
        if self.worker or self.scene is None:return
        self.pending=False
        self.scale=min(self.devicePixelRatioF(),2400/max(self.width(),self.height()))
        if self.start is not None:self.scale=min(self.scale,740/max(self.width(),self.height()))
        size=tuple(max(1,int(a*self.scale)) for a in (self.width(),self.height()))
        self.worker=Paint((self.scene,S.rotation(self.yaw,self.pitch)@self.base,size,self.zoom,(0,0),self.start is not None))
        self.worker.done.connect(self.receive)
        self.worker.finished.connect(self.finish)
        self.worker.start()
    @C.Slot(object)
    def receive(self,image):
        if isinstance(image,str):self.owner.log.appendPlainText(image)
        elif not self.pending or self.start is not None:
            self.image=image
            self.update()
    def finish(self):
        self.worker.deleteLater()
        self.worker=None
        if self.pending:self.timer.start(1)
    def paintEvent(self,e):
        p=G.QPainter(self)
        p.fillRect(self.rect(),Qt.white)
        if self.image:p.drawImage(self.rect(),self.image)
        p.end()
    def resizeEvent(self,e):self.update_view()
    def mousePressEvent(self,e):
        self.start=e.position()
        self.setCursor(Qt.ClosedHandCursor)
    def mouseMoveEvent(self,e):
        if self.start is None:return
        delta=e.position()-self.start
        self.start=e.position()
        self.yaw+=delta.x()*.5
        self.pitch+=delta.y()*.5
        self.update_view()
    def mouseReleaseEvent(self,e):
        self.start=None
        self.setCursor(Qt.OpenHandCursor)
        self.update_view()
    def wheelEvent(self,e):
        self.zoom=np.clip(self.zoom*1.15**(e.angleDelta().y()/120),.15,8)
        self.update_view()
    def mouseDoubleClickEvent(self,e):self.reset()

class Window(W.QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle('Mobilis   /   Qt 界面对照版   '+__version__)
        self.resize(1270,800)
        self.setDockNestingEnabled(True)
        self.view=View(self)
        self.setCentralWidget(self.view)
        self.tree=W.QTreeWidget()
        self.tree.setHeaderHidden(True)
        self.tree.setMinimumWidth(175)
        self.tree.setIndentation(14)
        self.tree.itemClicked.connect(self.choose)
        self.models={}
        self.log=W.QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(300)
        self.log.setMaximumHeight(175)
        tools=W.QWidget()
        layout=W.QVBoxLayout(tools)
        self.title=W.QLabel()
        self.title.setWordWrap(True)
        self.title.setObjectName('heading')
        self.desc=W.QLabel()
        self.desc.setWordWrap(True)
        self.desc.setTextFormat(Qt.PlainText)
        self.title.setTextFormat(Qt.PlainText)
        self.layers=W.QComboBox()
        self.layers.currentIndexChanged.connect(self.draw)
        self.atoms=W.QCheckBox('叠加分子骨架')
        self.atoms.setChecked(True)
        self.atoms.toggled.connect(self.draw)
        self.step=W.QSlider(Qt.Horizontal)
        self.step.valueChanged.connect(self.jump)
        self.caption=W.QLabel()
        for w in [self.title,self.desc,W.QLabel('显示图层'),self.layers,self.atoms,self.caption,self.step,W.QLabel('左键旋转  ·  滚轮缩放\n双击适配窗口')]:layout.addWidget(w)
        layout.addStretch()
        bar=self.addToolBar('研究')
        bar.setMovable(False)
        bar.setObjectName("mainToolbar")
        bar.setContextMenuPolicy(Qt.PreventContextMenu)
        brand=W.QLabel('   MOBILIS    /    Qt   ')
        bar.addWidget(brand)
        for text,fn in [('打开结构',self.open),('适配窗口',self.view.reset),('导出 PNG',self.save),('恢复布局',self.reset)]:
            bar.addAction(text,fn)
        self.full=bar.addAction('全屏  F11',self.fullscreen)
        self.full.setShortcut('F11')
        G.QShortcut(G.QKeySequence('Esc'),self,activated=lambda:self.fullscreen() if self.isFullScreen() else None)
        panels=W.QToolButton()
        panels.setText('面板')
        panels.setPopupMode(W.QToolButton.InstantPopup)
        menu=W.QMenu(panels)
        panels.setMenu(menu)
        bar.addWidget(panels)
        self.docks=[]
        for i,(name,widget,side) in enumerate([('项目',self.tree,Qt.LeftDockWidgetArea),('结构工具',tools,Qt.RightDockWidgetArea),('日志',self.log,Qt.BottomDockWidgetArea)]):
            dock=W.QDockWidget(name,self)
            dock.setObjectName('panel'+str(i))
            dock.setWidget(widget)
            self.addDockWidget(side,dock)
            menu.addAction(dock.toggleViewAction())
            self.docks.append(dock)
        self.resizeDocks(self.docks[:2],[220,230],Qt.Horizontal)
        self.resizeDocks([self.docks[2]],[105],Qt.Vertical)
        self.initial=self.saveState()
        self.statusBar().showMessage('只读对照版    /    本地查看与出图    ·    计算请使用主程序')
        self.setStyleSheet("""
        QMainWindow,QWidget{background:#f2f6f8;color:#18364b;font-size:14px}
        QToolBar,QToolBar QLabel,QToolBar QToolButton{background:#12334a;color:white;padding:7px;border:none}
        QToolBar QToolButton:hover{background:#27647c}
        QDockWidget::title{background:#dae7ed;padding:8px;font-weight:bold}
        QComboBox,QTreeWidget,QPlainTextEdit{background:white;border:1px solid #dbe5ec;padding:5px}
        QTreeWidget::item{padding:8px 2px} QTreeWidget::item:selected{background:#dbf1ef;color:#00635f}
        QLabel#heading{font-weight:bold;color:#087977;font-size:17px}
        QStatusBar{padding:4px} QMenu::item:selected{background:#c2e5e8}
        """)
        self.examples=W.QTreeWidgetItem(self.tree,['三维示例'])
        self.files=W.QTreeWidgetItem(self.tree,['本次打开'])
        for key,title in [('network','并五苯 · 输运网络'),('orbitals','甲酰胺 · 前线轨道')]:
            item=W.QTreeWidgetItem(self.examples,[title])
            item.setData(0,Qt.UserRole,key)
            self.models[key]=S.example(key)
        self.tree.expandAll()
        self.choose(self.examples.child(0))
    def fullscreen(self):
        if self.isFullScreen():
            if self.was_max:self.showMaximized()
            else:self.showNormal()
            self.full.setText('全屏  F11')
        else:
            self.was_max=self.isMaximized()
            self.showFullScreen()
            self.full.setText('退出全屏  F11')
    def reset(self):
        self.restoreState(self.initial)
        for dock in self.docks:dock.show()
    def open(self):
        f,_=W.QFileDialog.getOpenFileName(self,'打开结构','','Structures (*.cif *.xyz *.CIF *.XYZ)')
        if not f:return
        try:
            data,warnings=read(f)
            self.models[f]=data
            item=W.QTreeWidgetItem(self.files,[Path(f).name])
            item.setData(0,Qt.UserRole,f)
            item.setToolTip(0,f)
            self.files.setExpanded(True)
            self.choose(item)
            for line in warnings:self.log.appendPlainText(str(line))
        except Exception as e:W.QMessageBox.warning(self,'Mobilis',str(e))
    def choose(self,item,*args):
        key=item.data(0,Qt.UserRole)
        if not key:return
        self.tree.setCurrentItem(item)
        self.data=d=self.models[key]
        self.view.image=None
        self.title.setText(item.text(0))
        self.desc.setText(str(len(d['symbols']))+' 个原子\n'+'   '.join(k+str(v) for k,v in Counter(d['symbols']).items()))
        self.layers.blockSignals(True)
        self.layers.clear()
        self.layers.addItem('分子结构','structure')
        if 'network' in d:self.layers.addItem('输运网络','network')
        for mesh in d.get('meshes',[]):self.layers.addItem(mesh['name'],mesh['name'])
        self.layers.setCurrentIndex(max(0,self.layers.findData('HOMO' if key=='orbitals' else 'network')))
        self.layers.blockSignals(False)
        self.log.appendPlainText('打开    '+item.text(0))
        if key=='network':self.log.appendPlainText('绿色为耦合强度，橙色为示例路径。示例数据未经标定。')
        self.draw()
    def draw(self,*args):
        layer=self.layers.currentData()
        self.atoms.setEnabled(layer!='structure')
        network=layer=='network'
        self.step.setVisible(network)
        self.caption.setVisible(network)
        self.step.blockSignals(True)
        self.step.setRange(0,len(self.data['network']['track'])-1 if network else 0)
        self.step.setValue(min(3,self.step.maximum()))
        self.step.blockSignals(False)
        self.caption.setText('示例跳跃步    '+str(self.step.value()))
        self.view.scene=S.geometry(self.data,layer,self.step.value(),self.atoms.isChecked())
        self.view.base=S.front(self.view.scene)
        self.view.reset()
        self.log.appendPlainText('图层    '+self.layers.currentText())
    def jump(self,n):
        self.caption.setText('示例跳跃步    '+str(n))
        self.view.scene=S.geometry(self.data,'network',n,self.atoms.isChecked())
        self.view.update_view()
    def save(self):
        v=self.view
        path,_=W.QFileDialog.getSaveFileName(self,'导出','Mobilis.png','PNG (*.png)')
        if path:
            try:
                S.software(v.scene,S.rotation(v.yaw,v.pitch)@v.base,(v.width(),v.height()),v.zoom).save(path,format='PNG')
                self.log.appendPlainText('已保存    '+path)
            except Exception as e:W.QMessageBox.warning(self,'PNG',str(e))
    def closeEvent(self,event):
        self.view.timer.stop()
        if self.view.worker:self.view.worker.wait()
        super().closeEvent(event)

if __name__=='__main__':
    app=W.QApplication(sys.argv)
    app.setStyle('Fusion')
    win=Window()
    win.show()
    sys.exit(app.exec())
