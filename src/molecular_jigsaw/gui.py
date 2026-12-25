"""Optional Qt desktop interface. Heavy calculations run in a separate process."""
import sys, os, math
from pathlib import Path
from .model import EduModel, builtin_names
from .gui_logic import AssemblySession


def main():
    try:
        from PySide6 import QtCore as C, QtGui as G, QtWidgets as W
    except ImportError:
        print('Install the optional GUI: python -m pip install ".[gui,structure]"', file=sys.stderr)
        return 2

    class Window(W.QWidget):
        def __init__(self):
            super().__init__(); self.setWindowTitle('Molecular Jigsaw Education • 1.1 preview'); self.resize(1000, 780)
            root = W.QVBoxLayout(self)
            title = W.QLabel('Molecular Jigsaw Education'); title.setStyleSheet('font-size: 26px; font-weight: bold; color: #167d80'); root.addWidget(title)
            root.addWidget(W.QLabel('Explore  ·  Build  ·  Investigate  ·  Design  ·  Teach'))
            self.models = W.QComboBox(); self.models.addItems(builtin_names()); self.models.setCurrentText('haemoglobin'); root.addWidget(self.models)
            self.tabs = W.QTabWidget(); root.addWidget(self.tabs, 1)
            self.explore = W.QTextBrowser(); self.tabs.addTab(self.explore, 'Explore')
            build = W.QWidget(); b = W.QVBoxLayout(build); self.scene = W.QGraphicsScene(); self.view = W.QGraphicsView(self.scene); b.addWidget(self.view, 1)
            self.piece = W.QComboBox(); b.addWidget(self.piece)
            for label, fn in [('Add selected piece', self.add), ('Undo', self.undo), ('Reset', self.reset)]:
                btn = W.QPushButton(label); btn.clicked.connect(fn); b.addWidget(btn)
            self.feedback = W.QLabel(); self.feedback.setWordWrap(True); b.addWidget(self.feedback); self.tabs.addTab(build, 'Build')
            inv = W.QWidget(); v = W.QVBoxLayout(inv)
            self.hyp = W.QComboBox(); from .hypotheses import builtin_sets
            self.hyp.addItems(list(builtin_sets())); v.addWidget(self.hyp)
            for label, fn in [('Compute exact answers', lambda: self.run(['answers', self.models.currentText()])), ('Compare hypotheses', lambda: self.export(['hypotheses', self.hyp.currentText()])), ('Export assembly flow', lambda: self.pdf('flow')), ('Export spectrum', lambda: self.pdf('spectrum'))]:
                btn = W.QPushButton(label); btn.clicked.connect(fn); v.addWidget(btn)
            v.addStretch(); self.tabs.addTab(inv, 'Investigate')
            design = W.QWidget(); d = W.QVBoxLayout(design)
            for label, cmd in [('Import PDB / mmCIF', 'from-structure'), ('Import interface CSV', 'from-table')]:
                btn = W.QPushButton(label); btn.clicked.connect(lambda checked=False, c=cmd: self.import_file(c)); d.addWidget(btn)
            d.addWidget(W.QLabel('Imported model files can be edited to add evidence-based rules.')); d.addStretch(); self.tabs.addTab(design, 'Design')
            teach = W.QWidget(); t = W.QFormLayout(teach); self.stage = W.QComboBox(); self.stage.addItems(['1','2','3','4']); self.stage.setCurrentText('4'); t.addRow('Teaching stage', self.stage)
            self.access = W.QCheckBox('Braille and accessible materials'); self.solid = W.QCheckBox('3D printing'); t.addRow(self.access); t.addRow(self.solid)
            btn = W.QPushButton('Generate teaching pack'); btn.clicked.connect(self.pack); t.addRow(btn); self.tabs.addTab(teach, 'Teach')
            self.log = W.QPlainTextEdit(); self.log.setReadOnly(True); self.log.setMaximumHeight(160); root.addWidget(self.log)
            self.proc = C.QProcess(self); self.proc.setProcessChannelMode(C.QProcess.ProcessChannelMode.MergedChannels); self.proc.readyReadStandardOutput.connect(self.read); self.proc.finished.connect(self.finished); self.proc.errorOccurred.connect(lambda _: self.log.appendPlainText(self.proc.errorString()))
            self.models.currentTextChanged.connect(self.load); self.load()
        def load(self):
            m = EduModel.load(self.models.currentText()); self.session = AssemblySession(m)
            self.explore.setPlainText(m.title+'\n\n'+m.background+'\n\nPieces: '+', '.join(m.names)+'\n\nInterfaces:\n'+'\n'.join(a+' — '+b for a,b in m.interfaces)+'\n\nModel limitations:\n'+'\n'.join(m.left_out)); self.feedback.setText('Start from '+self.session.nucleus); self.draw()
        def draw(self):
            self.scene.clear(); m=self.session.model; n=len(m.names); pos={name:(220+170*math.cos(2*math.pi*i/n),220+170*math.sin(2*math.pi*i/n)) for i,name in enumerate(m.names)}
            for a,b in m.interfaces:
                self.scene.addLine(*pos[a],*pos[b],G.QPen(G.QColor('#8798a8'),2))
            for name,(x,y) in pos.items():
                active=name in self.session.order; self.scene.addEllipse(x-18,y-18,36,36,G.QPen(G.QColor('#167d80')),G.QBrush(G.QColor('#167d80' if active else '#dce8e8'))); item=self.scene.addText(name); item.setPos(x-item.boundingRect().width()/2,y+20)
            self.scene.setSceneRect(self.scene.itemsBoundingRect().adjusted(-10,-10,10,10)); self.view.fitInView(self.scene.sceneRect(),C.Qt.AspectRatioMode.KeepAspectRatio)
            self.piece.clear(); self.piece.addItems([x for x in m.names if x not in self.session.order])
        def add(self):
            ok,msg=self.session.add(self.piece.currentText()); self.feedback.setText(msg); self.draw()
        def undo(self): self.session.undo(); self.draw(); self.feedback.setText('Last step undone.')
        def reset(self): self.session.reset(); self.draw(); self.feedback.setText('Assembly reset.')
        def run(self,args):
            if self.proc.state()!=C.QProcess.ProcessState.NotRunning: self.log.appendPlainText('Wait for the current task.'); return
            self.log.clear(); self.log.appendPlainText('Running: '+ ' '.join(args)); env=C.QProcessEnvironment.systemEnvironment(); env.insert('MPLBACKEND','Agg'); self.proc.setProcessEnvironment(env); self.proc.start(sys.executable,['-m','molecular_jigsaw',*args])
        def read(self): self.log.moveCursor(G.QTextCursor.MoveOperation.End); self.log.insertPlainText(bytes(self.proc.readAllStandardOutput()).decode('utf-8',errors='replace'))
        def finished(self,code,status): self.read(); self.log.appendPlainText('Finished successfully.' if code==0 and status==C.QProcess.ExitStatus.NormalExit else f'Failed (exit {code}).')
        def export(self,args,flags=()):
            out=W.QFileDialog.getExistingDirectory(self,'Choose output folder');
            if out: self.run([*args,out,*flags])
        def pdf(self,cmd):
            out,_=W.QFileDialog.getSaveFileName(self,'Save PDF',cmd+'.pdf','PDF (*.pdf)');
            if out: self.run([cmd,self.models.currentText(),out])
        def import_file(self,cmd):
            f,_=W.QFileDialog.getOpenFileName(self,'Select input file');
            if f: self.export([cmd,f])
        def pack(self): self.export(['pack',self.models.currentText()],['--stage',self.stage.currentText()]+(['--accessible'] if self.access.isChecked() else [])+(['--solid'] if self.solid.isChecked() else []))
        def closeEvent(self,event):
            if self.proc.state()!=C.QProcess.ProcessState.NotRunning: self.log.appendPlainText('Wait for the current task before closing.'); event.ignore()
            else: event.accept()
    app=W.QApplication(sys.argv); window=Window(); window.show(); return app.exec()

if __name__=='__main__': sys.exit(main())
