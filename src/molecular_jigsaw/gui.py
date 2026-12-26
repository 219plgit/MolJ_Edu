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
            super().__init__(); self.setWindowTitle('Molecular Jigsaw Education • 1.2'); self.resize(1000, 780)
            root = W.QVBoxLayout(self)
            title = W.QLabel('Molecular Jigsaw Education'); title.setStyleSheet('font-size: 26px; font-weight: bold; color: #167d80'); root.addWidget(title)
            root.addWidget(W.QLabel('Explore  ·  Build  ·  Investigate  ·  Probability  ·  Design  ·  Teach'))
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
            prob = W.QWidget(); pr = W.QFormLayout(prob)
            info = W.QLabel('Compare binding orders using illustrative weights or condition-matched, classified measurement counts.'); info.setWordWrap(True); pr.addRow(info)
            self.prob_a = W.QComboBox(); self.prob_b = W.QComboBox()
            self.prob_policy = W.QComboBox(); self.prob_policy.addItems(['next','complete'])
            self.prob_wa = W.QLineEdit('1'); self.prob_wb = W.QLineEdit('1')
            pr.addRow('First partner',self.prob_a); pr.addRow('Second partner',self.prob_b)
            pr.addRow('Sampling policy',self.prob_policy)
            pr.addRow('First partner weight (next only)',self.prob_wa); pr.addRow('Second partner weight (next only)',self.prob_wb)
            for label, fn in [('Calculate outcome probabilities',lambda: self.probability(False)),('Export accessible probability pack',lambda: self.probability(True))]:
                btn=W.QPushButton(label); btn.clicked.connect(fn); pr.addRow(btn)
            self.evidence_condition=W.QLineEdit(); self.evidence_condition.setPlaceholderText('Exact condition label in the CSV')
            self.evidence_prior=W.QComboBox(); self.evidence_prior.addItems(['fixed','prior'])
            pr.addRow('Evidence condition',self.evidence_condition); pr.addRow('Unmeasured branches',self.evidence_prior)
            btn=W.QPushButton('Import evidence CSV and compare sources'); btn.clicked.connect(self.evidence); pr.addRow(btn)
            self.prob_result=W.QTextBrowser(); self.prob_result.setPlainText('Select two partners and calculate to see their competing order probabilities.'); pr.addRow(self.prob_result)
            self.tabs.addTab(prob,'Probability')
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
            names=[n for n in m.names if n!=m.nucleus]
            self.prob_a.clear(); self.prob_b.clear(); self.prob_a.addItems(names); self.prob_b.addItems(names)
            if len(names)>1: self.prob_b.setCurrentIndex(1)
            if m.name=='vamp2': self.prob_a.setCurrentText('SNAP25'); self.prob_b.setCurrentText('Synaptophysin')
        def probability(self,export):
            a,b=self.prob_a.currentText(),self.prob_b.currentText()
            args=['assembly-probability',self.models.currentText(),'--pair',a,b,'--policy',self.prob_policy.currentText()]
            if self.prob_policy.currentText()=='next':
                for name,field in [(a,self.prob_wa),(b,self.prob_wb)]:
                    if field.text().strip()!='1': args+=['--weight',name+'='+field.text().strip()]
            if export:
                out=W.QFileDialog.getExistingDirectory(self,'Choose probability pack folder')
                if not out: return
                args+=['--out',out]
            self.run(args)
        def evidence(self):
            path,_=W.QFileDialog.getOpenFileName(self,'Select classified measurement-count CSV','','CSV (*.csv)')
            if not path: return
            condition=self.evidence_condition.text().strip()
            if not condition:
                W.QMessageBox.warning(self,'Evidence condition','Enter the exact condition label from the CSV first.'); return
            out=W.QFileDialog.getExistingDirectory(self,'Choose evidence report folder (Cancel to view only)')
            self.run_evidence(path,condition,out)
        def run_evidence(self,path,condition,out=None):
            args=['evidence-probability',self.models.currentText(),path,'--pair',self.prob_a.currentText(),self.prob_b.currentText(),
                  '--condition',condition,'--unmeasured',self.evidence_prior.currentText()]
            if out: args+=['--out',out]
            self.run(args)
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
            self._probability_run=bool(args and args[0] in ('assembly-probability','evidence-probability')); self.log.clear(); self.log.appendPlainText('Running: '+ ' '.join(args)); env=C.QProcessEnvironment.systemEnvironment(); env.insert('MPLBACKEND','Agg'); self.proc.setProcessEnvironment(env); self.proc.start(sys.executable,['-m','molecular_jigsaw',*args])
        def read(self): self.log.moveCursor(G.QTextCursor.MoveOperation.End); self.log.insertPlainText(bytes(self.proc.readAllStandardOutput()).decode('utf-8',errors='replace'))
        def finished(self,code,status):
            self.read()
            ok=code==0 and status==C.QProcess.ExitStatus.NormalExit
            if getattr(self,'_probability_run',False):
                if ok:
                    try:
                        import json
                        from fractions import Fraction
                        from html import escape
                        raw=self.log.toPlainText(); raw=raw[raw.index('{'):raw.rindex('}')+1]
                        data=json.loads(raw)
                        if 'pooled' in data:
                            lines=[f"<h2>{escape(data['model'])}: evidence integration</h2>",
                                   f"<p>{escape(data['condition'])} | {escape(data['data_kind'])} data</p>",
                                   "<h3>Outcome probabilities (95% credible interval)</h3>"]
                            summaries=[('Prior',data['reference']),*data['source_only'].items(),('Integrated',data['pooled'])]
                            for label,summary in summaries:
                                lines.append(f"<p><b>{escape(label)}</b><br>")
                                for o,v in summary['outcomes'].items():
                                    lo,hi=summary['credible_95'][o]
                                    lines.append(f"{escape(o)}: {100*v:.1f}% ({100*lo:.1f}–{100*hi:.1f}%)<br>")
                                lines.append("</p>")
                            lines.append("<h3>Evidence-source Shapley (percentage points)</h3>")
                            for source,vs in data['shapley'].items():
                                detail='; '.join(f"{escape(o)}: {100*v:+.2f}" for o,v in vs.items())
                                lines.append(f"<p>{escape(source)}: {detail}</p>")
                            if data['nonoverlap_flags']:
                                lines.append("<p><b>Review disagreement:</b> source-only credible intervals do not overlap for at least one shared-state outcome. Pooling assumes the same mechanism.</p>")
                            lines.append("<p>Intervals are conditional on specified calibration and assembly rules.</p>")
                            self.prob_result.setHtml(''.join(lines))
                            self.log.appendPlainText('Finished successfully.')
                            return
                        lines=[f"<h2>{escape(data['model'])}: competing assembly outcomes</h2>",
                               f"<p>{data['complete_orders']} legal complete binding orders; {data['reachable_states']} reachable partial complexes. Policy: {escape(data['policy'])}.</p>",
                               "<h3>Outcome probabilities</h3><ul>"]
                        for o,v in data['outcomes'].items():
                            f=Fraction(v); lines.append(f"<li>{escape(o)}: <b>{100*float(f):.2f}%</b> ({f})</li>")
                        lines.append("</ul><h3>First binding event</h3><ul>")
                        for o,v in data['first_event'].items():
                            f=Fraction(v); lines.append(f"<li>{escape(o)}: {100*float(f):.2f}% ({f})</li>")
                        lines.append("</ul>")
                        if 'attribution' in data:
                            lines.append("<h3>Shapley changes (percentage points)</h3><ul>")
                            for name,vals in data['attribution']['shapley'].items():
                                detail='; '.join(f"{escape(o)}: {100*float(Fraction(v)):+.2f}" for o,v in vals.items())
                                lines.append(f"<li>{escape(name)}: {detail}</li>")
                            lines.append("</ul>")
                        lines.append("<p>Illustrative probabilities, not measured molecular kinetics.</p>")
                        self.prob_result.setHtml(''.join(lines))
                    except (ValueError,KeyError,TypeError):
                        self.prob_result.setPlainText('See calculation output below.')
                else: self.prob_result.setPlainText('Calculation failed; see the log below.')
            self.log.appendPlainText('Finished successfully.' if ok else f'Failed (exit {code}).')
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
