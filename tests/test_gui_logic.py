from molecular_jigsaw.model import EduModel
from molecular_jigsaw.gui_logic import AssemblySession

def test_assembly():
    s=AssemblySession(EduModel.builtin('vamp2'))
    assert not s.add('Complexin')[0]
    assert s.add('SNAP25')[0]
    assert not s.add('SNAP25')[0]
    s.undo(); assert len(s.order)==1
    s.reset(); assert s.order==[s.nucleus]
