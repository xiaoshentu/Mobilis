"""Desktop test of the three actual experiment dialogs."""
import sys,os,tempfile
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mobility_tool import gui,gui_extras

with tempfile.TemporaryDirectory() as tmp,patch.dict(os.environ,MOBILIS_RESULTS=tmp),patch.object(gui,'save_config',lambda *a,**kw:None):
    app=gui.App()
    app.sync=True
    try:
        for cmd,file in [('exp-db','mobility.sqlite'),('exp-freeze','frozen.json'),('exp-validate','validation.png')]:
            w=app.open_command(cmd)
            app.update()
            gui_extras.experiment_inputs(w)
            w.run()
            app.update()
            assert (Path(w.rundir)/file).is_file()
            assert str(w.folder_btn['state'])=='normal'
            if cmd=='exp-validate':
                assert w.images and w.plot is not None
            print('PASS',cmd,file)
            w.withdraw()
    finally:
        app.destroy()
