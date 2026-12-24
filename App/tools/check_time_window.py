"""Run both film dialogs on a desktop, preserving the user's settings."""
import sys,os,tempfile
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mobility_tool import gui, gui_extras

with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ,MOBILIS_RESULTS=tmp),patch.object(gui,'save_config',lambda *a,**kw:None):
    app=gui.App()
    app.sync=True
    try:
        for cmd,fig in [('film-time','persistence.png'),('film-tail','diagnosis.png')]:
            w=app.open_command(cmd)
            app.update()
            gui_extras.tail_demo(w)
            w.run()
            app.update()
            assert (Path(w.rundir)/fig).is_file() and w.images and w.plot is not None
            assert str(w.folder_btn['state'])=='normal'
            print('PASS',cmd,fig)
            w.withdraw()
    finally:
        app.destroy()
