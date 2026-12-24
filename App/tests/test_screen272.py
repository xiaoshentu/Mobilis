"""Window state and menu checks without a physical display."""
from pathlib import Path
import sys
from unittest.mock import Mock, patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mobility_tool import gui, gui_screen, gui_guide, gui_cases, gui_bench, gui_run, gui_extras, gui_domains, i18n
from mobility_tool.gui_screen import ScreenWindow

def test_switch():
    for kind in (gui.FunctionWindow,gui.CommandDialog,gui.ModuleOverview,gui.RunDialog,
                 gui_guide.GuideWindow,gui_guide.FAQWindow,gui_cases.CaseWindow,gui_bench.DiagnoseDialog,
                 gui_run.RunProgramDialog,gui_extras.NewsWindow,gui_extras.FigurePanelWindow,gui_extras.SearchWindow):
        assert issubclass(kind,ScreenWindow)
    for prior in ('normal','zoomed'):
        for lang in ('zh','en'):
            with patch.object(i18n,'LANG',lang), patch.object(gui_screen.tk.Toplevel,'withdraw') as hide:
                w=object.__new__(gui_extras.SearchWindow)
                w._screen_button=Mock()
                w.state=Mock(return_value=prior)
                w.geometry=Mock(return_value='920x500+19+80')
                w.attributes=Mock()
                w.update_idletasks=Mock()
                w.toggle_screen()
                w.attributes.assert_called_with('-fullscreen',True)
                assert w.escape_screen(True)=='break'
                hide.assert_not_called()
                w.attributes.assert_called_with('-fullscreen',False)
                if prior=='normal':w.geometry.assert_called_with('920x500+19+80')
                else:w.state.assert_called_with('zoomed')
                w.toggle_screen()
                w.withdraw()
                hide.assert_called_once()
                assert w._screen_restore is None
    assert gui_domains.tier_of('tadf')=='main' and not gui_domains.tier_mark('tadf')
if __name__=='__main__':
    test_switch()
    print('PASS 12 window classes, normal/zoomed restore, Escape, hide, menu tiers')
