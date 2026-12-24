"""Shared full-screen controls for independent task windows."""
import tkinter as tk
from tkinter import ttk
from . import i18n


def stop_timers(widget, everything=False):
    """Cancel the pending timers of a widget and its children, or of the whole interpreter, before it is destroyed.

    A timer that outlives its widget calls a deleted command, and Tk prints "invalid command name" to the console.
    """
    owned, stack = set(), [widget]
    while stack:
        w = stack.pop()
        owned.update(getattr(w, "_tclCommands", None) or ())
        stack.extend(w.children.values())
    try:
        for job in widget.tk.splitlist(widget.tk.call("after", "info")):
            script = str(widget.tk.call("after", "info", job))
            if everything or any(name in script for name in owned):
                widget.tk.call("after", "cancel", job)
    except tk.TclError:
        pass


class ScreenWindow(tk.Toplevel):
    _screen_restore = None

    def destroy(self):
        stop_timers(self)
        super().destroy()

    def screen_control(self, parent=None, close_on_escape=False):
        if parent is None:
            parent = ttk.Frame(self, padding=(10, 4))
            parent.pack(fill="x")
            ttk.Label(parent, text=self.title()).pack(side="left")
        self._screen_button = ttk.Button(parent, command=self.toggle_screen)
        self._screen_button.pack(side="right", padx=(8, 0))
        self._screen_label()
        self.bind("<F11>", self.toggle_screen)
        self.bind("<Escape>", lambda event: self.escape_screen(close_on_escape))

    def _screen_label(self):
        if self._screen_restore is None:
            text = "Full screen" if i18n.LANG == "en" else "全屏"
        else:
            text = "Exit full screen" if i18n.LANG == "en" else "退出全屏"
        self._screen_button.configure(text=text+"  F11")

    def toggle_screen(self, event=None):
        if self._screen_restore is None:
            self.update_idletasks()
            state = self.state(), self.geometry()
            self.attributes("-fullscreen", True)
            self._screen_restore = state
        else:
            previous, bounds = self._screen_restore
            self.attributes("-fullscreen", False)
            self._screen_restore = None
            if previous == "zoomed":
                self.state("zoomed")
            elif previous == "normal":
                self.geometry(bounds)
        self._screen_label()
        return "break"

    def escape_screen(self, close=False):
        if self._screen_restore is not None:
            return self.toggle_screen()
        if close:
            self.withdraw()
            return "break"

    def withdraw(self):
        if self._screen_restore is not None:
            self.toggle_screen()
        return super().withdraw()
