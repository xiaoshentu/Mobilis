"""Task-first launch page. No project creation or calculations at startup."""
from pathlib import Path
import tkinter as tk
from tkinter import ttk
from .theme import px,tint as _
from .gui_workbench import tr

class Start(tk.Frame):
    def __init__(self,app):
        super().__init__(app,bg=_('#edf3f7'))
        self.app=app
        from .gui import safe
        guard=safe(app)
        self.area=area=tk.Frame(self,bg=_('white'),highlightthickness=1,highlightbackground=_('#d9e4ea'))
        area.place(relx=.5,rely=.48,anchor='center',relwidth=.91,relheight=.88)
        left=tk.Frame(area,bg=_('#133248'),padx=px(23),pady=px(20))
        left.place(relwidth=.34,relheight=1)
        right=tk.Frame(area,bg=_('white'),padx=px(26),pady=px(18))
        right.place(relx=.34,relwidth=.66,relheight=1)
        family=app.ui if isinstance(app.ui,str) else 'Segoe UI'
        def text(box,s,size,fg,bold=False):
            lab=tk.Label(box,text=s,bg=box['bg'],fg=fg,font=(family,size,'bold' if bold else 'normal'),anchor='w')
            lab.pack(fill='x',pady=(0,px(6)))
        def link(box,label,action,dark=False):
            bg,fg,active=(_('#21465d'),_('#f1fafc'),_('#275c72')) if dark else (_('#eef5f8'),_('#153d53'),_('#d9eaf1'))
            b=tk.Button(box,text=label,command=guard(action),bd=0,anchor='w',relief='flat',cursor='hand2',
                        bg=bg,fg=fg,activebackground=active,activeforeground=fg,highlightthickness=0,
                        padx=px(12),pady=px(8),font=(family,11,'bold'))
            b.pack(fill='x',pady=(0,px(6)))
            b.bind('<Enter>',lambda e:b.configure(bg=active))
            b.bind('<Leave>',lambda e:b.configure(bg=bg))
        text(left,'Mobilis',24,_('#fff'),True)
        text(left,tr('分子与材料计算','Molecular materials'),11,_('#b9dbe9'))
        tk.Frame(left,bg=_('#37586b'),height=1).pack(fill='x',pady=px(12))
        text(left,tr('快速示例','Quick examples'),10,_('#72ddcb'),True)
        link(left,tr('并五苯  ·  输运网络','Pentacene network'),lambda:app.studio().demo('network'),True)
        link(left,tr('甲酰胺  ·  HOMO / LUMO','Formamide orbitals'),lambda:app.studio().demo('orbitals'),True)
        link(left,tr('mCP 薄膜  ·  与实验对比','mCP film vs experiment'),app.open_cases,True)
        link(left,tr('自由连线工作流','Flow canvas'),lambda:app.section(5),True)
        link(left,tr('使用指南','Guided tour'),app.open_guide,True)
        text(right,tr('开始研究','Get started'),18,_('#123249'),True)
        link(right,tr('打开结构文件     CIF · XYZ · GJF · FCHK','Open structure     CIF · XYZ · GJF · FCHK'),app.struct_tab.open_file)
        link(right,tr('打开已有项目     work.json','Open a saved project     work.json'),lambda:app.open_desk().open())
        link(right,tr('设置计算流程','Set up a workflow'),lambda:app.section(0))
        link(right,tr('查询结果与导入历史文件','Find results and import files'),lambda:app.section(3))
        link(right,tr('打包或运行长时间作业','Pack or run long jobs'),lambda:app.open_command('job-run'))
        text(right,tr('按研究问题进入','Start from a question'),10,_('#526e80'),True)
        grid=tk.Frame(right,bg=_('white'))
        grid.pack(fill='x')
        for i,(label,action) in enumerate([
                (tr('这个晶体的迁移率有多大？','Mobility of this crystal?'),lambda:app.open_goal('crystal')),
                (tr('这种薄膜的迁移率有多大？','Mobility of this film?'),lambda:app.open_command('film-workflow')),
                (tr('薄膜能量无序有多强？','Energetic disorder of a film?'),lambda:app.open_goal('film')),
                (tr('前线轨道长什么样？','What do the orbitals look like?'),lambda:app.open_goal('orbital')),
                (tr('发光分子的速率和 ΔE_ST？','Rates and ΔE_ST of an emitter?'),lambda:app.section(4)),
                (tr('计算与实测光谱差多少？','Calculated against measured spectra?'),lambda:app.open_command('exp-compare'))]):
            cell=tk.Frame(grid,bg=_('white'))
            cell.grid(row=i//2,column=i%2,sticky='ew',padx=(0,px(6)) if i%2==0 else 0)
            grid.columnconfigure(i%2,weight=1,uniform='question')
            link(cell,label,action)
        self.recent=tk.Frame(right,bg=_('white'))
        self.recent.pack(fill='both',expand=True,pady=(px(7),0))
        self.text,self.link=text,link
    def refresh(self):
        for item in self.recent.winfo_children():item.destroy()
        self.text(self.recent,tr('最近结构','Recent structures'),10,_('#526e80'),True)
        paths=[p for p in self.app.config_data.get('recent_files',[]) if isinstance(p,str) and p.lower().endswith(('.cif','.xyz','.gjf','.fchk','.com'))][:3]
        if not paths:self.text(self.recent,tr('打开文件后会显示在这里','Opened files will appear here'),10,_('#607887'))
        for path in paths:
            self.link(self.recent,Path(path).name,lambda f=path:self.app.struct_tab.open_path(f))
