"""Persistent research frame around existing pages. No separate project state."""
import tkinter as tk
from tkinter import ttk
from pathlib import Path
from .theme import px, PALETTE
from .gui_workbench import tr

class Workspace:
    def __init__(self,app):
        self.app=app
        self.page='home'
        self.items={}
        self.floating=set()
        self.hidden=set()
        self.vertical=v=ttk.PanedWindow(app,orient='vertical')
        v.pack(fill='both',expand=True)
        self.horizontal=h=ttk.PanedWindow(v,orient='horizontal')
        v.add(h,weight=1)
        self.center=ttk.Frame(h,width=1,height=1)
        self.center.pack_propagate(False)
        h.add(self.center,weight=1)
        self.names=[tr('项目','Project'),tr('结构工具','Tools'),tr('日志','Log')]
        self.frames=[]
        self.buttons=[]
        self.bodies=[]
        for i,name in enumerate(self.names):
            p=v if i==2 else h
            f=tk.Frame(p,bg=PALETTE['border'],bd=0,width=px([205,260,160][i]),height=px(132))
            f.pack_propagate(False)
            self.frames.append(f)
            bar=ttk.Frame(f,style='Toolbar.TFrame',padding=(6,3))
            bar.pack(fill='x')
            ttk.Button(bar,text='×',width=3,command=lambda j=i:self.toggle(j)).pack(side='right')
            b=ttk.Button(bar,text=tr('浮动','Float'),width=6,command=lambda j=i:self.float_panel(j))
            b.pack(side='right')
            self.buttons.append(b)
            ttk.Label(bar,text=name,style='PageCrumb.TLabel').pack(side='left',padx=3)
            body=ttk.Frame(f)
            body.pack(fill='both',expand=True,padx=1,pady=1)
            self.bodies.append(body)
        self.edit=ttk.Frame(self.bodies[1])
        self.view=ttk.Frame(self.bodies[1])
        self.project=tk.StringVar(master=app,value=tr('尚未打开项目','No project'))
        ttk.Label(self.bodies[0],textvariable=self.project,style='GuideStep.TLabel',anchor='w').pack(fill='x',padx=8,pady=8)
        tree=self.tree=ttk.Treeview(self.bodies[0],show='tree',selectmode='browse')
        tree.column('#0',width=100,minwidth=30)
        sb=ttk.Scrollbar(self.bodies[0],command=tree.yview)
        tree.configure(yscrollcommand=sb.set)
        sb.pack(side='right',fill='y')
        tree.pack(fill='both',expand=True)
        def activate(e):
            key=tree.identify_row(e.y) if e.keysym!='Return' else tree.focus()
            if key in self.items:
                from .gui import safe
                safe(app)(self.items[key])()
                return "break"
        tree.bind('<Double-1>',activate)
        tree.bind('<Return>',activate)
        self.reset()

    def refresh(self):
        a=self.app
        d=a.__dict__.get('_desk')
        root=d.rootvar.get() if d else ''
        self.project.set(Path(root).name if root else tr('研究导航','Research'))
        t=self.tree
        t.delete(*t.get_children())
        self.items.clear()
        def group(title):return t.insert('','end',text=title,open=True)
        def add(g,label,fn):self.items[t.insert(g,'end',text=label)]=fn
        g=group(tr('结构','Structures'))
        add(g,tr('打开文件…','Open…'),a.struct_tab.open_file)
        if a.current_structure:add(g,Path(a.current_structure).name,a.show_structure)
        for path in a.config_data.get('recent_files',[])[:6]:
            if isinstance(path,str) and path!=str(a.current_structure) and Path(path).suffix.lower() in ('.cif','.xyz','.gjf','.log','.out','.fchk','.com'):
                add(g,Path(path).name,lambda p=path:a.struct_tab.open_path(p))
        g=group(tr('计算与结果','Calculations'))
        add(g,tr('打开项目…','Open project…'),lambda:a.open_desk().open())
        for i,title in enumerate([tr('计算流程','Workflow'),tr('运行与结果','Results'),tr('多机队列','Queue'),tr('材料库','Materials'),'TADF / ORCA',tr('自由连线','Flow canvas')]):
            add(g,title,lambda k=i:a.section(k))
        g=group(tr('三维示例','3D examples'))
        add(g,tr('并五苯网络','Pentacene'),lambda:a.studio().demo('network'))
        add(g,tr('甲酰胺轨道','Formamide'),lambda:a.studio().demo('orbitals'))

    def sync(self,page):
        if page!=self.page:
            for child in (self.edit,self.view):child.pack_forget()
            if page in ('edit','view'):
                getattr(self,page).pack(fill='both',expand=True)
                self.frames[1].configure(width=px(455 if page=='edit' else 260))
        self.page=page
        self.refresh()
        for i in range(3):self.apply(i)

    def apply(self,i):
        f=self.frames[i]
        p=f.master
        visible=i not in self.hidden and (i!=1 or self.page in ('edit','view'))
        if i in self.floating:
            self.app.tk.call('wm','deiconify' if visible else 'withdraw',f)
            return
        attached=str(f) in [str(x) for x in p.panes()]
        if visible and not attached:
            if i==0:p.insert(0,f,weight=0)
            else:p.add(f,weight=0)
        elif not visible and attached:p.forget(f)

    def toggle(self,i):
        if i==1 and self.page not in ('edit','view'):
            self.hidden.discard(i)
            self.app.studio()
            return
        self.hidden.symmetric_difference_update({i})
        self.apply(i)

    def float_panel(self,i):
        f=self.frames[i]
        wm=self.app.tk.call
        if i in self.floating:
            wm('wm','forget',f)
            self.floating.remove(i)
            self.buttons[i].configure(text=tr('浮动','Float'))
        else:
            w,h=max(f.winfo_width(),210),max(f.winfo_height(),150)
            f.master.forget(f)
            try:wm('wm','manage',f)
            except tk.TclError:
                self.apply(i)
                raise
            self.floating.add(i)
            wm('wm','title',f,'Mobilis  ·  '+self.names[i])
            wm('wm','geometry',f,f'{w}x{h}')
            if i not in self.callbacks:
                self.callbacks[i]=self.app.register(lambda:self.float_panel(i))
            wm('wm','protocol',f,'WM_DELETE_WINDOW',self.callbacks[i])
            self.buttons[i].configure(text=tr('停靠','Dock'))
        self.apply(i)

    def reset(self):
        if not hasattr(self,'callbacks'):self.callbacks={}
        for i in list(self.floating):self.float_panel(i)
        self.hidden.clear()
        for i,f in enumerate(self.frames):
            if str(f) in [str(x) for x in f.master.panes()]:f.master.forget(f)
        if self.app.winfo_screenwidth()<px(1180):self.hidden.add(0)
        if self.app.winfo_screenheight()<px(850):self.hidden.add(2)
        for i in range(3):self.apply(i)

    def menu(self,m):
        for i,title in enumerate(self.names):
            m.add_command(label=tr('显示 / 隐藏  ','Toggle  ')+title,command=lambda k=i:self.toggle(k))
        m.add_command(label=tr('恢复布局','Reset layout'),command=self.reset)
