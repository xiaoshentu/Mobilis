"""Goal-based research workspace. File copies and calculations happen off the UI thread."""
from pathlib import Path
import threading, queue, json, os, subprocess, sys
import tkinter as tk
from tkinter import ttk, filedialog, messagebox, simpledialog
from . import workbench as W, farm, i18n
from .theme import ScrollPanel, px, tint
from .gui_extras import open_folder, open_file

def tr(zh,en):
    return en if i18n.LANG=='en' else zh

NAMES={'crystal':('晶体输运','Crystal transport'),'film':('薄膜外重组能','Film λ out'),'orbital':('前线轨道与制图','Orbital figures'),
       'sites':('位点能','Site energies'),'lambda':('外重组能','Outer λ'),'diagnose':('机制初筛','Screening'),
       'network':('三维输运网络','3D network'),'kmc':('KMC 迁移率','KMC mobility'),'orbitals':('轨道精绘','Orbital PNG'),
       'surfaces':('三维轨道','3D orbitals'),'plate':('论文排版','Figure layout'),
       'T':('温度 / K','Temperature / K'),'lh':('空穴 λ / eV','Hole λ / eV'),'le':('电子 λ / eV','Electron λ / eV'),
       'carrier':('载流子','Carrier'),'steps':('步数','Steps'),'walkers':('轨迹数','Walkers'),'cutoff':('接触截断 / Å','Cutoff / Å'),
       'scale':('EHT 耦合校准','EHT scale'),
       'radius':('团簇半径 / Å','Radius / Å'),'seed':('随机种子','Seed'),'gro':('多帧 GRO','GRO trajectory'),
       'species':('分子计算目录','Species folder'),'pairs':('近邻表 CSV','Pairs CSV'),'res':('残基名称','Residue name'),
       'frames':('末尾帧数','Last frames'),'minimum':('最少能量帧','Min. energy frames'),'jobs':('进程数','Workers'),
       'width':('单图宽 / px','Panel width / px'),'spacing':('网格 / Å','Spacing / Å'),'cm':('图宽 / cm','Width / cm'),
       'columns':('排版列数','Columns'),'spin':('自旋','Spin'),'iso':('轨道等值','Isovalue'),
       'done':('完成','Done'),'reused':('已核验复用','Reused'),'running':('运行中','Running'),
       'failed':('失败','Failed'),'paused':('暂停','Paused'),'pending':('等待','Pending'),'interrupted':('中断','Interrupted')}
def label(k):
    return tr(*NAMES.get(k,(k.upper(),k.upper())))

class Desk(ttk.Frame):
    def __init__(self,app):
        super().__init__(app)
        from .gui import safe
        self.app=app
        self.events=queue.Queue()
        self.stop=threading.Event()
        self.busy=False
        self.base=None
        self.rev=None
        self.worker=None
        self.bind('<Destroy>',lambda e:self.drain() if e.widget is self else None,add='+')
        self.rootvar=tk.StringVar()
        if app.__dict__.get('docks'):
            self.rootvar.trace_add('write',lambda *_:app.docks.refresh())
        self.goal=tk.StringVar(value='crystal')
        self.pro=tk.BooleanVar(value=bool(app.config_data.get('expert_mode')))
        self.shared=tk.StringVar(value=app.config_data.get('shared_root',''))
        self.cap=tk.StringVar(value='2')
        self.minram=tk.StringVar(value='0')
        def btn(parent,text,fn,accent=False,side='left'):
            b=ttk.Button(parent,text=text,command=safe(app)(fn),style='Accent.TButton' if accent else 'TButton')
            b.pack(side=side,padx=3,pady=3)
            return b
        self.btn=btn
        head=ttk.Frame(self,style='Bg.TFrame',padding=(14,10))
        head.pack(fill='x')
        ttk.Label(head,text=tr('项目','Project'),style='PageTitle.TLabel').pack(side='left',padx=(0,16))
        btn(head,tr('新建','New'),self.new)
        btn(head,tr('打开项目','Open project'),self.open)
        btn(head,tr('晶体示例','Example'),self.example)
        btn(head,tr('保存快照','Save snapshot'),lambda:self.launch('save'))
        btn(head,tr('项目目录','Folder'),lambda:open_folder(self.project()))
        ttk.Checkbutton(head,text=tr('专业模式','Expert mode'),variable=self.pro,command=self.mode).pack(side='right')
        self.notes=ttk.Notebook(self)
        self.notes.pack(fill='both',expand=True,padx=12,pady=(0,12))
        main,hist,cluster=[ttk.Frame(self.notes,padding=10) for _ in range(3)]
        for frame,name in [(main,tr('计算流程','Workflow')),(hist,tr('运行与结果','Runs and results')),(cluster,tr('多机队列','Server queue'))]:
            self.notes.add(frame,text=name)
        from .gui_vault import attach
        attach(self,tr)
        optics_scroll=ScrollPanel(self.notes,width=850)
        optics=optics_scroll.inner
        self.notes.add(optics_scroll,text='TADF  /  ORCA  /  GROMACS')
        from .gui_domains import LABELS
        groups=[
            (tr('激发态与耦合','Excited states'),['dh-check','hl-gen','orca-read','state-match','dh-energies','dh-decomp','orca-soc']),
            (tr('发光与动力学','Emission and kinetics'),['triplet-minima','spin-frag','tadf','risc-rank','tadf-ens','carrier-fig','emitter-report']),
            (tr('薄膜与快照','Films and snapshots'),['ff-build','film-setup','film-run','bulk-run','tadf-snap','site-disorder','film-lambda']),
            (tr('长时间作业','Long jobs'),['job-pack','job-run']),
            (tr('薄膜迁移率与误差范围','Film mobility and error range'),['film-network','film-kmc','film-uq','film-ensemble']),
            (tr('完整算例','Complete example'),['case'])]
        for i,(title,commands) in enumerate(groups):
            col=i%3
            optics.columnconfigure(col,weight=1,uniform='tools')
            box=ttk.Frame(optics,padding=5)
            box.grid(row=i//3,column=col,sticky='nsew')
            ttk.Label(box,text=title,style='CardGroup.TLabel').pack(anchor='w',pady=8)
            for name in commands:
                ttk.Button(box,text=name,command=safe(app)(lambda k=name:app.open_cases() if k=='case' else app.open_command(k))).pack(fill='x')
                ttk.Label(box,text=i18n.tr(LABELS[name]),wraplength=265).pack(anchor='w',pady=(1,6))
        from .gui_flow import Editor
        self.editor=Editor(self,tr,label)
        self.notes.add(self.editor,text=tr('自由连线','Flow canvas'))
        self.notes.select(0)
        top=ttk.Frame(main)
        top.pack(fill='x',pady=(0,9))
        for g in W.GRAPH:
            ttk.Radiobutton(top,text=label(g),value=g,variable=self.goal,command=self.change).pack(side='left',padx=8)
        ttk.Entry(top,textvariable=self.rootvar,state='readonly').pack(fill='x',expand=True,padx=10)
        self.panel=ScrollPanel(main,width=332)
        self.panel.pack(side='left',fill='y')
        right=ttk.Frame(main,padding=(12,0,0,0))
        right.pack(fill='both',expand=True)
        ttk.Label(right,text=tr('工作流   ·   拖动节点调整位置，按横向顺序运行。双击启用或停用。','Workflow   ·   Drag left to right to order. Double-click to toggle.'),style='CardGroup.TLabel').pack(anchor='w')
        self.canvas=tk.Canvas(right,height=px(178),bg=tint('#eaf2f6'),highlightthickness=0)
        self.canvas.pack(fill='x',pady=7)
        self.canvas.bind('<Configure>',lambda e:self.draw())
        self.canvas.bind('<Button-1>',self.press)
        self.canvas.bind('<B1-Motion>',self.drag)
        self.canvas.bind('<Double-1>',self.toggle)
        self.canvas.bind('<ButtonRelease-1>',self.drop)
        details=ttk.Frame(right)
        details.pack(fill='x')
        self.detail=tk.StringVar()
        btn(details,tr('查看产物','Outputs'),self.output,side='right')
        btn(details,tr('启用 / 停用','Toggle'),self.flip,side='right')
        ttk.Label(details,textvariable=self.detail,wraplength=365).pack(side='left')
        bar=ttk.Frame(right)
        bar.pack(fill='x')
        btn(bar,tr('体检','Check'),lambda:self.launch('check'))
        btn(bar,tr('运行 / 续算','Run / resume'),lambda:self.launch('run'),True)
        btn(bar,tr('全部重算','Fresh run'),lambda:self.launch('fresh'))
        btn(bar,tr('本步后暂停','Pause after step'),self.stop.set)
        btn(bar,tr('重排','Reset layout'),self.reset_layout)
        self.log=tk.Text(right,height=9,relief='flat',padx=12,pady=12,wrap='word',bg=tint('#10283b'),fg=tint('#d2e9ef'),font=('Consolas',10))
        self.log.pack(fill='both',expand=True,pady=7)
        self.card=ttk.Frame(hist,padding=(4,0,4,8))
        self.card.pack(fill='x')
        self.table=ttk.Treeview(hist,columns=('version','status','file'),show='tree headings')
        self.table.heading('#0',text=tr('批次与步骤','Run / stage'))
        for k,title in [('version',tr('版本','Version')),('status',tr('状态','State')),('file',tr('输出文件','Products'))]:
            self.table.heading(k,text=title)
        self.table.column('version',width=80,stretch=False)
        self.table.column('status',width=110,stretch=False)
        hb=ttk.Frame(hist); hb.pack(side='bottom',fill='x')
        btn(hb,tr('刷新','Refresh'),self.refresh)
        btn(hb,tr('打开目录','Open folder'),lambda:self.result(False))
        btn(hb,tr('查看结果','View result'),lambda:self.result(True),True)
        btn(hb,tr('填写实验值','Measured value'),self.enter_measured)
        btn(hb,tr('多面板制图','Compose figures'),app.open_figpanel)
        vb=ttk.Scrollbar(hist,command=self.table.yview);vb.pack(side='right',fill='y')
        self.table.configure(yscrollcommand=vb.set); self.table.pack(fill='both',expand=True)
        self.table.bind('<<TreeviewSelect>>',lambda e:self.conclude())
        self.table.bind('<Double-1>',safe(app)(lambda e:self.result(True)))
        self.locations={}
        self.runs={}
        self.conclude()
        ttk.Label(cluster,text=tr('仅使用可信共享目录。所有节点安装相同版本。每个接收进程同时处理一个项目。','Use a trusted shared folder and matching releases. One project per agent.'),style='CardGroup.TLabel').pack(anchor='w')
        line=ttk.Frame(cluster);line.pack(fill='x',pady=10)
        btn(line,tr('共享目录','Shared folder'),self.pick_queue)
        ttk.Entry(line,textvariable=self.shared).pack(side='left',expand=True,fill='x')
        for title,var in [(tr('进程上限 / 最少核数','Capacity / min cores'),self.cap),(tr('所需空闲 GiB','Min GiB'),self.minram)]:
            ttk.Label(line,text=title).pack(side='left',padx=6)
            ttk.Entry(line,textvariable=var,width=5).pack(side='left')
        line=ttk.Frame(cluster);line.pack(fill='x')
        btn(line,tr('提交当前项目','Queue project'),lambda:self.launch('enqueue'),True)
        btn(line,tr('启动本机接收','Start worker'),self.start_worker)
        btn(line,tr('完成当前任务后退出','Drain worker'),self.drain)
        btn(line,tr('收回掉线任务','Release lost jobs'),self.release_jobs)
        btn(line,tr('刷新状态','Refresh'),self.farm_status)
        btn(line,tr('结果目录','Results'),lambda:open_folder(self.queue_path()/'Jobs'))
        self.monitor=tk.Text(cluster,wrap='word',height=12,padx=10,pady=10,relief='flat')
        self.monitor.pack(fill='both',expand=True,pady=8)
        self.build('crystal')
        self.after(300,self.poll)
        self.after(4000,self.auto_queue)

    def project(self):
        if not self.rootvar.get():
            raise ValueError(tr('请先新建或打开项目','Create or open a project first'))
        return Path(self.rootvar.get())

    def new(self):
        if self.busy:return
        loc=filedialog.askdirectory(parent=self,title=tr('选择项目的上级目录','Select parent directory'))
        if loc:
            self.rev=None
            self.rootvar.set(str(Path(loc)/('Mobilis-'+W.uid())))
            self.build(self.goal.get())
            self.notes.select(0)
            self.refresh()

    def example(self):
        if self.busy:return
        base=Path(__file__).resolve().parents[1]/'examples'/'pentacene.cif'
        if not base.is_file():
            raise ValueError(tr('请从完整发行包打开示例','Open the example from the full distribution'))
        loc=filedialog.askdirectory(parent=self,title=tr('选择示例工作目录','Example parent folder'))
        if not loc:return
        self.rev=None
        self.rootvar.set(str(Path(loc)/('Demo-'+W.uid())))
        self.build('crystal')
        self.source.set(tr('教学假设，非测量值','Illustrative assumptions'))
        for k,v in dict(cif=str(base),lh='0.10',le='0.15',steps='100',walkers='20').items():
            self.fields[k].set(v)
        self.notes.select(0)
        self.refresh()
        self.say(tr('并五苯教学参数，非测量值。点击运行，完成后在运行与结果中双击三维输运网络。','Pentacene with illustrative parameters. Run and double-click 3D network under Runs.'))

    def open(self):
        if self.busy:return
        f=filedialog.askopenfilename(parent=self,filetypes=[('Mobilis','work.json')])
        if f:
            root=Path(f).parent; d=W.load(root)
            self.rev=d['revision']
            self.rootvar.set(str(root))
            self.build(d['goal'],d)
            self.refresh()
            self.notes.select(0)

    def change(self):
        if self.busy or self.rev:
            self.goal.set(self.current)
            self.say(tr('每个项目对应一个研究目标，切换前请新建。','Create a new project to switch goals.'))
            return
        self.build(self.goal.get())

    def start(self,goal):
        """Open a research goal; a project of another goal stays on disk and a new one is started."""
        if self.busy:
            self.say(tr('当前项目正在运行，结束后再切换。','The current project is running. Switch when it has finished.'))
        elif goal!=self.current:
            if self.rev:
                self.rev=None
                self.rootvar.set('')
                self.refresh_empty()
                self.say(tr('原项目已保存。运行时会询问新项目的位置。','The previous project is saved. A new folder is asked for when you run.'))
            self.build(goal)

    def refresh_empty(self):
        self.table.delete(*self.table.get_children())
        self.locations,self.runs={},{}
        self.conclude()

    def mode(self):
        from .gui import save_config
        self.app.config_data['expert_mode']=bool(self.pro.get())
        save_config(self.app.config_data)
        self.advanced.set(self.pro.get())
        self.fold()

    def fold(self):
        if self.advanced.get():
            self.extra.pack(fill='x',pady=5)
        else:
            self.extra.pack_forget()

    def build(self,g,d=None):
        d=d or {}
        self.goal.set(g)
        self.current=g
        self.focus_node=None
        self.active=None
        self.nodes=list(d.get('nodes',W.GRAPH[g]))
        self.pos=d.get('layout',{})
        self.states={}
        self.fields={}
        self.advanced=tk.BooleanVar(value=self.pro.get())
        area=self.panel.inner
        for c in area.winfo_children():c.destroy()
        ttk.Label(area,text=tr('01   输入文件','01   Inputs'),style='CardGroup.TLabel').pack(anchor='w')
        for k in W.FILES[g]:
            path=str(self.project()/d['inputs'][k]['file']) if k in d.get('inputs',{}) else ''
            var=self.fields[k]=tk.StringVar(value=path)
            ttk.Label(area,text=label(k)).pack(anchor='w')
            row=ttk.Frame(area);row.pack(fill='x',pady=(0,5))
            ttk.Entry(row,textvariable=var,width=14).pack(side='left',fill='x',expand=True)
            def browse(k=k,v=var):
                f=filedialog.askdirectory(parent=self) if k=='species' else filedialog.askopenfilename(parent=self)
                if f:v.set(f)
            ttk.Button(row,text='…',width=4,command=browse).pack(side='right')
        ttk.Label(area,text=tr('02   核心参数','02   Parameters'),style='CardGroup.TLabel').pack(anchor='w',pady=(9,4))
        self.source=tk.StringVar(value=d.get('source',''))
        ttk.Label(area,text=tr('参数来源（文献、文件或假设）','Sources / assumptions')).pack(anchor='w')
        ttk.Entry(area,textvariable=self.source).pack(fill='x',pady=3)
        basic=ttk.Frame(area);basic.pack(fill='x')
        ttk.Checkbutton(area,text=tr('展开高级参数','Advanced settings'),variable=self.advanced,command=self.fold).pack(anchor='w',pady=6)
        self.extra=ttk.Frame(area)
        main={'T','lh','le','carrier','scale','res','frames','jobs','iso','spin','width','minimum'}
        for k,v in W.DEFAULT[g].items():
            box=basic if k in main else self.extra
            row=ttk.Frame(box);row.pack(fill='x',pady=3)
            var=self.fields[k]=tk.StringVar(value=d.get('params',{}).get(k,v))
            ttk.Label(row,text=label(k)).pack(side='left')
            if k in ('spin','carrier'):
                field=ttk.Combobox(row,textvariable=var,width=11,state='readonly',values=['alpha','beta'] if k=='spin' else ['hole','electron'])
            elif k=='scale':
                field=ttk.Combobox(row,textvariable=var,width=11,values=['bench','1'])
            else:
                field=ttk.Entry(row,textvariable=var,width=13)
            field.pack(side='right')
        self.fold()
        self.draw()
        self.log.delete('1.0','end')
        self.say(tr('新建项目后选择输入，先运行体检。复用按参数和文件内容判断。','Create a project, choose inputs and check before running.'))
        self.say({'crystal':tr('填写两种载流子的重组能。初筛不含声子，KMC 使用跳跃模型。可先停用 KMC。','Enter both λ values. Screening omits phonons. Disable KMC to review first.'),
                  'film':tr('单组分周期薄膜。选择与末尾帧完全对应、帧号从 0 开始的近邻表。','Single-species periodic film. Match the last frames with zero-based pair indices.'),
                  'orbital':tr('使用含轨道系数的 fchk / fch。精绘与三维图共用等值，前者细化网格。','Use an fchk / fch with MO coefficients. Print output refines the grid.')}[g])

    def say(self,s):
        if self.app.__dict__.get("docks"):self.app.log(i18n.one(str(s)))
        self.log.insert("end",i18n.one(str(s))+"\n\n");self.log.see("end")

    def reset_layout(self):
        if self.busy:return
        self.pos={}
        self.nodes=[k for k in W.GRAPH[self.current] if k in self.nodes]
        self.draw()

    def draw(self):
        c=self.canvas;c.delete('all')
        w=max(300,c.winfo_width() or 600); h=max(110,c.winfo_height() or 180)
        graph=W.GRAPH[self.current]
        self.boxes={}
        for i,k in enumerate(graph):
            u,v=self.pos.get(k,[(i+.5)/len(graph),.5])
            x=max(w*.15,min(w*.85,u*w));y=max(36,min(h-36,v*h))
            self.boxes[k]=(x,y)
        for k,parents in graph.items():
            for start in parents:
                x,y=self.boxes[start];a,b=self.boxes[k]
                if abs(y-b)<52 and abs(a-x)>w*.5:
                    c.create_line(x,y-27,x,9,a,9,a,b-27,fill=tint('#378a88'),width=2,arrow='last')
                else:
                    c.create_line(x,y,a-(w*.14 if a>x else -w*.14),b,fill=tint('#378a88'),width=2,arrow='last')
        for k,(x,y) in self.boxes.items():
            state=self.states.get(k,'pending')
            color={'done':tint('#08705c'),'running':tint('#235ea8'),'failed':tint('#ae492d'),'reused':tint('#006f71')}.get(state,tint('#455c72'))
            on=k in self.nodes
            if not on:color=tint('#798694')
            edge=tint('#0b8884') if k==self.focus_node else tint('#cedfe6')
            c.create_rectangle(x-w*.14,y-31,x+w*.14,y+31,fill=tint('white') if on else tint('#edf1f5'),outline=edge,width=2)
            c.create_rectangle(x-w*.14,y-31,x-w*.14+4,y+31,fill=color,outline='')
            c.create_text(x,y-10,text=label(k),fill=tint('#173753'),width=w*.25)
            c.create_text(x,y+15,text=(str(self.nodes.index(k)+1)+'   '+label(state)) if on else tr('停用','Off'),fill=color)
        k=self.focus_node
        if k:
            self.detail.set(label(k)+'   ·   '+tr('依赖 ','Requires ')+(', '.join(map(label,graph[k])) or tr('输入文件','inputs'))+'\n'+', '.join(W.PRODUCTS[k]))
        else:self.detail.set(tr('单击节点查看依赖与输出','Select a stage to inspect requirements'))
    def press(self,e):
        self.active=next((k for k,(x,y) in self.boxes.items() if abs(x-e.x)<self.canvas.winfo_width()*.14 and abs(y-e.y)<32),None)
        self.dragged=False
        self.focus_node=self.active
        self.draw()
    def drag(self,e):
        if not self.busy and self.active:
            self.dragged=True
            self.pos[self.active]=[max(.15,min(.85,e.x/self.canvas.winfo_width())),max(.18,min(.82,e.y/self.canvas.winfo_height()))]
            self.draw()
    def drop(self,e):
        if self.busy or not self.active:return
        self.active=None
        if not getattr(self,"dragged",False):return
        order=sorted(self.boxes,key=lambda k:self.boxes[k][0])
        active=[k for k in order if k in self.nodes]
        try:W.order(dict(goal=self.current,nodes=active))
        except ValueError as exc:
            self.say(str(exc))
            order=self.nodes+[k for k in order if k not in self.nodes]
        else:self.nodes=active
        self.pos={k:[(i+.5)/len(order),.5] for i,k in enumerate(order)}
        self.draw()
    def toggle(self,e):
        self.press(e)
        self.flip()
    def flip(self):
        if self.busy or not self.focus_node:return
        k=self.focus_node
        active=list(self.nodes)
        if k in active:active.remove(k)
        else:
            active.append(k)
            active.sort(key=lambda n:self.boxes[n][0])
        try:W.order(dict(goal=self.current,nodes=active))
        except ValueError as exc:
            messagebox.showinfo('Mobilis',i18n.one(str(exc)),parent=self)
            return
        self.nodes=active
        self.draw()
    def output(self):
        if not self.rootvar.get() or not self.focus_node:
            self.say(tr('打开项目并选择节点','Open a project and select a stage'))
            return
        self.refresh()
        for top in self.table.get_children():
            for child in self.table.get_children(top):
                if self.table.item(child,'text')==label(self.focus_node) and child in self.locations:
                    self.notes.select(1)
                    self.table.selection_set(child)
                    self.table.see(child)
                    return
        self.say(tr('此节点还没有历史产物','No prior output for this stage'))

    def launch(self,action):
        if self.busy:return
        if not self.rootvar.get():
            loc=filedialog.askdirectory(parent=self,title=tr('选择项目的上级目录','Select parent directory'))
            if not loc:return
            self.rootvar.set(str(Path(loc)/('Mobilis-'+W.uid())))
        root=self.project(); g=self.current
        values={k:v.get().strip() for k,v in self.fields.items()}
        files={k:values.pop(k) for k in W.FILES[g]}
        rev=self.rev
        source=self.source.get().strip()
        nodes=list(self.nodes);layout=dict(self.pos)
        shared=self.queue_path() if action=='enqueue' else None
        cores,ram=(int(self.cap.get()),int(self.minram.get())) if shared else (1,0)
        self.busy=True;self.stop.clear();self.states={};self.draw()
        self.run_key=None
        self.say(tr('正在保存输入快照…','Saving inputs…'))
        def task():
            try:
                d=W.save(root,g,files,values,nodes,layout,rev,source=source)
                self.events.put(('saved',d))
                if action=='check':self.events.put(('check',W.check(root)))
                if action in ('run','fresh'):
                    W.run(root,action=='fresh',lambda s:self.events.put(('state',s)),self.stop,d['revision'])
                if shared:self.events.put(('message',str(farm.submit(root,shared,cores,ram,d['revision']))))
            except Exception as e:self.events.put(('issue',str(e)))
            finally:self.events.put(('end',None))
        threading.Thread(target=task,daemon=True).start()

    def show_check(self,report):
        if self.pro.get():
            self.say(json.dumps(report,ensure_ascii=False,indent=2))
            return
        lines=[tr('体检未通过','Check failed') if report['errors'] else tr('体检通过','Check passed')]
        if 'resources' in report:
            r=report['resources']
            lines.append(f"CPU {r['cpu']}   ·   {r['requested']} → {r['effective']}   ·   RAM {r['ram_available_GiB']} GiB")
            lines.append(tr('可用磁盘','Free disk')+f"   {r['disk_free_GiB']} GiB")
        for k in ('molecules','frames','sites','orbitals'):
            if k in report:
                lines.append(k+'   '+str(report[k]))
        self.say('\n'.join(lines+['! '+m for m in report['warnings']]+['× '+m for m in report['errors']]))

    def poll(self):
        try:
            while True:
                kind,s=self.events.get_nowait()
                if kind=='saved':
                    self.rev=s['revision']
                    self.say(tr('已保存','Saved')+'  '+self.rev)
                elif kind=='state':
                    if self.run_key!=s['id']:
                        self.run_key=s['id']
                        self.show_check(s['preflight'])
                    self.states={k:v['status'] for k,v in s['stages'].items()}
                    self.draw()
                    if s['status']!='running':
                        self.say(label(s['status'])+'   '+s['id']+'\n'+s.get('error',''))
                        for note in s.get('notes',[]):self.say('! '+note)
                        self.say(tr('打开「运行与结果」查看各步骤。','Open Runs and results for stage files.'))
                elif kind=='check':self.show_check(s)
                elif kind=='issue':
                    self.say(s)
                    messagebox.showerror('Mobilis',i18n.one(s),parent=self)
                elif kind=='end':
                    self.busy=False; self.refresh()
                    if self.shared.get(): self.farm_status()
                else:self.say(s)
        except queue.Empty:pass
        except Exception as e:self.say(str(e))
        self.after(400,self.poll)

    def refresh(self):
        self.table.delete(*self.table.get_children());self.locations={}
        self.runs={}
        for file,s in W.history(self.project()):
            parent=self.table.insert('','end',text=s['id'],values=(s['version'],label(s['status']),s.get('error','')),open=True)
            self.locations[parent]=file
            self.runs[parent]=s
            for k,x in s['stages'].items():
                products=list(x.get('products',{}))
                row=self.table.insert(parent,'end',text=label(k),values=('',label(x['status']),', '.join(products)))
                if 'path' in x:
                    folder=W.inside(self.project(),x['path'])
                    self.locations[row]=folder/(products[0] if products else 'stage.log')

        self.conclude()

    def shown_run(self):
        """Run of the selected row, otherwise the newest finished one."""
        row=next(iter(self.table.selection()),'')
        row=self.table.parent(row) or row
        if row in self.runs:return self.runs[row]
        return next((s for s in self.runs.values() if s['status']=='done'),next(iter(self.runs.values()),None))

    def conclude(self):
        """Main value, error range and measured value of the shown run above the list of files."""
        from .resultcard import card
        from .theme import PALETTE
        for w in self.card.winfo_children():w.destroy()
        def line(text,color='text',bold=False,size=0):
            lab=tk.Label(self.card,text=text,bg=PALETTE['card'],fg=PALETTE[color],anchor='w',justify='left',
                         font=(self.app.ui if isinstance(self.app.ui,str) else 'Segoe UI',10+size,'bold' if bold else 'normal'))
            lab.pack(fill='x',pady=1)
            lab.bind('<Configure>',lambda e:lab.configure(wraplength=max(200,e.width-8)))
        s=self.shown_run()
        if s is None:
            line(tr('还没有运行。设置计算流程后点击运行，结论会显示在这里。','No runs yet. The conclusion appears here after a run.'),'muted')
            return
        try:a=self.last_card=card(self.project(),s)
        except (KeyError,OSError,ValueError,StopIteration,TypeError) as exc:
            self.last_card=None
            line(tr('这次运行没有可用的结论，请查看下面的文件。','No conclusion for this run, see the files below.'),'muted')
            line(i18n.one(str(exc))[:300],'muted')
            return
        if a['value']:line(a['value'],'primary',True,5)
        if a['range']:line(a['range'])
        if a['experiment']:
            line(a['experiment'],bold=True)
            if a['experiment_source']:line(tr('实验来源  ','Source of the measurement  ')+a['experiment_source'],'muted')
        if a['others']:line('     '.join(a['others']))
        line(a['head'],{'incomplete':'bad','review':'warn'}.get(a['state'],'ok'),True)
        for text in a['issues']:line('·  '+text,'muted')
        line(tr('批次  ','Run  ')+s['id']+(tr('     参数来源  ','     Parameters from  ')+a['source'] if a['source'] else ''),'muted')

    def enter_measured(self):
        from . import resultcard as R
        root=self.project()
        d=W.load(root)
        if not R.unit(d['goal']):
            raise ValueError(tr('轨道计算没有可直接比较的实验值','Orbital energies have no directly comparable measurement'))
        f=root/R.MEASURED
        old=W.read(f) if f.is_file() else {}
        text='' if not old else R.number(old['low'])+('' if old['low']==old['high'] else '-'+R.number(old['high']))+' '+old['source']
        what=tr('实测迁移率','Measured mobility') if d['goal']=='crystal' else tr('实测能量无序 σ','Measured disorder σ')
        ans=simpledialog.askstring('Mobilis',what+' / '+R.unit(d['goal'])+tr('，后面写来源。清空则删除。',', then the source. Empty removes it.')
                                   +'\n'+tr('例如','Example')+('  1.2 OFET 295 K' if d['goal']=='crystal' else '  95 TOF μ(T)'),initialvalue=text,parent=self)
        if ans is None:return
        new=R.parse_measured(ans,d['goal'])
        if new:W.write(f,dict(new,carrier=d['params']['carrier']))
        elif f.is_file():f.unlink()
        self.conclude()

    def result(self,show):
        p=self.locations.get(next(iter(self.table.selection()),''))
        if p:
            if show and p.name in ('network.html','orbitals.html'):
                from .scene3d import load
                self.app.studio().use(load(p),p.name)
            elif show and p.suffix.lower() in ('.html','.json','.png','.csv','.log','.pdf'):open_file(p)
            else:open_folder(p.parent)

    def auto_queue(self):
        try:
            if self.shared.get() and self.notes.index('current')==2 and self.winfo_viewable():
                self.farm_status()
        except OSError as exc:
            self.monitor.insert('end',i18n.one(str(exc)))
        self.after(12000,self.auto_queue)

    def pick_queue(self):
        d=filedialog.askdirectory(parent=self)
        if d:self.shared.set(d);self.farm_status()

    def queue_path(self):
        if not self.shared.get().strip():raise ValueError(tr('请选择共享目录','Select shared directory'))
        return Path(self.shared.get()).resolve()

    def farm_status(self):
        nodes,jobs=farm.list_queue(self.queue_path())
        self.monitor.delete('1.0','end')
        for title,items in [(tr('节点','Nodes'),nodes),(tr('项目','Jobs'),jobs)]:
            self.monitor.insert('end',title+'   '+str(len(items))+'\n')
            for r in items:
                self.monitor.insert('end','    '+'    '.join(str(r.get(k,'')) for k in ('status','node','job','goal','limit','error'))+'\n')
        from .gui import save_config
        if self.app.config_data.get('shared_root')!=self.shared.get():
            self.app.config_data['shared_root']=self.shared.get()
            save_config(self.app.config_data)

    def start_worker(self):
        if self.worker and self.worker.poll() is None:return
        if not messagebox.askyesno('Mobilis',tr('此目录中的待处理项目会自动计算。确认是可信共享目录并启动？','Process jobs in this trusted shared folder automatically?'),parent=self):return
        q=self.queue_path()
        if int(self.cap.get())<1:raise ValueError('Capacity >= 1')
        self._drain=q/('drain-'+W.uid())
        env=dict(os.environ,PYTHONPATH=str(Path(__file__).resolve().parents[1]),MPLBACKEND='Agg')
        code='from mobility_tool.farm import worker;from pathlib import Path;import sys;worker(sys.argv[1],int(sys.argv[2]),stop=Path(sys.argv[3]))'
        with (q/(self._drain.name+'.log')).open('wb') as log:
            self.worker=subprocess.Popen([sys.executable,'-u','-c',code,str(q),str(int(self.cap.get())),str(self._drain)],
                cwd=Path(__file__).resolve().parents[1],env=env,stdout=log,stderr=subprocess.STDOUT)
        self.farm_status()
    def release_jobs(self):
        q=self.queue_path()
        if not messagebox.askyesno('Mobilis',tr('把计算进程已经消失的任务退回等待队列，已完成的步骤会保留。仍在运行的任务不受影响。继续？','Return jobs whose worker is gone to the waiting list? Finished stages are kept, running jobs are not touched.'),parent=self):return
        freed=farm.release(q)
        self.farm_status()
        self.monitor.insert('1.0',tr('已收回','Released')+'   '+str(len(freed))+'   '+', '.join(freed)+'\n')
    def drain(self):
        if self.worker and self.worker.poll() is None:self._drain.touch()
