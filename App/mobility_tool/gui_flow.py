"""Canvas editor for saved workspace recipes and reusable computational branches."""
from pathlib import Path
import tkinter as tk
from tkinter import ttk,filedialog,messagebox,simpledialog
import threading,queue,copy
from . import flow as F,i18n,workbench as W
from .gui_extras import open_folder
from .theme import px, tint

class Editor(ttk.Frame):
    def __init__(self,desk,tr,label):
        super().__init__(desk.notes,padding=8)
        self.desk=desk
        self.tr=tr
        self.names={k:label(k) for k in F.GOAL}
        self.names.update(project=tr('项目输入','Project'),summary=tr('结果汇总','Summary'))
        self.graph=dict(format='Mobilis-flow-1',nodes={},edges=[])
        self.sel=self.link=self.output=None
        self.busy=self.dirty=False
        self.status={}
        self.cancel=threading.Event()
        self.info=tk.StringVar(value=tr('添加已保存项目，从右侧圆点拖到下游节点。右击连线删除，双击节点改参数。','Add a saved project. Drag the right port onto a node. Right-click a wire to remove. Double-click to configure.'))
        top=ttk.Frame(self)
        top.pack(fill='x')
        def button(box,text,fn):
            ttk.Button(box,text=text,command=lambda:self.guard(fn)).pack(side='left',padx=2,pady=4)
        button(top,tr('添加项目','Project'),lambda:self.add('project'))
        self.palette=list(F.GOAL)+['summary']
        self.choice=ttk.Combobox(top,state='readonly',width=18,values=[self.names[x] for x in self.palette])
        self.choice.current(0)
        self.choice.pack(side='left',padx=5)
        button(top,tr('添加节点','Add'),lambda:self.add(self.palette[self.choice.current()]))
        button(top,tr('参数','Settings'),self.configure_node)
        button(top,tr('删除','Remove'),self.remove)
        button(top,tr('打开图','Load'),self.load)
        button(top,tr('保存图','Save'),self.save)
        bottom=ttk.Frame(self)
        bottom.pack(side='bottom',fill='x')
        button(bottom,tr('检查连线','Validate'),self.validate)
        button(bottom,tr('运行全图','Run'),self.run)
        button(bottom,tr('本步后停','Stop after node'),self.cancel.set)
        button(bottom,tr('结果目录','Outputs'),self.folder)
        ttk.Label(self,textvariable=self.info,wraplength=790).pack(side='bottom',anchor='w',pady=4)
        self.r=px(87)
        self.h=px(35)
        c=self.c=tk.Canvas(self,bg=tint('#edf3f7'),highlightthickness=0,scrollregion=(0,0,3000,4200))
        for orient,axis,side in [('horizontal','x','bottom'),('vertical','y','right')]:
            bar=ttk.Scrollbar(self,orient=orient,command=getattr(c,axis+'view'))
            bar.pack(side=side,fill=axis)
            c.configure(**{axis+'scrollcommand':bar.set})
        c.pack(fill='both',expand=True)
        c.bind('<Button-1>',self.press)
        c.bind('<B1-Motion>',self.move)
        c.bind('<ButtonRelease-1>',self.release)
        c.bind('<Double-Button-1>',lambda e:self.guard(self.configure_node))
        c.bind('<Delete>',lambda e:self.guard(self.remove))
        self.draw()

    def guard(self,fn):
        try:fn()
        except Exception as exc:messagebox.showerror('Mobilis',i18n.one(str(exc)),parent=self)
    def changed(self):
        self.status={}
        self.dirty=True
        self.output=None
        self.draw()
    def add(self,kind):
        if self.busy:return
        row=dict(kind=kind)
        if kind=='project':
            path=filedialog.askopenfilename(parent=self,filetypes=[('Mobilis','work.json')])
            if not path:return
            row=F.project(Path(path).parent)
        nodes=self.graph['nodes']
        if len(nodes)>=200:raise ValueError('200 nodes')
        k=next('N'+str(i) for i in range(1,202) if 'N'+str(i) not in nodes)
        for i in range(200):
            x=px(110+222*(i%4));y=px(65+115*(i//4))
            if not any(abs(x-a['xy'][0])<2*self.r and abs(y-a['xy'][1])<2*self.h for a in nodes.values()):break
        nodes[k]=dict(row,xy=[x,y])
        self.sel=k
        self.changed()
        if not (self.c.canvasx(0)<x<self.c.canvasx(self.c.winfo_width()) and self.c.canvasy(0)<y<self.c.canvasy(self.c.winfo_height())):
            self.c.xview_moveto(max(0,x-self.c.winfo_width()*.65)/10000)
            self.c.yview_moveto(max(0,y-self.c.winfo_height()*.65)/10000)
    def remove(self):
        if self.busy or not self.sel:return
        self.graph['nodes'].pop(self.sel)
        self.graph['edges']=[e for e in self.graph['edges'] if self.sel not in e]
        self.sel=None
        self.changed()
    def configure_node(self):
        if self.busy or not self.sel:return
        row=self.graph['nodes'][self.sel]
        keys=sorted(F.overrides(row['kind']))
        if not keys:
            self.info.set(row.get('folder',self.tr('汇总节点可连接多份结果。','Summary accepts multiple results.')))
            return
        ans=simpledialog.askstring(self.sel,self.tr('覆盖参数，逗号分隔。留空继承。','Comma-separated overrides, blank to inherit.')+'\n'+', '.join(keys)+'\nkey=value, key=value',parent=self,initialvalue=', '.join(k+'='+v for k,v in row.get('args',{}).items()))
        if ans is None:return
        args=dict([t.strip() for t in a.split('=',1)] for a in ans.split(',') if a.strip())
        if set(args)-set(keys) or not all(args.values()):raise ValueError(self.tr('请核对参数名和值','Invalid key or value'))
        row['args']=args
        self.changed()
    def draw(self):
        c=self.c
        c.delete('all')
        nodes=self.graph['nodes']
        c.configure(scrollregion=(0,0,10000,10000))
        if not nodes:
            c.create_text(42,56,anchor='w',fill=tint('#1c5266'),text=self.tr('从“添加项目”开始，选择已保存的 work.json','Choose Project and select an existing work.json'))
            c.create_text(42,96,anchor='w',fill=tint('#466375'),text=self.tr('示例    晶体项目   →   机制初筛   →   KMC 迁移率   →   结果汇总','Example    Crystal project   →   Screening   →   KMC   →   Summary'))
        for edge in self.graph['edges']:
            a,b=edge
            x,y=nodes[a]['xy'];u,v=nodes[b]['xy']
            line=c.create_line(x+self.r,y,x+self.r+30,y,u-self.r-30,v,u-self.r,v,arrow='last',width=3,smooth=True,fill=tint('#198476'))
            c.tag_bind(line,'<Button-3>',lambda e,p=edge:self.disconnect(p))
        for k,row in nodes.items():
            x,y=row['xy'];n=row['kind']
            color={'running':tint('#096aaf'),'done':tint('#087961'),'reused':tint('#087961'),'failed':tint('#b84128')}.get(self.status.get(k),tint('#25465d'))
            c.create_rectangle(x-self.r,y-self.h,x+self.r,y+self.h,outline=tint('#069885') if self.sel==k else tint('#c3d4df'),width=2,fill=tint('white'))
            c.create_text(x,y-11,text=k+'   '+self.names[n],fill=color,width=self.r*1.85)
            sub=Path(row['folder']).name if n=='project' else ', '.join(a+'='+b for a,b in row.get('args',{}).items()) or n
            c.create_text(x,y+13,text=self.status.get(k,sub[:21]),fill=color)
            for xx in ([x+self.r] if n=='project' else [x-self.r,x+self.r]):
                c.create_oval(xx-6,y-6,xx+6,y+6,fill=tint('#068775'),outline=tint('white'))
    def position(self,e):
        return self.c.canvasx(e.x),self.c.canvasy(e.y)
    def hit(self,x,y):
        for k,row in reversed(list(self.graph['nodes'].items())):
            u,v=row['xy']
            if abs(u-x)<=self.r+9 and abs(v-y)<=self.h:return k
    def press(self,e):
        if self.busy:return
        self.c.focus_set()
        x,y=self.position(e)
        self.sel=self.hit(x,y)
        self.link=None
        if self.sel:
            row=self.graph['nodes'][self.sel]
            u,v=row['xy']
            self.offset=(x-u,y-v)
            if abs(x-u-self.r)<14 and abs(v-y)<16:self.link=self.sel
            self.info.set(row.get('folder',self.names[row['kind']])+'  '+str(row.get('args',{})))
        self.draw()
    def move(self,e):
        if self.busy or not self.sel:return
        x,y=self.position(e)
        node=self.graph['nodes'][self.sel]
        if self.link:
            u,v=node['xy']
            self.c.delete('wire')
            self.c.create_line(u+self.r,v,x,y,fill=tint('#087961'),width=2,arrow='last',tags='wire')
        else:
            node['xy']=[max(self.r+10,min(x-self.offset[0],9800)),max(self.h+10,min(y-self.offset[1],9800))]
            self.dirty=True
            self.draw()
    def release(self,e):
        if self.busy or not self.link:return
        a,self.link=self.link,None
        self.c.delete('wire')
        b=self.hit(*self.position(e))
        if b:
            new=dict(self.graph,edges=self.graph['edges']+[[a,b]])
            try:F.plan(new,partial=True)
            except ValueError as exc:self.info.set(i18n.one(str(exc)));return
            self.graph=new
            self.info.set(a+' → '+b)
            self.changed()
    def disconnect(self,edge):
        if not self.busy:
            self.graph['edges'].remove(edge)
            self.changed()
    def validate(self):
        order,_=F.plan(self.graph)
        self.info.set(' → '.join(order))
    def save(self):
        path=filedialog.asksaveasfilename(parent=self,defaultextension='.flow.json',filetypes=[('Workflow','*.flow.json')])
        if path:
            if Path(path).name.lower() in ('work.json','run.json'):raise ValueError('Reserved filename')
            W.write(Path(path),self.graph)
            self.dirty=False
    def load(self):
        if self.busy:return
        if self.dirty and not messagebox.askyesno('Mobilis',self.tr('放弃未保存的画布？','Discard unsaved graph?'),parent=self):return
        path=filedialog.askopenfilename(parent=self,filetypes=[('Workflow','*.json')])
        if path:
            graph=W.read(path)
            F.plan(graph,partial=True)
            for v in graph['nodes'].values():
                if 'xy' not in v or (v['kind']=='project' and 'folder' not in v):raise ValueError('Invalid graph')
            self.graph=graph
            self.sel=None
            self.changed()
            self.dirty=False
            self.c.xview_moveto(0);self.c.yview_moveto(0)
    def folder(self):
        if self.output and self.output.is_dir():
            dest=self.output
            if self.sel and (dest/'nodes.json').exists():
                info=W.read(dest/'nodes.json').get(self.sel,{})
                if 'path' in info:dest=W.inside(dest,Path(info['branch'])/info['path'])
            open_folder(dest)
    def run(self):
        if self.busy:return
        self.validate()
        path=filedialog.askdirectory(parent=self)
        if not path:return
        self.output=Path(path)/('Flow-'+W.uid())
        self.busy=True
        self.cancel.clear()
        self.status={}
        self.info.set(self.tr('正在检查项目与输入…','Checking projects and inputs…'))
        events=queue.Queue()
        graph=copy.deepcopy(self.graph)
        def task():
            try:
                F.run(graph,self.output,lambda k,s:events.put((k,s)),self.cancel)
                events.put((None,str(self.output)))
            except Exception as exc:events.put((None,i18n.one(str(exc))))
        def poll():
            while not events.empty():
                k,s=events.get()
                if k is None:
                    self.busy=False
                    self.info.set(s)
                    self.draw()
                    return
                self.status[k]=s
                self.draw()
            self.after(150,poll)
        threading.Thread(target=task,daemon=True).start()
        self.after(150,poll)
