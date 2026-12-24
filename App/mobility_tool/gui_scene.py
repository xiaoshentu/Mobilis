"""Embedded desktop scene, the same numeric data as the portable view."""
from pathlib import Path
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
import queue, threading, tempfile
from tkinter import simpledialog
from . import i18n,model_edit as M,cell_edit as C
import numpy as np
from PIL import ImageTk
from . import scene3d as S
from .theme import tint

class Scene(ttk.Frame):
    def __init__(self,app,tr):
        super().__init__(app,padding=8)
        self.app,self.tr=app,tr
        self.settle=None
        self.snapshot=None
        self.backend=None
        self.driver=''
        self.scene=self.job=self.picture=None
        self.layer=tk.StringVar(value='structure')
        self.show_atoms=tk.BooleanVar(value=True)
        self.step=tk.IntVar(value=0)
        self.info=tk.StringVar()
        self.spin=tk.StringVar(value='alpha')
        self.iso=tk.StringVar(value='0.035')
        self.bind('<Destroy>',self.release,add='+')
        from .theme import ScrollPanel
        dock=app.__dict__.get('docks')
        sidebar=ScrollPanel(dock.view if dock else self,width=225)
        if dock:sidebar.pack(fill='both',expand=True)
        else:sidebar.pack(side='right',fill='y',padx=(8,0))
        rail=sidebar.inner
        def heading(s):
            ttk.Label(rail,text=s,style='CardGroup.TLabel').pack(anchor='w',pady=(9,3))
        def button(title,fn):
            ttk.Button(rail,text=title,command=lambda:self.guard(fn),width=23).pack(fill='x',pady=2)
        self.picked=[]
        self.history=[]
        self.dirty=False
        self.selected=tk.StringVar()
        heading(tr('结构与测量','Structure'))
        button(tr('打开结构…','Open structure…'),self.load_atoms)
        self.moving=tk.BooleanVar(value=False)
        self.drag_ids=[]
        self.axis=tk.StringVar(value=tr('屏幕平面','Screen plane'))
        ttk.Combobox(rail,textvariable=self.axis,values=[tr('屏幕平面','Screen plane'),'X','Y','Z'],state='readonly',width=16).pack(fill='x')
        ttk.Checkbutton(rail,text=tr('拖动原子或选组','Move atoms / group'),variable=self.moving).pack(anchor='w')
        ttk.Label(rail,textvariable=self.selected,wraplength=190).pack(anchor='w',pady=5)
        for title,mode in [(tr('元素与坐标','Element and XYZ'),'edit'),(tr('调整原子间距','Set distance'),'length'),(tr('添加原子','Add atom'),'add'),(tr('删除选中','Delete atoms'),'delete')]:
            button(title,lambda m=mode:self.edit(m))
        button(tr('撤销编辑','Undo edit'),self.undo)
        button(tr('另存 XYZ…','Save XYZ…'),self.write_atoms)
        heading(tr('周期晶体 · P1','Periodic crystal · P1'))
        button(tr('打开周期 CIF…','Open periodic CIF…'),self.open_cell)
        for key,title in [('frac',tr('分数坐标','Fractional XYZ')),('cell',tr('晶胞参数','Cell parameters')),('repeat',tr('建立超胞','Supercell'))]:
            button(title,lambda k=key:self.cell_change(k))
        button(tr('另存 P1 CIF…','Save P1 CIF…'),self.save_cell)
        heading(tr('计算数据','Data'))
        button(tr('载入当前结构','Use active structure'),self.current)
        button(tr('打开三维结果…','Open 3D result…'),self.open_result)
        line=ttk.Frame(rail)
        line.pack(fill='x',pady=3)
        ttk.Combobox(line,width=6,textvariable=self.spin,values=('alpha','beta'),state='readonly').pack(side='left')
        ttk.Label(line,text='  ± ').pack(side='left')
        ttk.Entry(line,textvariable=self.iso,width=7).pack(side='left')
        self.fbtn=ttk.Button(rail,text=tr('计算 FCHK 轨道面…','FCHK surfaces…'),command=lambda:self.guard(self.fchk))
        self.fbtn.pack(fill='x',pady=2)
        heading(tr('视角','View'))
        button(tr('沿主轴展开','Align long axis'),self.align)
        button(tr('适合窗口  ·  F','Fit to view  ·  F'),self.fit)
        ttk.Label(rail,text=tr('左键旋转   右键平移\n滚轮缩放   双击适配','Drag to rotate · Right drag to pan\nScroll to zoom · Double-click to fit'),wraplength=192).pack(anchor='w',pady=6)
        heading(tr('三维示例','Examples'))
        button(tr('并五苯  ·  输运网络','Pentacene · network'),lambda:self.demo('network'))
        button(tr('甲酰胺  ·  前线轨道','Formamide · orbitals'),lambda:self.demo('orbitals'))
        bar=ttk.Frame(self)
        bar.pack(fill='x',pady=4)
        self.choices=tk.StringVar()
        self.picker=ttk.Combobox(bar,textvariable=self.choices,state='readonly',width=14)
        self.picker.pack(side='left')
        self.picker.bind('<<ComboboxSelected>>',self.select_layer)
        self.atoms_button=ttk.Checkbutton(bar,text=tr('球棍','Atoms'),variable=self.show_atoms,command=self.rebuild)
        self.atoms_button.pack(side='left',padx=10)
        for text,cmd in [('−',lambda:self.scale(.82)),('+',lambda:self.scale(1.22)),(tr('适配','Fit'),self.fit),(tr('复位','Reset'),self.reset),('PNG 4K',self.save)]:
            ttk.Button(bar,text=text,command=lambda f=cmd:self.guard(f),width=6).pack(side='left',padx=2)
        self.timeline=ttk.Frame(self)
        ttk.Label(self.timeline,text=tr('示例跳跃步','Sample hop')).pack(side='left')
        self.slider=ttk.Scale(self.timeline,from_=0,to=80,command=self.seek)
        self.slider.pack(side='left',fill='x',expand=True,padx=8)
        self.clock=ttk.Label(self.timeline,width=23)
        self.clock.pack(side='right')
        ttk.Label(self,textvariable=self.info,wraplength=840).pack(side='bottom',anchor='w',pady=3)
        self.canvas=tk.Canvas(self,bg=tint('#f6f9fb'),highlightthickness=0)
        self.canvas.pack(fill='both',expand=True)
        self.img=self.canvas.create_image(0,0,anchor='nw')
        self.canvas.bind('<Configure>',lambda e:self.request())
        self.canvas.bind('<Map>',lambda e:self.request())
        self.canvas.bind('<ButtonPress-1>',self.down)
        self.canvas.bind('<ButtonRelease-1>',self.pick)
        self.canvas.bind('<Escape>',lambda e:self.clear())
        self.canvas.bind('<Control-z>',lambda e:self.undo())
        self.canvas.bind('<B1-Motion>',self.drag)
        self.canvas.bind('<MouseWheel>',lambda e:self.scale(1.12 if e.delta>0 else 1/1.12))
        self.canvas.bind('<ButtonPress-3>',self.begin)
        self.canvas.bind('<B3-Motion>',self.shift)
        self.canvas.bind('<Double-Button-1>',lambda e:self.fit())
        self.canvas.bind('<KeyPress-f>',lambda e:self.fit())
        self.demo('orbitals')
        self.snapshot=None

    def guard(self,fn):
        try:fn()
        except Exception as exc:messagebox.showerror('Mobilis',i18n.one(str(exc)),parent=self)
    def release(self,e):
        if e.widget is self and self.backend:self.backend.close()
    def demo(self,key):
        self.use(S.example(key),self.tr('并五苯示例','Pentacene') if key=='network' else self.tr('甲酰胺示例','Formamide'))
    def load_atoms(self):
        old=self.app.struct_tab.load_serial
        self.app.struct_tab.open_file()
        if old!=self.app.struct_tab.load_serial:
            self.app.studio()
            self.current()
    def clear(self):
        self.picked=[]
        self.selected.set(self.tr('点击 1–4 个原子测量 · Esc 清空','Pick 1–4 atoms · Esc clears'))
        self.canvas.delete('pick')
    def open_cell(self):
        src=filedialog.askopenfilename(parent=self,filetypes=[('CIF','*.cif')])
        if not src:return
        d,warnings=C.load(src)
        note=self.tr('使用解析后的完整晶胞，按 P1 编辑。输出不保留原对称约束、无序组和部分占有率。','Edit the expanded P1 cell. Original symmetry constraints, disorder and partial occupancies are not preserved.')
        if messagebox.askokcancel('P1',note+'\n'+'\n'.join(map(str,warnings)),parent=self):
            self.use(d,Path(src).name)
    def cell_change(self,key):
        if not self.data.get('periodic'):raise ValueError(self.tr('请用“打开周期 CIF”载入','Use Open periodic CIF'))
        if key=='frac':
            if len(self.picked)!=1:raise ValueError('请选择一个原子 / Pick one atom')
            init=self.data['x'][self.picked[0]]@np.linalg.inv(self.data['lat'])
            title='x   y   z'
        elif key=='cell':
            init=self.data['cell']
            title=self.tr('保持分数坐标 · a b c (Å) α β γ (°)','Fixed fractional positions · a b c (Å) α β γ (°)')
        else:
            init=[2,1,1]
            title='nₐ   nᵦ   n𝚌'
        value=simpledialog.askstring('P1',title,initialvalue=' '.join(f'{x:.12g}' for x in init),parent=self)
        if value:self.commit(C.modify(self.data,self.picked,key,value),refit=True)
    def save_cell(self):
        if not self.data.get('periodic'):raise ValueError('请打开周期 CIF / Open periodic CIF')
        path=filedialog.asksaveasfilename(parent=self,defaultextension='.cif',filetypes=[('CIF','*.cif')])
        if path:
            C.export(self.data,path)
            self.heading=Path(path).name
            self.dirty=False
            self.request()
    def down(self,e):
        self.origin=(e.x,e.y)
        self.begin(e)
        self.drag_ids=[]
        if self.moving.get() and self.layer.get()=='structure':
            hit=self.hit(e)
            if hit is not None:self.drag_ids=list(self.picked) if hit in self.picked else [hit]
    def projected(self):
        w,h=self.canvas.winfo_width(),self.canvas.winfo_height()
        R=S.rotation(self.yaw,self.pitch)@self.basis
        k,mid=S.fit(self.scene,R,(w,h),self.zoom,self.pan)
        a=np.asarray(self.data['x'])@R.T
        return (a[:,:2]-mid)*[k,-k]+[w/2,h/2],a[:,2],k
    def hit(self,e):
        pts,z,k=self.projected()
        r=np.array([.17 if a=='H' else .29 for a in self.data['symbols']])
        delta=np.linalg.norm(pts-[e.x,e.y],axis=1)
        hits=np.flatnonzero(delta<=r*k)
        if len(hits):
            i=int(hits[np.argmax(z[hits]+np.sqrt(np.maximum(0,r[hits]**2-(delta[hits]/k)**2)))])
        else:
            i=int(np.argmin(delta))
            if delta[i]>7:return None
        return i
    def finish_move(self,e):
        ids=self.drag_ids
        self.drag_ids=[]
        self.canvas.delete('ghost')
        dx,dy=np.array([e.x,e.y])-self.origin
        rot=S.rotation(self.yaw,self.pitch)@self.basis
        k,_=S.fit(self.scene,rot,(self.canvas.winfo_width(),self.canvas.winfo_height()),self.zoom,self.pan)
        delta=rot.T@np.array([dx/k,-dy/k,0])
        if self.axis.get() in ('X','Y','Z'):
            axis=np.eye(3)['XYZ'.index(self.axis.get())]
            delta=axis*dx/k
        op=C.modify if self.data.get('periodic') else M.changed
        self.commit(op(self.data,ids,'move',delta))
    def pick(self,e):
        if self.drag_ids and np.linalg.norm(np.array(self.origin)-[e.x,e.y])>4:
            self.guard(lambda:self.finish_move(e))
            return
        self.drag_ids=[]
        self.canvas.delete('ghost')
        if not hasattr(self,'origin') or np.linalg.norm(np.array(self.origin)-[e.x,e.y])>4:return
        if self.layer.get()!='structure':
            self.selected.set(self.tr('切换到分子结构后选原子','Choose Structure to pick atoms'))
            return
        i=self.hit(e)
        if i is None:self.clear();return
        if i in self.picked:self.picked.remove(i)
        else:
            if len(self.picked)==4:self.clear()
            self.picked.append(i)
        self.marks()
    def marks(self):
        self.canvas.delete('pick')
        if not self.picked:return
        pts,z,k=self.projected()
        for n,i in enumerate(self.picked):
            x,y=pts[i]
            radius=3+max(6,k*(.17 if self.data['symbols'][i]=='H' else .29))
            self.canvas.create_oval(x-radius,y-radius,x+radius,y+radius,outline=tint('#db6411'),width=2,tags='pick')
            self.canvas.create_text(x+radius,y-radius,text=str(n+1),fill=tint('#b74d0d'),tags='pick')
            if n:
                j=self.picked[n-1]
                if self.data.get('periodic'):
                    w,h=self.canvas.winfo_width(),self.canvas.winfo_height()
                    R=S.rotation(self.yaw,self.pitch)@self.basis
                    _,mid=S.fit(self.scene,R,(w,h),self.zoom,self.pan)
                    for a,b in C.segments(np.array(self.data['x'][j]),np.array(self.data['x'][i]),np.array(self.data['lat'])):
                        xy=(np.array([a,b])@R[:2].T-mid)*[k,-k]+[w/2,h/2]
                        self.canvas.create_line(*xy.ravel(),fill=tint('#db6411'),dash=(4,3),tags='pick')
                else:self.canvas.create_line(*pts[j],x,y,fill=tint('#db6411'),dash=(4,3),tags='pick')
        names=' · '.join(self.data['symbols'][i]+str(i+1) for i in self.picked)
        coords=np.asarray(self.data['x'])[self.picked]
        try:
            if self.data.get('periodic'):coords=C.unwrap(coords,np.array(self.data['lat']))
            value=M.measure(coords)
        except ValueError:value='—'
        self.selected.set(names+'  '+value)
    def edit(self,mode):
        if self.layer.get()!='structure':raise ValueError(self.tr('请先切换到分子结构','Switch to Structure first'))
        arg=''
        if mode in ('edit','add'):
            if mode=='edit' and len(self.picked)!=1:raise ValueError(self.tr('请选择一个原子','Pick one atom'))
            i=self.picked[0] if self.picked else 0
            initial=self.data['symbols'][i]+' '+' '.join(map(str,self.data['x'][i])) if mode=='edit' else 'C '
            arg=simpledialog.askstring('XYZ',self.tr('元素 X Y Z（Å）','Element X Y Z (Å)'),initialvalue=initial,parent=self)
        if mode=='length':
            if len(self.picked)!=2:raise ValueError(self.tr('请依次选两个原子','Pick two atoms'))
            arg=simpledialog.askfloat('Å',self.tr('移动第二个原子，目标距离（Å）','Move only atom 2 to distance (Å)'),parent=self)
        if arg is None:return
        op=C.modify if self.data.get('periodic') else M.changed
        self.commit(op(self.data,self.picked,mode,arg))
    def commit(self,updated,refit=False):
        periodic=updated.get('periodic')
        if not periodic and not self.dirty and not messagebox.askokcancel('Mobilis',self.tr('编辑独立坐标副本，原计算结果不会转移。','Edit a separate geometry without calculated results.'),parent=self):return
        old=self.history+[(self.data,self.heading,self.dirty)]
        view=self.basis,self.yaw,self.pitch,self.zoom,self.pan.copy()
        self.use(updated,self.tr('未保存副本','Unsaved copy'),editing=True)
        self.history=old[-25:]
        self.dirty=True
        if not refit:
            self.basis,self.yaw,self.pitch,self.zoom,self.pan=view
            self.request()
    def undo(self):
        if self.history:
            old=self.history[:-1]
            data,title,dirty=self.history[-1]
            self.use(data,title,editing=True)
            self.history=old
            self.dirty=dirty
    def write_atoms(self):
        from .gaussian_io import write_xyz
        path=filedialog.asksaveasfilename(parent=self,defaultextension='.xyz',filetypes=[('XYZ','*.xyz')])
        if not path:return
        if self.app.current_structure and Path(path).resolve()==Path(self.app.current_structure).resolve():
            raise ValueError(self.tr('请使用新文件名','Use a new file name'))
        write_xyz(path,[(s,*x) for s,x in zip(self.data['symbols'],self.data['x'])],'Cartesian copy in Angstrom')
        if not self.data.get('periodic'):self.dirty=False
        self.heading=Path(path).name
        self.request()
    def use(self,d,title,editing=False):
        if not editing and self.dirty and not messagebox.askyesno('Mobilis',self.tr('放弃尚未另存的坐标？','Discard unsaved coordinates?'),parent=self):return
        self.clear()
        self.drag_ids=[]
        self.history=[]
        self.dirty=False
        layers=['structure']
        if 'network' in d:layers.append('network')
        layers.extend(a['name'] for a in d.get('meshes',[]))
        name='structure' if editing else 'HOMO' if 'HOMO' in layers else layers[-1]
        scene=S.geometry(d,name,0)
        self.snapshot=self.app.struct_tab.load_serial
        self.data,self.heading=d,title
        self.scene=scene
        self.layers=layers
        labels={'structure':self.tr('分子结构','Structure'),'network':self.tr('输运网络','Network')}
        self.picker.configure(values=[labels.get(x,x) for x in layers])
        self.picker.current(layers.index(name))
        self.picker.selection_clear()
        self.layer.set(name)
        self.show_atoms.set(True)
        self.step.set(0)
        self.slider.set(0)
        self.rebuild()
        self.reset()
    def select_layer(self,event):
        self.clear()
        self.layer.set(self.layers[self.picker.current()])
        self.picker.selection_clear()
        self.rebuild()
        self.fit()
    def reset(self):
        self.basis=np.eye(3)
        self.yaw,self.pitch=(23.,22.) if 'network' in self.data else (8.,-16.)
        if self.layer.get()=='structure':self.align()
        else:self.fit()
    def align(self):
        self.basis=S.front(self.scene)
        self.yaw,self.pitch=0.,0.
        self.fit()
    def fit(self):
        self.zoom=1.
        self.pan=np.zeros(2)
        self.request()
    def shift(self,event):
        self.pan+=np.array([event.x-self.anchor[0],event.y-self.anchor[1]])/[max(1,self.canvas.winfo_width()),max(1,self.canvas.winfo_height())]
        self.begin(event)
        self.request(True)
    def scale(self,factor):
        self.zoom=np.clip(self.zoom*factor,.15,5)
        self.request()
    def begin(self,event):
        self.canvas.focus_set()
        self.anchor=event.x,event.y
    def drag(self,event):
        if self.drag_ids:
            self.canvas.delete('ghost')
            pts,_,_=self.projected()
            offset=np.array([event.x,event.y])-self.origin
            if self.axis.get() in ('X','Y','Z'):
                axis=np.eye(3)['XYZ'.index(self.axis.get())]
                offset=(S.rotation(self.yaw,self.pitch)@self.basis@axis)[:2]*[1,-1]*offset[0]
            for i in self.drag_ids:
                a,b=pts[i]
                x,y=pts[i]+offset
                self.canvas.create_line(a,b,x,y,fill='#e97126',width=2,dash=(3,2),tags='ghost')
                self.canvas.create_oval(x-8,y-8,x+8,y+8,fill='#087d77',outline=tint('white'),width=2,tags='ghost')
            return
        x,y=self.anchor
        self.yaw+=(event.x-x)*.55
        self.pitch+=(event.y-y)*.55
        self.begin(event)
        self.request(True)
    def seek(self,value):
        k=round(float(value))
        if k!=self.step.get():
            self.step.set(k)
            self.rebuild()
    def rebuild(self):
        name=self.layer.get()
        k=self.step.get()
        self.scene=S.geometry(self.data,name,k,self.show_atoms.get())
        self.atoms_button.state(['disabled'] if name=='structure' else ['!disabled'])
        self.detail=self.tr('分子结构','Structure') if name=='structure' else name
        if self.data.get('periodic'):
            self.detail='P1   '+str(len(self.data['x']))+'   ·   '+'  '.join(f'{v:.3f}' for v in self.data['cell'][:3])+' Å'
        if name=='network':
            n=self.data['network']
            self.slider.configure(to=len(n['events']))
            t=n['events'][k-1]['time_s'] if k else 0.
            self.clock.configure(text=f'{k} / {len(n["events"])}    {t:.3g} s')
            self.timeline.pack(before=self.canvas,fill='x')
            self.detail=self.tr('绿线 |J| · 橙线为示意路径','Green |J| · orange sample path')+' · '+str(n.get('couplings',''))
        else:
            self.timeline.pack_forget()
            for mesh in self.data.get('meshes',[]):
                if mesh['name']==name:
                    self.detail=f"{name}   {mesh['energy']:.4f} eV   {self.data['spin']}   ±{self.data['iso']}   "+self.tr('红正蓝负','red + / blue −')
        self.request()
    def request(self,fast=False):
        if self.settle is not None:
            self.after_cancel(self.settle)
            self.settle=None
        self.fast=fast
        if fast:self.settle=self.after(150,self.request)
        if self.job is None:self.job=self.after(15,self.draw)
    def render(self,w,h,preview=False,background=None):
        if not self.driver:
            try:
                self.backend=S.Renderer()
                self.driver=self.backend.label
            except Exception:self.driver='CPU'
        R=S.rotation(self.yaw,self.pitch)@self.basis
        if self.backend:
            try:return self.backend.render(self.scene,R,(w,h),self.zoom,self.pan,preview,background)
            except Exception:
                self.backend.close()
                self.backend=None
                self.driver='CPU'
        return S.software(self.scene,R,(w,h),self.zoom,self.pan,preview,background)
    def draw(self):
        self.job=None
        w,h=self.canvas.winfo_width(),self.canvas.winfo_height()
        if not self.canvas.winfo_ismapped() or min(w,h)<30:return
        try:
            im=self.render(w,h,self.fast,tint('#f6f9fb') if tint('white')!='white' else None)
            self.picture=ImageTk.PhotoImage(im,master=self.canvas)
            self.canvas.itemconfigure(self.img,image=self.picture)
            self.marks()
            self.info.set('  ·  '.join([self.heading,self.detail,f'{w} × {h}',self.driver]))
        except Exception as exc:self.info.set(i18n.one(str(exc)))
    def save(self):
        p=filedialog.asksaveasfilename(parent=self,defaultextension='.png',filetypes=[('PNG','*.png')])
        if p:
            w,h=self.canvas.winfo_width(),self.canvas.winfo_height()
            scale=3840/max(w,h)
            self.render(max(1,round(w*scale)),max(1,round(h*scale))).save(p,format='PNG')
    def current(self):
        from .viewer import bonds_for
        r=self.app.struct_tab.rend
        if not len(r.symbols):raise ValueError(self.tr('请先打开结构','Open a structure first'))
        self.use(dict(symbols=list(r.symbols),x=np.asarray(r.xyz).tolist(),colors=S_COLORS(),
                      bonds=bonds_for(r.symbols,r.xyz)),Path(self.app.current_structure or 'Structure').name)
    def open_result(self):
        p=filedialog.askopenfilename(parent=self,filetypes=[('Mobilis','*.html *.json')])
        if p:self.use(S.load(p),Path(p).name)
    def fchk(self):
        from .interactive import orbitals
        path=filedialog.askopenfilename(parent=self,filetypes=[('Gaussian','*.fch *.fchk')])
        if not path:return
        level=float(self.iso.get())
        if not 0<level<10:raise ValueError('0 < iso < 10')
        p=dict(spin=self.spin.get(),iso=level,spacing=.16)
        q=queue.Queue()
        def task():
            try:
                with tempfile.TemporaryDirectory() as tmp:
                    orbitals(path,p,Path(tmp))
                    q.put(S.load(Path(tmp)/'orbitals.html'))
            except Exception as exc:q.put(exc)
        def poll():
            if q.empty():self.after(150,poll);return
            self.fbtn.configure(state='normal')
            result=q.get()
            if isinstance(result,Exception):self.info.set(i18n.one(str(result)))
            else:self.guard(lambda:self.use(result,Path(path).name))
        self.fbtn.configure(state='disabled')
        self.info.set(self.tr('计算轨道面中…','Building orbital surfaces…'))
        threading.Thread(target=task,daemon=True).start()
        self.after(150,poll)

def S_COLORS():
    from .studio import COLORS
    return dict(COLORS,C='#7395ab')
