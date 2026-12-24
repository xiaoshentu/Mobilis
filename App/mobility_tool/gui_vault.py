"""Local material catalogue and evidence reader."""
import json, queue, threading
from pathlib import Path
import tkinter as tk
from tkinter import ttk, filedialog, messagebox, simpledialog
from tkinter.scrolledtext import ScrolledText
from . import vault as v, i18n, legacy

def attach(desk,tr):
    pane=ttk.Frame(desk.notes,padding=10)
    desk.notes.add(pane,text=tr('材料库与可信度','Materials & evidence'))
    path=tk.StringVar(value=str(Path.home()/'MobilisData'/'materials.db'))
    query=tk.StringVar()
    status=tk.StringVar(value=tr('仅归档已保存的运行。请使用本机磁盘。','Archive saved runs on a local disk.'))
    bar=ttk.Frame(pane)
    bar.pack(fill='x')
    def choose():
        if active:return
        name=filedialog.asksaveasfilename(parent=desk,initialfile='materials.db',defaultextension='.db',confirmoverwrite=False)
        if name:
            path.set(name)
            refresh()
    def button(parent,title,fn):
        ttk.Button(parent,text=title,command=fn).pack(side='left',padx=3,pady=4)
    button(bar,tr('选择材料库','Select database'),choose)
    ttk.Entry(bar,textvariable=path,state='readonly').pack(side='left',fill='x',expand=True)
    tools=ttk.Frame(pane)
    tools.pack(fill='x')
    ttk.Label(tools,text=tr('材料 / 任务 / 日期','Material / goal / date')).pack(side='left')
    field=ttk.Entry(tools,textvariable=query,width=20)
    field.pack(side='left',padx=6)
    ttk.Label(pane,textvariable=status).pack(side='bottom',anchor='w')
    split=ttk.Panedwindow(pane,orient='horizontal')
    split.pack(fill='both',expand=True)
    left=ttk.Frame(split)
    split.add(left,weight=4)
    tree=ttk.Treeview(left,columns=('material','goal','date','grade'),show='headings',selectmode='extended')
    for key,title,width in zip(tree['columns'],[tr('材料','Material'),tr('流程','Goal'),tr('时间 / 文件','Time / file'),tr('评价','Review')],[100,70,140,90]):
        tree.heading(key,text=title)
        tree.column(key,width=width,minwidth=48)
    scroll=ttk.Scrollbar(left,command=tree.yview)
    scroll.pack(side='right',fill='y')
    tree.configure(yscrollcommand=scroll.set)
    tree.pack(fill='both',expand=True)
    view=ScrolledText(split,width=46,wrap='word',padx=14,pady=12,state='disabled')
    split.add(view,weight=6)
    def show(s):
        view.configure(state='normal')
        view.delete('1.0','end')
        view.insert('end',s)
        view.configure(state='disabled')
    grades={'review':tr('需复核','Review'),'screen':tr('初筛','Screen'),'incomplete':tr('未完成','Incomplete'),'visual':tr('仅图示','Visual')}
    active=[]
    def job(fn,finish):
        if active:return
        active.append(True)
        status.set(tr('正在处理，请稍候…','Working…'))
        q=queue.Queue()
        def work():
            try:q.put((True,fn()))
            except Exception as e:q.put((False,str(e)))
        def poll():
            if q.empty():
                pane.after(100,poll)
                return
            active.clear()
            ok,val=q.get()
            status.set('')
            if ok:finish(val)
            else:show(tr('核验或操作失败\n','Operation failed\n')+i18n.one(val))
        threading.Thread(target=work,daemon=True).start()
        pane.after(100,poll)
    def refresh(event=None):
        if active:return
        db,s=path.get(),query.get()
        tree.delete(*tree.get_children())
        show(tr('双击核验记录。按 Ctrl 选择两条记录比较参数。','Double-click to verify. Select two with Ctrl to compare.'))
        def lookup():
            with v.connect(db) as c:
                return v.search(db,s),v.source_names(c)
        def fill(value):
            rows,names=value
            for uid,m,g,state,grade in rows:
                tree.insert('','end',iid=uid,values=(m,g,names.get(uid,uid[:15]),grades[grade]))
            status.set(str(len(rows))+tr(' 条记录，打开时重新校验',' records. Verified when opened.'))
        job(lookup,fill)
    def archive():
        if active:return
        root=desk.rootvar.get()
        if not root or not (Path(root)/'work.json').is_file():
            messagebox.showinfo('Mobilis',tr('请打开已保存的项目','Open a saved project'),parent=desk)
            return
        name=simpledialog.askstring('Mobilis',tr('材料编号（归档本项目全部历史，请区分晶型）','Material ID for all runs. Distinguish polymorphs.'),parent=desk,initialvalue=Path(root).name)
        if not name:return
        db=path.get()
        def done(results):
            query.set('')
            refresh()
            show('\n'.join(k+'  '+v for k,v in results.items()) or tr('没有运行记录','No runs'))
        job(lambda:v.archive(db,root,name),done)
    def discover(directory):
        if active:return
        source=(filedialog.askdirectory(parent=desk) if directory else filedialog.askopenfilename(parent=desk))
        if not source:return
        db=path.get()
        def commit(picked):
            def done(results):
                query.set('')
                refresh()
                show('\n'.join(k+'  '+v for k,v in results.items()))
            job(lambda:legacy.ingest(db,source,picked),done)
        job(lambda:legacy.scan(source),lambda rows:preview(desk,tr,source,rows,commit))
    imports=ttk.Frame(pane)
    imports.pack(before=split,fill='x')
    ttk.Label(imports,text=tr('历史计算导入','Historical import')).pack(side='left')
    button(imports,tr('扫描目录','Scan folder'),lambda:discover(True))
    button(imports,tr('文件或 ZIP','File or ZIP'),lambda:discover(False))
    def report(event=None):
        ids=tree.selection()
        db=path.get()
        if len(ids) not in (1,2):
            status.set(tr('请选择一条或两条记录','Select one or two records'))
            return
        def audit():
            with v.connect(db) as c:
                records=[v.get(c,i) for i in ids]
            if len(ids)==2:
                return '\n'.join(ids)+'\n\n'+tr('参数与环境差异','Parameter and environment differences')+'\n'+json.dumps(v.diff(*records),ensure_ascii=False,indent=2)
            a=records[0]
            b=a['assessment']
            lines=[a['material']+'   ·   '+grades[b['grade']],ids[0],
                   tr('存档完整性通过。尚未验证实验一致性。','Archive verified. Experimental agreement not established.'),'']
            lines.extend(f'{k}    {x:.7g}  {u}' for k,(x,u) in b['metrics'].items())
            lines+=['',*map(i18n.one,[*v.late_issues(a),*b['issues'],*b['notes'],*a['run']['preflight'].get('warnings',[])]),'',
                    tr('参数与来源','Parameters and provenance'),json.dumps(a,ensure_ascii=False,indent=2)]
            return '\n'.join(lines)
        job(audit,show)
    def restore():
        ids=tree.selection()
        if len(ids)!=1:
            status.set(tr('请选择一条记录','Select one record'))
            return
        folder=filedialog.askdirectory(parent=desk)
        if folder:
            db=path.get()
            if ids[0].startswith('legacy-'):
                job(lambda:legacy.export(db,ids[0],Path(folder)/('Original_'+ids[0][7:23])),lambda p:show(tr('已导出历史原件与来源记录\n','Original and metadata exported\n')+p))
                return
            job(lambda:v.restore(db,ids[0],Path(folder)/('Replay_'+ids[0])),lambda p:show(tr('请打开新项目重新运行\n','Open the new project and run\n')+p))
    button(tools,tr('检索','Search'),refresh)
    button(tools,tr('归档当前项目','Archive project'),archive)
    button(tools,tr('核验 / 对比','Verify / compare'),report)
    button(tools,tr('恢复 / 导出','Restore / export'),restore)
    field.bind('<Return>',refresh)
    tree.bind('<Double-1>',report)
    desk.notes.bind('<<NotebookTabChanged>>',lambda e:refresh() if desk.notes.select()==str(pane) else None,add='+')

def preview(desk,tr,source,rows,commit):
    win=tk.Toplevel(desk)
    win.title(tr('历史数据导入预览','Historical import preview'))
    win.geometry('%dx%d'%(min(1060,desk.winfo_screenwidth()-60),min(640,desk.winfo_screenheight()-90)))
    win.transient(desk.winfo_toplevel())
    win.grab_set()
    panel=ttk.Frame(win,padding=14)
    panel.pack(fill='both',expand=True)
    valid=[str(i) for i,r in enumerate(rows) if 'sha' in r]
    ttk.Label(panel,text=tr('识别成功 %d / %d    请核对材料编号，按 Ctrl 或 Shift 多选','Recognized %d / %d    Check IDs and select with Ctrl or Shift')%(len(valid),len(rows))).pack(anchor='w',pady=5)
    controls=ttk.Frame(panel)
    controls.pack(side='bottom',fill='x',pady=5)
    detail=ScrolledText(panel,height=7,wrap='word',state='disabled')
    detail.pack(side='bottom',fill='x')
    cols=('file','material','goal','status')
    grid=ttk.Treeview(panel,columns=cols,show='headings',selectmode='extended')
    for k,w,title in zip(cols,(420,160,110,150),[tr('来源文件','File'),tr('材料编号','Material ID'),tr('类型','Type'),tr('状态','Status')]):
        grid.heading(k,text=title)
        grid.column(k,width=w,minwidth=65)
    scr=ttk.Scrollbar(panel,command=grid.yview)
    scr.pack(side='right',fill='y')
    grid.configure(yscrollcommand=scr.set)
    grid.pack(fill='both',expand=True)
    for i,r in enumerate(rows):
        grid.insert('','end',iid=str(i),values=(r['file'],r.get('material',''),r.get('goal','—'),r.get('status',tr('跳过','Skip'))))
    def inspect(event):
        chosen=grid.selection()
        if not chosen:return
        detail.configure(state='normal')
        detail.delete('1.0','end')
        detail.insert('end',json.dumps(rows[int(chosen[0])],ensure_ascii=False,indent=2))
        detail.configure(state='disabled')
    grid.bind('<<TreeviewSelect>>',inspect)
    def selected():
        return [i for i in grid.selection() if 'sha' in rows[int(i)]]
    def rename():
        ids=selected()
        if not ids:return
        name=simpledialog.askstring('Mobilis',tr('所选文件的材料编号','Material ID for selected files'),parent=win)
        if name and name.strip():
            for i in ids:
                rows[int(i)]['material']=name.strip()
                grid.set(i,'material',name.strip())
            inspect(None)
    def submit():
        picked=[rows[int(i)] for i in selected()]
        if not picked:
            messagebox.showinfo('Mobilis',tr('请选择已识别记录','Select recognized records'),parent=win)
            return
        win.destroy()
        commit(picked)
    for title,cmd in [(tr('全选已识别','Select recognized'),lambda:grid.selection_set(valid)),(tr('修改材料编号','Change ID'),rename),(tr('导入所选','Import selected'),submit),(tr('取消','Cancel'),win.destroy)]:
        ttk.Button(controls,text=title,command=cmd).pack(side='left',padx=4)
