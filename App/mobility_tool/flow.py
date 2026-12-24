"""Typed graph over saved Mobilis projects. No arbitrary script execution."""
from pathlib import Path
import csv, re, math
from . import workbench as W

GOAL={n:g for g,nodes in W.GRAPH.items() for n in nodes}
KINDS=['project',*GOAL,'summary']

def project(folder):
    root=Path(folder).resolve()
    d=W.load(root)
    return dict(kind='project',folder=str(root),revision=d['revision'],goal=d['goal'],sha=W.digest(root/'work.json'))

def overrides(kind):
    if kind not in GOAL:return set()
    fields=set(W.FIELDS[kind].split())
    for parent in W.GRAPH[GOAL[kind]][kind]:
        fields-=set(W.FIELDS[parent].split())
        if parent=='sites':fields.discard('T')
    return fields

def plan(graph,partial=False):
    if graph.get('format')!='Mobilis-flow-1':raise ValueError('Unknown workflow format')
    nodes=graph['nodes']
    if not isinstance(nodes,dict) or len(nodes)>200 or (not partial and not nodes):
        raise ValueError('画布需要 1–200 个节点 / 1–200 nodes required')
    parents={k:[] for k in nodes}
    for k,row in nodes.items():
        kind=row['kind']
        if not re.fullmatch(r'N[1-9][0-9]{0,5}',k) or kind not in KINDS:raise ValueError('Invalid node')
        if kind=='project' and row['goal'] not in W.GRAPH:raise ValueError('Invalid project')
        args=row.get('args',{})
        if set(args)-overrides(kind) or not all(isinstance(x,str) and x.strip() for x in args.values()):
            raise ValueError(k+' 参数无效 / Invalid parameters')
        if 'xy' in row and (len(row['xy'])!=2 or not all(isinstance(v,(float,int)) and math.isfinite(v) and 0<=v<=10000 for v in row['xy'])):
            raise ValueError('Invalid position')
    for a,b in graph['edges']:
        if a not in nodes or b not in nodes or a==b or a in parents[b]:
            raise ValueError('重复、自连或节点不存在 / Invalid connection')
        src,dst=nodes[a],nodes[b]['kind']
        if dst=='project':raise ValueError('项目只能作为起点 / Project is a source')
        if dst=='summary':
            if src['kind']=='project':raise ValueError('请连接计算产物 / Expected result')
        else:
            goal=GOAL[dst]
            need=W.GRAPH[goal][dst] or ['project']
            if src['kind'] not in need or (src['kind']=='project' and src['goal']!=goal) or parents[b]:
                raise ValueError(b+' 需要唯一上游 / Needs one '+goal+' '+'/'.join(need))
        parents[b].append(a)
    order=[]
    while len(order)<len(nodes):
        ready=[k for k,ps in parents.items() if k not in order and set(ps)<=set(order)]
        if not ready:raise ValueError('存在循环依赖 / Cycle detected')
        order+=ready
    if not partial:
        for k in order:
            kind=nodes[k]['kind']
            if kind!='project' and not parents[k]:raise ValueError(k+' 缺少输入连线 / Missing connection')
            if kind=='project' and not any(k in ps for ps in parents.values()):
                raise ValueError(k+' 项目未连线 / Unconnected project')
    return order,parents

def prepare(graph):
    order,parents=plan(graph)
    tasks={}
    for k in order:
        row=graph['nodes'][k]
        n=row['kind']
        if n=='summary':continue
        if n=='project':
            root=Path(row['folder']).resolve()
            if project(root)!= {x:row[x] for x in ('kind','folder','revision','goal','sha')}:
                raise ValueError(k+' 项目已变化，请重新添加 / Project changed')
            d=W.load(root)
            W.paths(root,d)
            tasks[k]=(root,dict(d,nodes=[]),k)
        else:
            root,d,source=tasks[parents[k][0]]
            config=dict(d,nodes=d['nodes']+[n],params={**d['params'],**row.get('args',{})})
            info=W.check(root,config)
            if info['errors']:raise ValueError(k+' '+' / '.join(info['errors']))
            tasks[k]=(root,config,source)
    return order,parents,tasks

def metrics(root,kind,item,d,node):
    from .vault import evaluate
    folder=W.inside(root,item['path'])
    docs={f:W.read(folder/f) for f in item['products'] if f.endswith('.json')}
    a=evaluate(d,dict(status='done',snapshot_sha256=W.digest(root/'work.json')),docs)
    return [[node,kind,k,*v] for k,v in a['metrics'].items()] or [[node,kind,'','','']]

def run(graph,out,notify=lambda k,s:None,stop=None):
    order,parents,tasks=prepare(graph)
    out=Path(out).resolve()
    if any(out.is_relative_to(t[0]) for t in tasks.values()):
        raise ValueError('结果目录必须在源项目外 / Keep outputs outside source projects')
    out.mkdir(parents=True,exist_ok=False)
    W.write(out/'graph.json',graph)
    records={}
    results={}
    versions={}
    for k in order:
        if stop and stop.is_set():
            notify(k,'paused')
            return records
        n=graph['nodes'][k]['kind']
        notify(k,'running')
        try:
            if n=='summary':
                rows=[list(row) for row in dict.fromkeys(tuple(row) for p in parents[k] for row in results[p])]
                with (out/(k+'.csv')).open('w',newline='',encoding='utf-8-sig') as fh:
                    csv.writer(fh).writerows([['node','type','metric','value','unit'],*rows])
                results[k]=rows
                records[k]=dict(status='done',file=k+'.csv')
            elif n=='project':
                records[k]=dict(status='done',revision=tasks[k][1]['revision'])
            else:
                root,d,source=tasks[k]
                # Each first-stage branch has its own history. Downstream uses exactly that branch.
                parent=parents[k][0]
                branch=k if parent==source else records[parent]['branch']
                work=out/branch
                saved=W.save(work,d['goal'],W.paths(root,d),d['params'],d['nodes'],revision=versions.get(branch),source=d.get('source',''))
                versions[branch]=saved['revision']
                if saved['inputs']!=d['inputs']:raise ValueError('Input changed')
                state=W.run(work,expected=saved['revision'])
                if state['status']!='done':raise ValueError(state.get('error','Stage failed'))
                if parent!=source:
                    prev=state['stages'][graph['nodes'][parent]['kind']]
                    if prev['products']!=records[parent]['products'] or prev['key']!=records[parent]['key']:
                        raise ValueError('上游结果不一致 / Upstream mismatch')
                item=state['stages'][n]
                records[k]=dict(item,branch=branch,run=state['id'],warnings=state['preflight']['warnings'])
                results[k]=metrics(work,n,item,saved,k)
            W.write(out/'nodes.json',records)
            notify(k,records[k]['status'])
        except Exception as exc:
            records[k]=dict(status='failed',error=str(exc))
            W.write(out/'nodes.json',records)
            notify(k,'failed')
            raise
    return records
