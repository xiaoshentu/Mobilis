"""Offline HTML and machine-readable outputs for film-design."""
import csv
import json
from html import escape
from pathlib import Path
import tempfile
import numpy as np
from .film_design import network,convergence,widths,factorial
from .result_archive import archive,digest
from .audit_batch import _safe
from ._report_text import page
from . import __version__

LABEL={'incomplete':'缺少对照','flat':'无响应','mixed':'混合或顺序敏感','electrostatic':'静电模型','conformation':'构象项'}


def fmt(v):
    if v is None:
        return '—'
    if isinstance(v,(float,np.floating)):
        return f'{v:.5g}'
    return escape(str(v))


def table(head,rows):
    out='<div><table><tr>'+''.join('<th>'+escape(x)+'</th>' for x in head.split())+'</tr>'
    for row in rows:
        out+='<tr>'+''.join('<td>'+fmt(v)+'</td>' for v in row)+'</tr>'
    return out+'</table></div>'


def render(r):
    summary=r['mode']=='summary_tables'
    h=['''<!doctype html><html lang="zh"><meta charset="UTF-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Mobilis · 无序分解</title><style>body{max-width:1100px;margin:auto;padding:22px;background:#f1f5f5;color:#183846;font:16px/1.65 system-ui}
header,section{background:white;border-radius:14px;padding:22px;margin-bottom:18px}header{background:#13394f;color:white}
h1,h2{font-size:1.3em;margin:0 0 12px}table{width:100%;text-align:right;white-space:nowrap;border-collapse:collapse;font-variant-numeric:tabular-nums}
td,th{padding:8px;border-bottom:1px solid #d7e4e8}th{background:#edf4f5}td:first-child,th:first-child{text-align:left}
div{overflow:auto}b{color:#986020}small{color:#47636c}span{display:inline-block;background:#0c857c;height:14px;border-radius:4px}</style>
<header>Mobilis　/　'''+__version__+'<h1>非晶空穴输运 · 能量无序分解</h1>',
    '汇总数据复核 · 仅按提供的数值计算，未重建分子形貌。' if summary else '单组分 · 固定形貌配对计算 · 面内零场迁移率',
    '</header><section><h2>同一形貌的四组对照</h2>A 点电荷　B 点电荷＋构象　C 多极矩　D 多极矩＋构象。迁移率单位 cm² V⁻¹ s⁻¹。']
    h.append(table('材料 重复 A B C D η 主要响应 缺项',[[x['material'],x['replicate'],*[x['mu'][k] for k in 'ABCD'],
        x['factors'].get('eta'),LABEL[x['factors']['dominant']],','.join(x['factors']['missing']) or '—'] for x in r['rows']]))
    h.append('<p>η 为两种背景下构象响应绝对值均值占两类响应绝对值均值之和的比例。响应取 log₁₀ μ 差。只比较同一行，空缺不作零值处理。</p>')
    h.append('</section>')
    for x in r['rows']:
        f=x['factors']
        h.append('<section><h2>'+fmt(x['material'])+' · '+fmt(x['replicate'])+'</h2>')
        if x['warnings']:
            h.append('<b>'+fmt(' / '.join(x['warnings']))+'</b><br>')
        if not f['missing']:
            for k,label in [('electro_effect','静电模型'),('conf_effect','构象项')]:
                v=f[k]
                h.append(f'<p>{label}　<span style="width:{min(62,abs(v)*35)}%"></span>　{v:+.4f} dex</p>')
            h.append('交互项 log₁₀(AD/BC) = '+fmt(f['interaction'])+'。符号为负表示两项同时开启时的迁移率低于独立乘积估计。')
            advice={'electrostatic':'建议比较保持骨架近似不变的取代异构体，检查局域静电场、四极矩张量与堆积方向。','conformation':'建议比较关键扭转键受限前后的电离能波动，并复核堆积与耦合。','mixed':'建议同时改变扭转约束和静电环境，核查修正顺序及交互项。','flat':'当前两项响应均小，优先排查耦合、重组能与能级抽样。'}
            h.append('<p>待验证的设计假设 · '+advice[f['dominant']]+'</p>')
        if 'stats' in x:
            h.append(table('方案 静态/meV 动态/meV 校正静态/meV 边相关 有效位点',
                [[k,v['static_meV'],v['dynamic_meV'],v['corrected_meV'],v['edge_correlation'],v['neff']] for k,v in x['stats'].items()]))
            h.append('<details><summary>按跃迁边距离统计的能量相关</summary>'+table('方案 距离下限/Å 边数 C(r)',[[k,z['from_A'],z['count'],z['C']] for k,v in x['stats'].items() for z in v['spatial']])+'</details>')
            h.append('<small>结构描述符 '+fmt(x['descriptors'] or '未提供结构文件')+'</small>')
        if summary:
            h.append('<p>'+fmt(x['notes'])+'</p>')
        h.append('</section>')
    if 'ip' in r:
        h.append('<section><h2>电离能波动复核</h2>分子数及构象数见下表。按表内分子均值和标准差合并，单位 meV。')
        h.append(table('环境 分子 构象 分子均值间标准差 帧内动态 校正后静态',[[k,v['molecules'],v['observations'],v['static_meV'],v['dynamic_meV'],v['corrected_meV']] for k,v in r['ip'].items()]))
        h.append('<p>按各分子平均采样帧数校正。嵌入值包含环境能量贡献，两者之差不能直接用作额外静态无序。</p></section>')
    for x in r['sizes']:
        h.append('<section><h2>'+fmt(x['material'])+' · D 方案尺寸检查</h2>'+('达到平台判据' if x['plateau'] else '未确认平台'))
        h.append(table('分子数 形貌数 几何均值 log标准误 最小有效位点 相邻变化筛查量',[[p[k] for k in ('n','count','geomean','log_se','min_neff','change_bound')] for p in x['points']])+'</section>')
    h.append('<section>low_neff 表示有效位点少于 20。static_unresolved 表示扣除帧数贡献后未分辨出静态方差。主要响应表示模型敏感性，单一形貌结果不能证明分子类别的普适规律。')
    for e in r['errors']:
        h.append('<p>'+fmt(e)+'</p>')
    return ''.join(h)+'</section></html>'


def run(source,out,summary=False,ip=None,tol=.1):
    if not 0<tol<1:
        raise ValueError('tolerance must lie between 0 and 1')
    source=Path(source).resolve()
    with source.open(encoding='utf-8-sig') as f:
        rows=list(csv.DictReader(f))
    if not rows:
        raise ValueError('empty input')
    r=dict(version=__version__,mode='summary_tables' if summary else 'network',rows=[],errors=[],sizes=[],
           manifest_sha256=digest(source))
    for i,row in enumerate(rows,2):
        try:
            if summary:
                mu={k:float(row[k]) if row[k].strip() else None for k in 'ABCD'}
                neff=float(row['neff_D']) if row.get('neff_D') else None
                result=dict(material=row['material'],replicate=row['source'],mu=mu,factors=factorial(mu),
                    notes=row['notes'],neff_D=neff,warnings=['low_neff'] if neff is not None and neff<20 else [])
            else:
                result=network(row,source.parent)
            result['inputs']=row
            json.dumps(result,allow_nan=False)
            r['rows'].append(result)
        except Exception as exc:
            r['errors'].append(f'row {i}: {exc}')
    if not summary and not r['errors']:
        try:
            r['sizes']=convergence(r['rows'],tol)
        except ValueError as exc:
            r['errors'].append(str(exc))
    if ip:
        with Path(ip).open(encoding='utf-8-sig') as f:
            arr=list(csv.DictReader(f))
        r['ip_input']=arr
        r['ip']={k:widths([float(x[k+'_eV'])*1000 for x in arr],[float(x[k+'_sd_meV']) for x in arr],
                          [int(x['frames']) for x in arr]) for k in ['gas','embedded']}
    Path(out).mkdir(exist_ok=True,parents=True)
    dest=Path(tempfile.mkdtemp(prefix='design_',dir=str(Path(out).resolve())))
    (dest/'results.json').write_text(json.dumps(r,allow_nan=False,ensure_ascii=False,indent=1),encoding='utf8')
    with (dest/'summary.csv').open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f)
        fields='conf_effect electro_effect interaction eta dominant'.split()
        w.writerow(['material','replicate',*'ABCD',*fields,'warnings'])
        for x in r['rows']:
            w.writerow([_safe(x['material']),_safe(x['replicate']),*[x['mu'][k] for k in 'ABCD'],
                        *[x['factors'].get(k) for k in fields],'|'.join(x['warnings'])])
    path=dest/'report.html'
    path.write_text(page(render(r)),encoding='utf8')
    archive('film_design',dest,['results.json','summary.csv','report.html'],r['errors'])
    return path,r


def command(a):
    path,r=run(a.source,a.out,a.summary,a.ip_stats,a.tol)
    print(path)
    if r['errors']:
        raise ValueError(str(r['errors']))


def register(sub):
    p=sub.add_parser('film-design',help='Factorial hole transport, IP statistics and morphology size checks')
    p.add_argument('source',help='manifest CSV')
    p.add_argument('--summary',action='store_true',help='read a scalar contrast table')
    p.add_argument('--ip-stats',help='per-molecule vertical IP means and SD in CSV format')
    p.add_argument('--out',required=True,help='output directory')
    p.add_argument('--tol',type=float,default=.1,help='relative size tolerance')
    p.set_defaults(func=command)
