"""Offline scan report, with physical units and explicit rejection reasons."""
from pathlib import Path
import csv
import json
import tempfile
from html import escape
from .audit_batch import _safe
from ._report_text import page

REASONS=dict(trace='随机迹误差过大',insufficient='尺寸或种子不足',nonpositive='极限非正',model_spread='模型分歧',
             sampling='采样误差大',holdout='最大尺寸预测偏差大',window='拟合窗口敏感',
             residual='残差大',long_range='外推距离过大')


def chart(row):
    points=row['points']
    hi=max(p['principal'][0]+2*p['se'][0] for p in points)*1.08
    lo=min(0,min(p['principal'][0]-2*p['se'][0] for p in points))
    x=lambda i: 300 if len(points)==1 else 62+488*i/(len(points)-1)
    y=lambda v: 178-150*(v-lo)/(hi-lo)
    coords=' '.join(f"{x(i)},{y(p['principal'][0])}" for i,p in enumerate(points))
    svg=['<svg viewBox="0 0 610 217" role="img" aria-label="不同超胞边长对应的最大主迁移率，误差棒为两倍标准误">',
         f'<polyline points="{coords}" fill="none" stroke="#007c79" stroke-width="2"/>']
    for i,p in enumerate(points):
        a=x(i)
        b=p['principal'][0]
        w=2*p['se'][0]
        svg.append(f'<path d="M{a} {y(b-w)} V{y(b+w)}" stroke="#ab4800" stroke-width="3"/>'
                   f'<circle cx="{a}" cy="{y(b)}" r="4" fill="#007c79"/>'
                   f'<text x="{a}" y="{y(b+w)-9}">{b:.4g}</text><text x="{a}" y="205">L={p["L"]}</text>')
    return ''.join(svg)+'</svg>'


def render(r):
    cfg=r['settings']
    parts=['''<!doctype html><html lang="zh"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Mobilis · 有限尺寸</title>
<style>body{font:16px/1.65 system-ui;background:#eef3f4;color:#183747;max-width:990px;margin:auto;padding:18px}header,article{background:white;border-radius:14px;margin-bottom:20px;padding:22px;overflow:auto}header{background:#15394a;color:white}h1,h2{margin:0;font-size:1.35em}b{color:#08736d}strong{color:#a64213}svg{display:block;max-width:670px;width:100%;margin:auto;text-anchor:middle;fill:#15394a}table{width:100%;font-variant-numeric:tabular-nums;white-space:nowrap;text-align:right}th,td{padding:5px 9px;border-bottom:1px solid #dfe7e8}summary{cursor:pointer}small{overflow-wrap:anywhere}</style>
<header><h1>Mobilis · 三维输运有限尺寸检查</h1>''',
    f"v{escape(r['version'])}　{len(r['rows'])} 组　{len(r['errors'])} 个错误　容差 {cfg['tolerance']:.1%}<br>",
    f"引擎 {cfg['engine']}　稀疏模式探针 {cfg['probes']}　积分截断 {cfg['tail']}<br>每个尺寸 {len(cfg['seeds'])} 个种子 × {cfg['n_real']} 个构型　ℏ/τ = {cfg['energy']} meV　静态相对无序 {cfg['sigma']}　位点 σ = {cfg['site_meV']} meV",
    '<p>曲线为全网络 μ₁，竖线为 ±2 SE。迁移率单位 cm² V⁻¹ s⁻¹。平台检查同时考虑最大主值与张量，经验外推只针对 μ₁。外推区间反映模型和抽样敏感性。</p>静态 CIF_EHT 用于筛查。CEDS_MD 使用输入统计量。结果受键集、采样与尺寸范围限制。</header>']
    for e in r['errors']:
        parts.append('<strong>'+escape(str(e))+'</strong><br>')
    for row in r['rows']:
        a=row['estimate']
        verdict=(f"<b>μ₁ 外推 {a['mu1']:.5g}　范围 {a['low']:.5g} – {a['high']:.5g}</b>" if a else
                 '<strong>暂不采纳外推值 · '+'，'.join(REASONS[i] for i in row['reasons'])+'</strong>')
        state='达到平台判据' if row['plateau'] else '未确认平台'
        parts.append(f"<article><h2>{escape(row['name'])} · "+('电子' if row['carrier']=='electron' else '空穴')+
                     f"</h2>{row['model']}　{row['T_K']} K　周期秩 {row['rank']}　{state}<br>{verdict}")
        parts.append(chart(row))
        parts.append('<table><tr><th>引擎</th><th>L</th><th>μ₁</th><th>SE₁</th><th>迹 SE（张量）</th><th>μ₂</th><th>μ₃</th><th>主值变化上界*</th><th>张量变化上界*</th></tr>')
        for p,step in zip(row['points'],[None]+row['steps']):
            vals=[p['engine'],str(p['L'])]+[f'{x:.5g}' for x in [p['principal'][0],p['se'][0],p['trace_se_mu'],*p['principal'][1:]]]
            vals+=([f"{step[k]:.2%}" for k in ('mu_bound','tensor_bound')] if step else ['—','—'])
            parts.append('<tr>'+''.join('<td>'+v+'</td>' for v in vals)+'</tr>')
        parts.append('</table><small>* 相邻尺寸差加两倍合成标准误，再除以后一个尺寸的值或张量范数。该筛查量并非严格统计上界。</small>')
        if row['models']:
            parts.append('<details><summary>查看候选模型诊断（含被拒绝的拟合）</summary>')
            for m in row['models']:
                parts.append(f"1/L^{m['power']}　截距 {m['limit']:.5g}　SE {m['se']:.4g}　留出偏差 {m['holdout']:.4g}　窗口偏差 {m['drop_first']:.4g}<br>")
            parts.append('</details>')
        parts.append('<small>'+escape(' · '.join(row['warnings']))+'</small></article>')
    return ''.join(parts)+'</html>'


def save(report,records,out):
    folder=Path(tempfile.mkdtemp(prefix='scan_',dir=str(out.resolve())))
    for name,obj in [('results',report),('inputs',records)]:
        (folder/(name+'.json')).write_text(json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=1),encoding='utf8')
    with (folder/'sizes.csv').open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f)
        w.writerow('record name carrier engine trace_se_mu L mu1 mu2 mu3 se1 se2 se3 plateau accepted_limit low high reasons'.split())
        for r in report['rows']:
            a=r['estimate'] or {}
            for p in r['points']:
                w.writerow([r['record'],_safe(r['name']),r['carrier'],p['engine'],p['trace_se_mu'],p['L'],*p['principal'],*p['se'],r['plateau'],
                            a.get('mu1'),a.get('low'),a.get('high'),'|'.join(r['reasons'])])
    path=folder/'report.html'
    path.write_text(page(render(report)),encoding='utf8')
    from .result_archive import archive
    archive('sizes',folder,['results.json','inputs.json','sizes.csv','report.html'],report['errors'])
    return path
