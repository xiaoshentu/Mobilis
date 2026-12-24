"""Self-contained report. Escape all user data, including CIF names."""
from html import escape


def fmt(x):
    return '—' if x is None else f'{100*x:.2f}%'


def render(report):
    rows=report['rows']
    labels=dict(increased_loss='排除权重上升',layer_loss='超过筛查阈值',rank_drop='层内降维',
                bonds_changed='键集合变化',plane_changed='平面变化',finite_component='有限分量',
                source_notes='结构备注',omitted_sites='部分位点未纳入',no_signal='零耦合',
                replay_difference='主值偏差')
    def priority(r):
        return bool(set(r['flags']) & {'layer_loss','increased_loss','rank_drop','finite_component',
                                      'no_signal','replay_difference','omitted_sites'})
    def cells(values):
        return ''.join('<td>'+escape(str(x))+'</td>' for x in values)
    def delta(x):
        return '—' if x is None else f'{x:+.2f}%'
    def row(r):
        f=r['flags']
        mode='urgent' if priority(r) else ('check' if f else 'ok')
        car='空穴' if r['carrier']=='hole' else '电子'
        details=[f"#{r['network_id']} · {r['input']} · {r['model']} · {r['sites']} 个位点",
                 f"旧版随机重标记后改变 {r['legacy_changes']}/{r['image_tests']} 次。现版通过 {r['image_tests']} 次重标记和 6 次轴排列的维度检查。",
                 f"各位点的全网维度 {r['rank_per_site']}，选层后 {r['layer_ranks']}。",
                 '按峰值的 35% / 50% / 70% 筛选，各位点的维度分别为 '+' / '.join(str(x) for x in r['strong_ranks'].values())]
        if r['duplicate_of']:
            details.append(f"与记录 #{r['duplicate_of']} 具有相同几何指纹。")
        if 'replay' in r:
            h=r['replay']
            details.append(f"存档与复算 · {h['T_K']:g} K · {h['energy_meV']:g} meV · {h['realizations']} 个样本 · 种子 {h['seed']}")
            for i in range(2):
                details.append(f"μ{i+1}　{h['archived'][i]:.5f} → {h['recomputed'][i]:.5f} cm² V⁻¹ s⁻¹　{delta(h['delta_pct'][i])}")
        details.extend(r['notes'])
        if 'increased_loss' in f:
            details.append('优先核对新增排除键的几何与耦合，检查跨层连接，再比较候选平面。')
        if 'replay_difference' in f:
            details.append('核对结构、温度、位点顺序、能量和无序样本。历史文件保持不变。')
        summary=' · '.join(labels[k] for k in f) or '未触发筛查'
        if 'replay' in r:
            h=r['replay']
            summary+=f"　μ₁ {h['archived'][0]:.3f} → {h['recomputed'][0]:.3f}"
        desc=''.join('<p>'+escape(x)+'</p>' for x in details)
        bonds=''.join('<tr>'+cells([e['edge'],e['group'],f"{e['i']}→{e['j']}",e['raw'],e['reduced'],
                                     f"{e['abs_J_meV']:.3f}",'✓' if e['old'] else '—','✓' if e['new'] else '—'])+'</tr>'
                      for e in r['bonds_detail'])
        fields=[r['name'],car,r['old_plane']+' → '+r['new_plane'],f"{r['old_count']} → {r['new_count']} / {r['bonds']}",
                fmt(r['old_loss']),fmt(r['new_loss']),f"{r['rank']} / {r['rank50']}"]
        tags=[mode,r['carrier']]
        if r['added'] or r['removed']:tags.append('change')
        if 'increased_loss' in f:tags.append('increase')
        if 'replay' in r:tags.append('replay')
        if r['model']=='CIF_EHT':tags.append('screen')
        if r['duplicate_of']:tags.append('duplicate')
        return f"""<tbody data-tags="{' '.join(tags)}" class="{mode}"><tr>{cells(fields)}
<td><button aria-expanded="false">{escape(summary)}</button></td></tr>
<tr hidden><td colspan="8"><section>{desc}<table><thead><tr><th>边号</th><th>键组</th><th>位点</th><th>原标签</th>
<th>约化标签</th><th>|J| / meV</th><th>旧版</th><th>现版</th></tr></thead><tbody>{bonds}</tbody></table></section></td></tr></tbody>"""
    errors=''.join('<p>'+escape(e['input']+' · '+e['error'])+'</p>' for e in report['errors'])
    ordered=sorted(rows,key=lambda r: ('replay' not in r,not priority(r),-(r['new_loss'] or 0),r['name']))
    body=''.join(row(r) for r in ordered)
    stats=[('输入网络',len(report['networks'])),('几何指纹',report['unique_geometry']),
           ('载流子记录',len(rows)),('优先复核',sum(map(priority,rows))),('失败或异常',len(report['errors']))]
    cards=''.join(f'<div>{k}<b>{v}</b></div>' for k,v in stats)
    return """<!doctype html><html lang="zh"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Mobilis · 输运网络审计</title><style>
*{box-sizing:border-box}body{background:#f1f5f7;color:#19354b;font:15px/1.55 system-ui,sans-serif;margin:0}
main{max-width:1450px;margin:auto;padding:3vw}header{font-weight:700;letter-spacing:2px;color:#0c736e}
h1{margin:6px 0;font-size:30px}aside{display:grid;grid-template-columns:repeat(auto-fit,minmax(120px,1fr));gap:10px;margin:20px 0}
aside div{padding:13px 20px;border-radius:12px;background:white;border:1px solid #dde6ea}
aside b{display:block;font-size:26px}aside div:nth-child(4) b,.urgent button,article{color:#ad3626}
nav{display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin:18px 0}
input,select{font:inherit;color:inherit;border:1px solid #c6d6dc;border-radius:8px;padding:9px;background:white}
input{width:min(100%,320px)}.scroll{overflow:auto;max-height:67vh;border-radius:10px}
table{width:100%;border-collapse:collapse;background:white;font-size:14px;font-variant-numeric:tabular-nums}
th,td{text-align:left;white-space:nowrap;padding:12px;border-bottom:1px solid #dde7ea}
th{background:#183c50;color:white;position:sticky;top:0;z-index:1}
td:first-child{font-weight:650;white-space:normal;overflow-wrap:anywhere;min-width:140px}
button{cursor:pointer;border:0;color:#196261;font:inherit;font-weight:600;text-align:left;background:none;white-space:normal;min-width:190px}
button:before{content:'＋ ' }button[aria-expanded=true]:before{content:'− '}button:hover{text-decoration:underline}
tr:hover{background:#f6fafb}section{background:#edf6f6;padding:12px 20px;white-space:normal;font-weight:400}
section p{margin:4px 0}section th{position:static;background:#50717d}section td{padding:6px 10px}
small{color:#446071}#count{margin-left:auto}article{overflow-wrap:anywhere}
@media print{.scroll{max-height:none;overflow:visible}nav{display:none}th{position:static}table{font-size:10px}td,th{padding:4px}}
</style><main><header>MOBILIS　/　"""+escape(report['version'])+"""</header>
<h1>晶体输运网络审计</h1>对照 v2.17.0 和现行选层规则。点击最后一列查看每条键、结构备注和复算结果。
<aside>"""+cards+"""</aside><article>"""+errors+"""</article>
<small>排除权重为选层时排除的 ΣJ² 占全网的比例，筛查阈值 """+fmt(report['loss_limit'])+"""。此比例不等于迁移率误差。
维度列显示完整网络与 |J| ≥ 50% 峰值子网的最大周期秩。红色项需优先复核。历史记录与 CIF 静态筛查分开计数。</small>
<nav><input id="query" aria-label="搜索晶体" placeholder="输入晶体名称"><select id="mode" aria-label="筛选">
<option value="">全部记录</option><option value="urgent">优先复核</option><option value="increase">排除权重上升</option>
<option value="change">键集合变化</option><option value="replay">历史复算</option><option value="screen">CIF 静态筛查</option>
<option value="duplicate">重复几何指纹</option></select>
<select id="carrier" aria-label="载流子"><option value="">两类载流子</option><option value="hole">空穴</option><option value="electron">电子</option></select>
<span id="count"></span></nav><div class="scroll"><table><thead><tr><th>晶体</th><th>载流子</th><th>平面</th><th>保留键 / 总键</th>
<th>旧排除权重</th><th>现排除权重</th><th>维度</th><th>复核与明细</th></tr></thead>"""+body+"""</table></div>
<script>
const el=id=>document.getElementById(id),items=Array.from(document.querySelectorAll('tbody[data-tags]'));
function apply(){let n=0;for(const t of items){
const tags=t.dataset.tags.split(' ');t.hidden=!t.rows[0].cells[0].textContent.toLowerCase().includes(el('query').value.toLowerCase().trim())||
['mode','carrier'].some(id=>el(id).value&&!tags.includes(el(id).value));if(!t.hidden)n++}
el('count').textContent=n+' / '+items.length+' 条'}
for(const t of items){let b=t.querySelector('button');b.onclick=()=>{let r=t.rows[1];r.hidden=!r.hidden;b.setAttribute('aria-expanded',String(!r.hidden))}}
document.querySelector('nav').oninput=apply;apply();
</script></main></html>"""
