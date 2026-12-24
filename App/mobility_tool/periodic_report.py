"""Portable, self-contained report. Treat all filenames as untrusted text."""
from html import escape
import json
from ._report_text import page


def render(report):
    data=json.dumps({k:report[k] for k in ('rows','errors')},ensure_ascii=False,allow_nan=False).replace('<',r'\u003c')
    static=[]
    for r in report['rows']:
        values=[r['name'],r['carrier'],str(r['rank'])+' / '+str(r['rank50']),r['plane'],
                f"{100*r['lost_power']:.2f}%",*[r.get(k,{}).get('principal',[None])[0] for k in ('full','layer')],
                r.get('delta_pct'),r.get('tensor_pct'),r['selected']]
        static.append('<tr>'+''.join('<td>'+('—' if v is None else f'{v:.5g}' if isinstance(v,float) else escape(str(v)))+'</td>' for v in values)+'</tr>')
    return page(PAGE).replace('@DATA@',data).replace('@STATIC@',''.join(static)).replace('@VERSION@',escape(report['version']))


PAGE=r'''<!doctype html><html lang="zh"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1"><title>Mobilis · 三维周期输运</title>
<style>
*{box-sizing:border-box}body{background:#f1f5f5;color:#172e40;font:15px/1.6 system-ui;margin:0 auto;max-width:1300px;padding:24px}header,article,section{background:white;border-radius:14px;padding:20px;margin-bottom:16px}
header{background:#103346;color:white}h1,h2,p{margin:4px 0 10px}h1{font-size:26px}h2{font-size:18px}small{color:#72e0c5;letter-spacing:2px}input,select{font:inherit;padding:6px;border:1px solid #bdcfce;border-radius:6px;max-width:100%}
table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;white-space:nowrap}td,th{text-align:right;padding:8px;border-bottom:1px solid #dee7ea}td:first-child,th:first-child{text-align:left}tbody tr{cursor:pointer}tr:hover,.active{background:#dff5ed}th{position:sticky;top:0;background:#ebf2f4}b{color:#047665}.high{color:#b03b12;font-weight:bold}#scroll{max-height:47vh;overflow:auto}article{display:grid;grid-template-columns:1fr 1fr;gap:12px}pre{font-size:13px;overflow:auto}article>div{min-width:0;overflow-wrap:anywhere}canvas{width:100%;max-width:390px;display:block;margin:auto}#errors{white-space:pre-wrap;color:#ab3b20}button{color:inherit;border:none;background:none;font:inherit;cursor:pointer} @media(max-width:780px){article{display:block}body{padding:8px}}
</style>
<header><small>MOBILIS &nbsp; / &nbsp; @VERSION@</small><h1>三维周期输运与网络维度</h1>
<div id="counts"></div></header>
<section><input id="search" placeholder="查找晶体或模型" aria-label="查找晶体或模型">
<select id="car" aria-label="载流子"><option value="">全部载流子</option><option value="electron">电子</option><option value="hole">空穴</option></select>
<select id="pick" aria-label="计算选择"><option value="">全部选择</option><option value="full">保留全网</option><option value="layer">可用层内</option><option value="none">未计算</option></select>
<p>按 |Δμ₁| 降序排列。点击晶体名查看张量与方向。迁移率单位为 cm² V⁻¹ s⁻¹。</p>
<div id="scroll"><table><thead><tr><th>结构</th><th>载流子</th><th>全秩 / 强键秩</th><th>候选层</th><th>排除权重</th><th>全网 μ₁</th><th>层内 μ₁</th><th>Δμ₁</th><th>张量差</th><th>选择</th></tr></thead><tbody id="rows">@STATIC@</tbody></table></div></section>
<noscript>静态表的 Δμ₁ 和张量差均为百分数。请在浏览器中启用 JavaScript 查看方向图和错误详情。</noscript><article><div><h2 id="name"></h2><div id="params"></div><pre id="matrix"></pre><div id="flags"></div></div>
<div id="plot"><h2>方向迁移率</h2><select id="plane" aria-label="笛卡尔截面"><option>xy</option><option>xz</option><option>yz</option></select>　<b>全网</b>　<span class="high">层内</span><canvas width="600" height="600" id="chart"></canvas><div id="scale"></div></div></article>
<section><h2>读图说明</h2>
<p>周期秩表示闭合路径可跨越的独立晶格方向数。强键秩取均方根耦合达到峰值 50% 的子网。排除权重按 J² + σ² 计算。</p>
<p>Δμ₁ = 100 × (层内 μ₁ / 全网 μ₁ − 1) %。张量差采用相对 Frobenius 范数。两个网络共享超胞和无序样本。空白项以横线表示。选择由拓扑和数值阈值共同决定。</p>
<p>CIF_EHT 使用静态结构与假设无序。CEDS_MD 使用导出的耦合统计量，覆盖范围受输入键集限制。数值用于模型筛查，绝对值需检查超胞与采样收敛。主轴为笛卡尔单位向量，简并时方向不唯一。</p><div id="errors"></div></section>
<script>
const data=@DATA@, el=id=>document.getElementById(id), put=(id,x)=>el(id).textContent=x,
fmt=x=>x==null?'—':Number(x).toPrecision(5), pct=x=>x==null?'—':x.toFixed(2)+'%',
choice={full:'全网',layer:'层内',none:'—'}, carrier={electron:'电子',hole:'空穴'};
let current;
function paint(){
 let r=current,axes=el('plane').value.split('').map(c=>'xyz'.indexOf(c)),[a,b]=axes,
 ctx=el('chart').getContext('2d'),max=Math.max(r.full.principal[0],r.layer?.principal[0]||0)||1;
 ctx.clearRect(0,0,600,600);ctx.strokeStyle='#bccdd4';ctx.lineWidth=1.5;
 for(let rad of [65,130,195,260]){ctx.beginPath();ctx.arc(300,300,rad,0,2*Math.PI);ctx.stroke()}
 ctx.beginPath();ctx.moveTo(30,300);ctx.lineTo(570,300);ctx.moveTo(300,30);ctx.lineTo(300,570);ctx.stroke();
 ctx.font='24px sans-serif';ctx.fillText('xyz'[a],575,306);ctx.fillText('xyz'[b],294,22);
 for(let k of ['full','layer']){
 if(!r[k])continue;
 let m=r[k].tensor;ctx.beginPath();ctx.lineWidth=4;ctx.strokeStyle=k==='full'?'#047665':'#b03b12';ctx.setLineDash(k==='full'?[]:[10,6]);
 for(let i=0;i<=360;i++){let x=Math.cos(i*Math.PI/180),y=Math.sin(i*Math.PI/180),d=260*(x*x*m[a][a]+y*y*m[b][b]+2*x*y*m[a][b])/max;
 ctx.lineTo(300+d*x,300-d*y)}ctx.stroke()
 }ctx.setLineDash([]);put('scale','径向值 uᵀμu，外圈 = '+fmt(max))
}
function detail(r,tr){
 if(current?.tr)current.tr.classList.remove('active');
 current=r;el('plot').hidden=!r?.full;
 if(!r){for(let id of ['name','params','matrix','flags'])put(id,'');put('name','无匹配记录');return}
 r.tr=tr;tr.classList.add('active');put('name',r.name+' · '+carrier[r.carrier]);
 put('params',[r.model,r.engine||r.mode,...(r.engine==='sparse'?['探针 '+r.probes,'迹 SE（张量） '+fmt(r.trace_se_mu),'积分截断 '+r.tail]:[]),r.T_K+' K','ℏ/τ '+r.energy_meV+' meV','σ/|J| '+r.relative_sigma,r.mode,r.rule,
 '保留 '+r.retained+'/'+r.total+' 键','35/50/70% 秩 '+['35','50','70'].map(x=>Math.max(...r.strong_ranks[x])).join('/'),
 ...(r.full?[r.sizes.join('×')+' 晶胞',r.n_real+' 样本','种子 '+r.seed,'位点 σ '+r.site_meV+' meV','配对差标准误 '+fmt(r.paired_se)]:[])].join(' · '));
 const line=v=>v.map(x=>fmt(x).padStart(12)).join('');
 put('matrix',['full','layer'].filter(k=>r[k]).map(k=>choice[k]+' 主值\n'+line(r[k].principal)+'\n张量\n'+r[k].tensor.map(line).join('\n')+'\n主轴（每行一条）\n'+r[k].directions.map(line).join('\n')).join('\n\n'));
 put('flags',[...r.flags,...r.warnings].join(' · '));if(r.full)paint()
}
function refresh(){
 let rows=data.rows.filter(r=>(r.name+' '+r.model).toLowerCase().includes(el('search').value.toLowerCase())&&(!el('car').value||el('car').value===r.carrier)&&(!el('pick').value||el('pick').value===r.selected));
 put('counts',rows.length+' 组  /  全网 '+rows.filter(r=>r.selected==='full').length+'  /  层内 '+rows.filter(r=>r.selected==='layer').length+'  /  |Δμ₁| ≥ 10% 共 '+rows.filter(r=>Math.abs(r.delta_pct)>=10).length+'  /  批次错误 '+data.errors.length);
 let body=el('rows');body.replaceChildren();
 for(let r of rows){let tr=body.insertRow();tr.onclick=()=>detail(r,tr);
 let btn=document.createElement('button');btn.textContent=r.name;tr.insertCell().append(btn);
 for(let x of [carrier[r.carrier],r.rank+' / '+r.rank50,r.plane,pct(100*r.lost_power),fmt(r.full?.principal[0]),fmt(r.layer?.principal[0]),pct(r.delta_pct),pct(r.tensor_pct),choice[r.selected]])tr.insertCell().textContent=x;
 if(Math.abs(r.delta_pct)>=10)tr.cells[7].className='high'}
 detail(rows[0],body.firstChild)
}
data.rows.sort((a,b)=>Math.abs(b.delta_pct||0)-Math.abs(a.delta_pct||0));
for(let id of ['search','car','pick'])el(id).oninput=refresh;
el('plane').onchange=paint;put('errors',data.errors.map(e=>e.join(' / ')).join('\n'));refresh();
</script></html>'''
