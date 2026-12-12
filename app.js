const $ = id => document.getElementById(id);
const esc = value => String(value ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt = n => Number(n || 0).toLocaleString('zh-CN', {maximumFractionDigits:2});
const samples = ['LC_1','LC_3'];
const fungusColors = ['#d86e27','#a349a0','#446bcc'];
const groupColors = ['#e07836','#8d59b1','#bd4a67','#5a8eb3','#57916b','#aa883c','#96756f','#5e5bb5'];
const hostGroupColors = ['#16667f','#de893d','#429b78','#9765a4','#ba4863','#4c7fc1'];
const state = {tab:'module',feature:null,resolution:'bin50',metric:'rate',sampleView:'both',scaleMode:'q99',hostCluster:false,fungalGenes:['FGSG_08811'],fungalTotal:false,fungalFoci:true,fungalClusters:false,outsideTissue:false,fungalStyle:'ring',fungalOpacity:45,fungalMinMid:0,fungalHidden:false,linkViews:false,selected:null};
const data = {manifest:null,genes:null,catalog:[],catalogMap:new Map(),fungalCatalog:null,points:{},scores:{},fungi:{},values:{},spatialIndex:{},fungalIndex:{}};
const fileCache = new Map(); const shardCache = new Map(); const shardPending = new Map(); const computedCache = new Map();
let runId=0, hostCap=1, loading=true, legendMetrics={}, toastTimer, activeFungalFilter='all';

async function readGzip(url, cache=true) {
  if (cache && fileCache.has(url)) return fileCache.get(url);
  const p = (async()=>{
    const r=await fetch(url); if(!r.ok) throw new Error(`数据读取失败 (${r.status}): ${url}`);
    let bytes=new Uint8Array(await r.arrayBuffer());
    let text;
    if(bytes[0]===31 && bytes[1]===139){
      if(typeof DecompressionStream==='undefined') throw new Error('请使用较新版本的 Chrome、Edge 或内置浏览器');
      text=await new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))).text();
    } else text=new TextDecoder().decode(bytes);
    return JSON.parse(text);
  })();
  if(cache) fileCache.set(url,p);
  try{return await p;}catch(e){fileCache.delete(url);throw e;}
}
function status(message,busy=false,error=false){$('status').textContent=message;$('status').className='status'+(busy?' busy':'')+(error?' error':'');}
function toast(message){$('toast').textContent=message;$('toast').hidden=false;clearTimeout(toastTimer);toastTimer=setTimeout(()=>$('toast').hidden=true,4000);}
function download(blob,name){let a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);}
function geneName(i){return data.genes.names?.[i] || '';}
function featureLabel(f){return f.displayName||f.name||f.id;}
function getFeature(id){return data.catalogMap.get(id)||null;}
function currentGeneIndices(){return state.feature?.genes||[];}
function addNonRrnaCounts(fungus, rrnaIds) {
  const counts = Int32Array.from(fungus.points.total);
  for (const id of rrnaIds) {
    const gene = fungus.genes[id];
    if (!gene) continue;
    gene.i.forEach((i, n) => { counts[i] -= gene.v[n]; });
  }
  if (counts.some(n => n < 0)) throw new Error('真菌非 rRNA 计数校验失败');
  fungus.points.nonRrna = counts;
}
function passSupport(points, i) {
  return i !== undefined && points.nonRrna[i] >= state.fungalMinMid;
}
function inRegion(points, i) {
  return state.outsideTissue || Boolean(points.inTissue[i]);
}
function thresholdText() {
  return state.fungalMinMid ? `非 rRNA ≥ ${state.fungalMinMid} MID/格` : '0（全部）';
}
function updateSupportSummary() {
  const selected = samples.filter(s => state.sampleView === 'both' || state.sampleView === s);
  const parts = selected.map(s => {
    const p = data.fungi[s].points;
    let eligible = 0, retained = 0;
    for (let i = 0; i < p.total.length; i++) {
      if (!inRegion(p, i)) continue;
      eligible++;
      if (passSupport(p, i)) retained++;
    }
    return `${s} ${fmt(retained)} / ${fmt(eligible)} 格`;
  });
  $('supportSummary').textContent = `当前范围内达到阈值的真菌阳性 Bin50 · ${parts.join('　')}。按每格真菌非 rRNA 总 MID 筛选；F 轮廓为原始参照。`;
  $('fungalMinMidValue').textContent = thresholdText();
  $('fungalMinMid').setAttribute('aria-valuetext', thresholdText());
}
function inputState(){
  for(const id of ['resolution','metric','sampleView','scaleMode','fungalStyle']) state[id]=$(id).value;
  for(const id of ['fungalTotal','fungalFoci','fungalClusters','outsideTissue','fungalHidden','linkViews']) state[id]=$(id).checked;
  state.fungalMinMid=Number($('fungalMinMid').value);
  state.fungalOpacity=Number($('fungalOpacity').value);
  $('fungalOpacityValue').textContent=state.fungalOpacity+'%';
}
function saveState(){
  let p=new URLSearchParams({feature:state.hostCluster?'host_clusters':state.feature?.id||'',resolution:state.resolution,metric:state.metric,sample:state.sampleView,scale:state.scaleMode,fg:state.fungalGenes.join(','),total:+state.fungalTotal,foci:+state.fungalFoci,clusters:+state.fungalClusters,outside:+state.outsideTissue,fgstyle:state.fungalStyle,fgopacity:state.fungalOpacity,minmid:state.fungalMinMid,fghide:+state.fungalHidden});
  history.replaceState(null,'','#'+p.toString());
}
function restoreState(){
  const p=new URLSearchParams(location.hash.slice(1));
  for(const [key,param] of [['resolution','resolution'],['metric','metric'],['sampleView','sample'],['scaleMode','scale'],['fungalStyle','fgstyle']]){
    const v=p.get(param);if(v && [...$(key).options].some(o=>o.value===v)){$(key).value=v;state[key]=v;}
  }
  for(const [key,param] of [['fungalTotal','total'],['fungalFoci','foci'],['fungalClusters','clusters'],['outsideTissue','outside'],['fungalHidden','fghide']]) if(p.has(param)){$(key).checked=p.get(param)==='1';state[key]=$(key).checked;}
  if (p.has('minmid')) {
    const minMid = Number(p.get('minmid'));
    if (Number.isInteger(minMid)) state.fungalMinMid = Math.max(0, Math.min(Number($('fungalMinMid').max), minMid));
  }
  $('fungalMinMid').value = state.fungalMinMid;
  if(p.has('fgopacity')&&Number.isFinite(Number(p.get('fgopacity'))))state.fungalOpacity=Math.max(0,Math.min(100,Number(p.get('fgopacity'))));
  $('fungalOpacity').value=state.fungalOpacity;$('fungalOpacityValue').textContent=state.fungalOpacity+'%';
  if(p.has('fg')) state.fungalGenes=p.get('fg').split(',').filter(id=>data.fungalCatalog.genes.some(g=>g.id===id)).slice(0,3);
  if(!getExpressionGroups().length){state.fungalClusters=false;$('fungalClusters').checked=false;}
  const f=p.get('feature');
  if(f==='host_clusters'){state.hostCluster=true;state.feature=getFeature('GO:0050832')||data.catalog[0];}
  else if(f?.startsWith('TraesCS')){const i=data.genes.ids.indexOf(f);if(i>=0)state.feature={id:f,name:geneName(i)||f,displayName:f,kind:'gene',genes:[i],listedGenes:1};}
  else state.feature=getFeature(f)||getFeature('GO:0050832')||data.catalog[0];
  if(!state.feature)state.feature=getFeature('GO:0050832')||data.catalog[0];
  $('metric').disabled=state.hostCluster;
}

function renderLibrary(){
  if(!data.genes)return;
  const q=$('hostSearch').value.trim().toLowerCase();let candidates=[];
  if(state.tab==='gene'){
    if(!q){
      const ids=['TraesCS2D02G033100','TraesCS3B02G293200','TraesCS3D02G260300'];
      candidates=ids.map(id=>data.genes.ids.indexOf(id)).filter(i=>i>=0).map(i=>({id:data.genes.ids[i],displayName:data.genes.ids[i],name:geneName(i),kind:'gene',genes:[i],listedGenes:1}));
    }else{
      for(let i=0;i<data.genes.ids.length;i++){if((data.genes.ids[i]+' '+geneName(i)).toLowerCase().includes(q))candidates.push({id:data.genes.ids[i],displayName:data.genes.ids[i],name:geneName(i),kind:'gene',genes:[i],listedGenes:1});}
    }
  }else{
    candidates=data.catalog.filter(f=>f.kind===state.tab);
    if(state.tab==='module' && !q){let broad=getFeature('GO:0006952');if(broad)candidates=[broad,...candidates];}
    if(q)candidates=candidates.filter(f=>(f.id+' '+featureLabel(f)+' '+f.name+' '+(f.termIds||[]).join(' ')).toLowerCase().includes(q));
  }
  $('libraryCount').textContent=state.tab==='gene'&&!q?`${fmt(data.genes.ids.length)} 个基因可搜索`:`${fmt(candidates.length)} ${state.tab==='gene'?'个基因':'个条目'}`;
  let root=$('featureList');root.replaceChildren();
  for(const f of candidates.slice(0,80)){
    let b=document.createElement('button');b.className='feature-item'+(!state.hostCluster&&state.feature?.id===f.id?' active':'');b.setAttribute('role','listitem');
    b.innerHTML=`<strong>${esc(featureLabel(f))}</strong><small>${esc(f.kind==='gene'?(f.name||'小麦基因'):`${f.kind==='module'?'功能组合':f.id} · ${fmt(f.genes.length)} 个可查询基因`)}</small>`;
    b.addEventListener('click',()=>selectFeature(f));root.append(b);
  }
  if(candidates.length>80){let d=document.createElement('div');d.className='empty-message';d.textContent=`显示前 80 项。输入更具体的名称或 ID，搜索全部 ${fmt(candidates.length)} 项。`;root.append(d);}
  if(!candidates.length){root.innerHTML='<div class="empty-message">没有匹配条目。可以搜索英文名称、GO 编号、KEGG 编号或 TraesCS 基因 ID。目录限于本项目已有注释。</div>';}
}
async function selectFeature(f){state.feature=f;state.hostCluster=false;$('metric').disabled=false;renderLibrary();await updateHost();}
async function getDataset(s,res){
  const key=s+'_'+res;
  if(!data.points[key]){
    const meta=data.manifest.samples[s][res];
    const [p,sc]=await Promise.all([readGzip('data/'+meta.points),readGzip('data/'+meta.scores)]);
    data.points[key]=p;data.scores[key]=sc;
    const map=new Map();for(let i=0;i<p.x.length;i++){let k=Math.floor(p.x[i]/50)+','+Math.floor(p.y[i]/50);if(!map.has(k))map.set(k,[]);map.get(k).push(i);}data.spatialIndex[key]=map;
  }
  return data.points[key];
}
async function getShard(s,res,n){
  const key=`${s}_${res}_${n}`;
  if(shardCache.has(key)){let v=shardCache.get(key);shardCache.delete(key);shardCache.set(key,v);return v;}
  if(shardPending.has(key))return shardPending.get(key);
  let pattern=data.manifest.samples[s][res].shards;
  const path=pattern.replace('{shard}',String(n));
  const promise=readGzip('data/'+path,false).then(v=>{shardPending.delete(key);shardCache.set(key,v);while(shardCache.size>64)shardCache.delete(shardCache.keys().next().value);return v;},e=>{shardPending.delete(key);throw e;});
  shardPending.set(key,promise);return promise;
}
async function calcFeature(s,res,f,token){
  const key=s+'_'+res, cacheKey=key+'_'+f.id;
  if(computedCache.has(cacheKey))return computedCache.get(cacheKey);
  if(data.scores[key][f.id])return data.scores[key][f.id];
  const n=data.points[key].x.length, mid=new Float64Array(n),detected=new Uint32Array(n);
  const groups=new Map(),shardSize=data.manifest.shardSize;
  for(const g of f.genes){let block=Math.floor(g/shardSize);if(!groups.has(block))groups.set(block,[]);groups.get(block).push(g);}
  const jobs=[...groups], total=jobs.length;let done=0,detectedGenes=0;
  async function worker(){
    while(jobs.length){if(token!==runId)return;const [block,gs]=jobs.shift();let shard=await getShard(s,res,block);if(token!==runId)return;
      for(const g of gs){const sparse=shard.data[g-shard.start];if(!sparse)continue;let [idx,val]=sparse;if(idx.length)detectedGenes++;for(let j=0;j<idx.length;j++){mid[idx[j]]+=val[j];detected[idx[j]]++;}}
      done++;status(`正在读取 ${s} 的基因表达 · ${done}/${total} 个数据块`,true);
    }
  }
  await Promise.all(Array.from({length:Math.min(6,total)},worker));
  if(token!==runId)return null;
  const result={mid,detected,detectedGenes,mappedGenes:f.genes.length};computedCache.set(cacheKey,result);while(computedCache.size>16)computedCache.delete(computedCache.keys().next().value);return result;
}
async function updateHost(){
  if(!state.feature||!data.manifest)return;const token=++runId;
  inputState();saveState();let f=state.feature;
  $('featureTitle').textContent=state.hostCluster?'小麦原始 CellBin 表达分群':featureLabel(f);
  $('featureKind').textContent=state.hostCluster?'探索性表达群 · C01–C06':f.kind==='gene'?'小麦单基因表达':f.kind==='module'?'宿主功能基因组合':`${f.kind} · 宿主功能表达`;
  $('featureSubtitle').textContent=state.hostCluster?'基于宿主表达的探索性分群；编号不代表已确认的细胞类型':`${f.id}${f.kind==='gene'?'':` · ${fmt(f.genes.length)} 个可查询基因`} · 两张切片共用色标`;
  loading=true;state.selected=null;data.values={};
  for(const s of samples){$('footer-'+s).textContent='正在读取当前功能的真实计数…';views[s]?.render();}
  $('pointDetails').textContent='数据载入中。';
  status('正在计算切片上的表达…',true);$('exportBtn').disabled=true;$('exportDataBtn').disabled=true;$('exportGenesBtn').disabled=true;
  try{
    await Promise.all(samples.map(s=>getDataset(s,state.resolution)));
    if(token!==runId)return;
    if(state.hostCluster && state.resolution!=='cell'){
      state.resolution='cell';$('resolution').value='cell';await Promise.all(samples.map(s=>getDataset(s,'cell')));
    }
    const results=state.hostCluster? samples.map(()=>null):await Promise.all(samples.map(s=>calcFeature(s,state.resolution,f,token)));
    if(token!==runId)return;
    samples.forEach((s,i)=>data.values[s]=results[i]);loading=false;
    updateCap();renderAll();updateDetails();saveState();
    status(`${state.resolution==='cell'?'原始未扩展 CellBin，宿主 MID ≥100':'组织表达区 Bin50，边长 25 µm'} · 实测计数，无空间插值 · 可点击查看位置数值`);
    $('exportBtn').disabled=false;$('exportDataBtn').disabled=false;$('exportGenesBtn').disabled=state.hostCluster;
  }catch(e){if(token!==runId)return;console.error(e);status(e.message,false,true);}
}
function hostValue(s,i){
  const p=data.points[s+'_'+state.resolution];
  if(state.hostCluster){const c=p?.cluster?.[i];if(typeof c==='string')return parseInt(c.replace(/\D/g,''))||0;return Number(c)||0;}
  const v=data.values[s];if(!v)return 0;
  return state.metric==='detected'?v.detected[i]:state.metric==='mid'?v.mid[i]:1000*v.mid[i]/p.total[i];
}
function quantile(a,q){if(!a.length)return 1;a.sort((x,y)=>x-y);return a[Math.min(a.length-1,Math.floor((a.length-1)*q))];}
function updateCap(){
  if(state.hostCluster){hostCap=6;return;}
  let values=[];for(const s of samples){let v=data.values[s];if(!v)continue;for(let i=0;i<v.mid.length;i++){let n=hostValue(s,i);if(n>0&&Number.isFinite(n))values.push(n);}}
  const q=state.scaleMode==='max'?1:state.scaleMode==='q95'?.95:.99;
  hostCap=Math.max(.00001,quantile(values,q));
}
const palette=Array.from({length:256},(_,i)=>{
  const colors=[[210,234,227],[119,188,176],[40,139,126],[17,77,89]],t=i/255*3,k=Math.min(2,Math.floor(t)),f=t-k;
  return `rgb(${colors[k].map((v,j)=>Math.round(v*(1-f)+colors[k+1][j]*f)).join(',')})`;
});
function hostColor(v){if(state.hostCluster)return v>0?hostGroupColors[(v-1)%hostGroupColors.length]:'#dce3e5';return v>0?palette[Math.min(255,Math.floor(v/hostCap*255))]:'#e1e7e9';}
const views={};
class MapView{
  constructor(s){this.s=s;this.canvas=$('canvas-'+s);this.ctx=this.canvas.getContext('2d');this.zoom=1;this.panX=0;this.panY=0;this.bounds=null;this.transform=null;this.drag=null;
    new ResizeObserver(()=>this.render()).observe(this.canvas.parentElement);
    this.canvas.addEventListener('wheel',e=>{e.preventDefault();this.zoomAt(Math.exp(-e.deltaY*.0015),e.offsetX,e.offsetY);},{passive:false});
    this.canvas.addEventListener('pointerdown',e=>{this.canvas.setPointerCapture(e.pointerId);this.drag={x:e.offsetX,y:e.offsetY,px:this.panX,py:this.panY,moved:false};});
    this.canvas.addEventListener('pointermove',e=>{if(this.drag){if(Math.abs(e.offsetX-this.drag.x)+Math.abs(e.offsetY-this.drag.y)>3)this.drag.moved=true;this.panX=this.drag.px+e.offsetX-this.drag.x;this.panY=this.drag.py+e.offsetY-this.drag.y;this.render();this.sync();}else this.hover(e);});
    this.canvas.addEventListener('pointerup',e=>{if(this.drag&&!this.drag.moved)this.pick(e);this.drag=null;});
    this.canvas.addEventListener('pointercancel',()=>this.drag=null);
    this.canvas.addEventListener('pointerleave',()=>$('tip-'+s).hidden=true);
    this.canvas.addEventListener('dblclick',()=>this.reset());
  }
  sync(){if(state.linkViews){for(const other of Object.values(views)){if(other===this)continue;other.zoom=this.zoom;other.panX=this.panX/this.width*other.width;other.panY=this.panY/this.height*other.height;other.render();}}}
  reset(){this.zoom=1;this.panX=this.panY=0;this.bounds=null;this.render();}
  zoomAt(f,x=this.width/2,y=this.height/2){let old=this.zoom;this.zoom=Math.min(32,Math.max(.6,this.zoom*f));let ratio=this.zoom/old;this.panX=(this.panX+this.width/2-x)*ratio+x-this.width/2;this.panY=(this.panY+this.height/2-y)*ratio+y-this.height/2;this.render();this.sync();}
  getBounds(){
    const p=data.points[this.s+'_'+state.resolution];if(!p)return null;
    let x0=Infinity,x1=-Infinity,y0=Infinity,y1=-Infinity;
    for(let i=0;i<p.x.length;i++){x0=Math.min(x0,p.x[i]);x1=Math.max(x1,p.x[i]);y0=Math.min(y0,p.y[i]);y1=Math.max(y1,p.y[i]);}
    const fg=data.fungi[this.s]?.points;
    if(state.outsideTissue&&fg){for(let i=0;i<fg.x.length;i++){x0=Math.min(x0,fg.x[i]);x1=Math.max(x1,fg.x[i]);y0=Math.min(y0,fg.y[i]);y1=Math.max(y1,fg.y[i]);}}
    return [x0-200,y0-200,x1+250,y1+250];
  }
  toScreen(x,y){let t=this.transform;return [x*t.scale+t.tx,y*t.scale+t.ty];}
  toData(x,y){let t=this.transform;return [(x-t.tx)/t.scale,(y-t.ty)/t.scale];}
  render(){
    let rect=this.canvas.getBoundingClientRect();if(rect.width<1||rect.height<1)return;this.width=rect.width;this.height=rect.height;
    let dpr=Math.min(window.devicePixelRatio||1,2);this.canvas.width=Math.round(rect.width*dpr);this.canvas.height=Math.round(rect.height*dpr);let ctx=this.ctx;ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,this.width,this.height);ctx.fillStyle='#fff';ctx.fillRect(0,0,this.width,this.height);
    const p=data.points[this.s+'_'+state.resolution];if(loading){ctx.fillStyle='#8aa0a5';ctx.font='14px "Microsoft YaHei",sans-serif';ctx.textAlign='center';ctx.fillText('正在读取当前选择的表达数据…',this.width/2,this.height/2);return;}if(!p)return;const b=this.getBounds();if(!b)return;
    let scale=Math.min((this.width-48)/(b[2]-b[0]),(this.height-55)/(b[3]-b[1]))*this.zoom;
    let tx=this.width/2-(b[0]+b[2])/2*scale+this.panX,ty=(this.height-20)/2-(b[1]+b[3])/2*scale+this.panY;this.transform={scale,tx,ty};
    const xy=(x,y)=>[x*scale+tx,y*scale+ty];
    const dot=(x,y,r,color)=>{let [sx,sy]=xy(x,y);if(sx< -10||sy< -10||sx>this.width+10||sy>this.height+10)return;ctx.fillStyle=color;ctx.beginPath();ctx.arc(sx,sy,r,0,Math.PI*2);ctx.fill();};
    if(p.background){ctx.fillStyle='#eef1f2';const r=Math.max(.45,Math.min(1.6,scale*13));for(let i=0;i<p.background.x.length;i++){let [x,y]=xy(p.background.x[i],p.background.y[i]);ctx.fillRect(x-r/2,y-r/2,r,r);}}
    const bin=state.resolution==='bin50',r=Math.max(.65,Math.min(5,scale*(bin?20:17))),offset=bin?25:0;
    for(let pass=0;pass<2;pass++)for(let i=0;i<p.x.length;i++){let v=hostValue(this.s,i);if((v>0)!==(pass===1))continue;dot(p.x[i]+offset,p.y[i]+offset,r,hostColor(v));}
    const fg=data.fungi[this.s];if(fg&&!state.fungalHidden){const fp=fg.points,allowed=i=>inRegion(fp,i)&&passSupport(fp,i),alpha=state.fungalOpacity/100;
      if(state.fungalTotal){let cap=legendMetrics.fungalCap||10;for(let i=0;i<fp.x.length;i++){if(!allowed(i))continue;ctx.globalAlpha=alpha*(.18+.65*Math.min(1,Math.log1p(fp.total[i])/Math.log1p(cap)));dot(fp.x[i]+25,fp.y[i]+25,Math.max(.55,Math.min(5,scale*20)),'#a44a81');}ctx.globalAlpha=1;}
      if(state.fungalFoci){
        const set=new Map();for(let i=0;i<fp.x.length;i++)if(fp.focusGroup[i]>0&&inRegion(fp,i))set.set(fp.x[i]+','+fp.y[i],i);
        ctx.lineWidth=Math.min(2.5,Math.max(1,scale*9));
        for(const [key,i] of set){let x=fp.x[i],y=fp.y[i],g=fp.focusGroup[i];ctx.strokeStyle=groupColors[(g-1)%groupColors.length];
          const edges=[[-50,0,x,y,x,y+50],[50,0,x+50,y,x+50,y+50],[0,-50,x,y,x+50,y],[0,50,x,y+50,x+50,y+50]];
          for(const [dx,dy,ax,ay,bx,by] of edges){let ni=set.get((x+dx)+','+(y+dy));if(ni!==undefined&&fp.focusGroup[ni]===g)continue;let a=xy(ax,ay),b=xy(bx,by);ctx.beginPath();ctx.moveTo(...a);ctx.lineTo(...b);ctx.stroke();}
        }
        for(const g of (fg.focusGroups||[]).filter(g=>g.bins>=5).sort((a,b)=>b.mid-a.mid).slice(0,12)){
          const [x,y]=xy(g.x,g.y);ctx.font='600 10px "Segoe UI",sans-serif';ctx.textAlign='center';ctx.lineWidth=3;ctx.strokeStyle='#fff';ctx.strokeText(g.label,x,y-7);ctx.fillStyle=groupColors[(g.id-1)%groupColors.length];ctx.fillText(g.label,x,y-7);
        }
      }
      if(state.fungalClusters && fp.expressionGroup){for(let i=0;i<fp.x.length;i++){let g=fp.expressionGroup[i];if(g>0&&allowed(i))dot(fp.x[i]+25,fp.y[i]+25,Math.max(1.4,Math.min(7,scale*23)),groupColors[(g-1)%groupColors.length]);}}
      const marked=new Map();
      state.fungalGenes.forEach((id,gi)=>{const gene=fg.genes[id];if(!gene)return;for(let j=0;j<gene.i.length;j++){let i=gene.i[j];if(!allowed(i))continue;if(!marked.has(i))marked.set(i,[]);marked.get(i).push({color:fungusColors[gi],mid:gene.v[j]});}});
      for(const [i,hits] of marked){
        const ring=state.fungalStyle==='ring',rr=ring?Math.max(.55,Math.min(5,scale*20)):Math.min(9,Math.max(hits.length>1?2.5:1.6,scale*21)+Math.min(3,Math.log2(1+Math.max(...hits.map(h=>h.mid)))*.5));
        const [x,y]=xy(fp.x[i]+25,fp.y[i]+25);if(x< -10||y< -10||x>this.width+10||y>this.height+10)continue;
        ctx.globalAlpha=alpha;ctx.lineWidth=Math.max(.3,Math.min(1,scale*4));
        if(ring&&!fp.inTissue[i])ctx.setLineDash([2,1.5]);
        hits.forEach((hit,k)=>{const gap=ring&&hits.length>1?.08:0,a=-Math.PI/2+k*2*Math.PI/hits.length,b=a+2*Math.PI/hits.length-gap;ctx.beginPath();if(!ring)ctx.moveTo(x,y);ctx.arc(x,y,rr,a,b);if(ring){ctx.strokeStyle=hit.color;ctx.stroke();}else{ctx.closePath();ctx.fillStyle=hit.color;ctx.fill();}});
        ctx.setLineDash([]);
        if(!ring&&(!fp.inTissue[i]||hits.length>1)){ctx.beginPath();ctx.arc(x,y,rr,0,Math.PI*2);ctx.lineWidth=.65;ctx.strokeStyle='#fff';ctx.stroke();}
        ctx.globalAlpha=1;
      }
    }
    if(state.selected?.sample===this.s){let [x,y]=xy(state.selected.x,state.selected.y);ctx.strokeStyle='#183c47';ctx.lineWidth=1.5;ctx.beginPath();ctx.arc(x,y,8,0,Math.PI*2);ctx.stroke();ctx.beginPath();ctx.moveTo(x-13,y);ctx.lineTo(x-8,y);ctx.moveTo(x+8,y);ctx.lineTo(x+13,y);ctx.moveTo(x,y-13);ctx.lineTo(x,y-8);ctx.moveTo(x,y+8);ctx.lineTo(x,y+13);ctx.stroke();}
    let unit=2000;while(unit*scale>this.width*.28)unit/=2;while(unit*scale<this.width*.08)unit*=2;let sx=20,sy=this.height-23;ctx.fillStyle='#ffffffeb';ctx.fillRect(12,sy-16,unit*scale+55,33);ctx.strokeStyle='#36545c';ctx.lineWidth=2;ctx.beginPath();ctx.moveTo(sx,sy);ctx.lineTo(sx+unit*scale,sy);ctx.stroke();ctx.font='11px "Segoe UI",sans-serif';ctx.fillStyle='#526d76';ctx.textAlign='left';let um=unit*.5;ctx.fillText(um>=1000?`${fmt(um/1000)} mm`:`${fmt(um)} µm`,sx,sy-6);
    ctx.textAlign='right';ctx.fillStyle='#a0b1b5';ctx.font='10px "Segoe UI",sans-serif';ctx.fillText(this.zoom.toFixed(1)+'×',this.width-50,this.height-16);
  }
  find(e){
    if(loading||!this.transform)return null;const p=data.points[this.s+'_'+state.resolution];if(!p)return null;let [x,y]=this.toData(e.offsetX,e.offsetY),r=8/this.transform.scale,best=null,bestD=r*r;
    const si=data.spatialIndex[this.s+'_'+state.resolution],gx=Math.floor(x/50),gy=Math.floor(y/50),range=Math.ceil(r/50)+1,offset=state.resolution==='bin50'?25:0;
    for(let dx=-range;dx<=range;dx++)for(let dy=-range;dy<=range;dy++){for(const i of si.get((gx+dx)+','+(gy+dy))||[]){let d=(p.x[i]+offset-x)**2+(p.y[i]+offset-y)**2;if(d<bestD){bestD=d;best={sample:this.s,index:i,x:p.x[i]+offset,y:p.y[i]+offset,type:'host'};}}}
    if(!best&&!state.fungalHidden){const fg=data.fungi[this.s]?.points,fi=data.fungalIndex[this.s];if(fg)for(let dx=-range;dx<=range;dx++)for(let dy=-range;dy<=range;dy++){let i=fi.get((gx+dx)*50+','+(gy+dy)*50);if(i===undefined||!inRegion(fg,i)||!passSupport(fg,i))continue;let d=(fg.x[i]+25-x)**2+(fg.y[i]+25-y)**2;if(d<bestD){bestD=d;best={sample:this.s,index:i,x:fg.x[i]+25,y:fg.y[i]+25,type:'fungus'};}}}
    return best;
  }
  hover(e){let hit=this.find(e),tip=$('tip-'+this.s);if(!hit){tip.hidden=true;return;}tip.innerHTML=pointTooltip(hit);tip.style.left=Math.min(e.offsetX+12,this.width-225)+'px';tip.style.top=Math.max(3,e.offsetY-80)+'px';tip.hidden=false;}
  pick(e){const hit=this.find(e);if(!hit)return;state.selected=hit;$('detailPanel').hidden=false;renderPointDetails();Object.values(views).forEach(v=>v.render());}
}
function fungalAt(s,x,y){return data.fungalIndex[s]?.get(Math.floor(x/50)*50+','+Math.floor(y/50)*50);}
function pointTooltip(hit){
  const s=hit.sample,p=data.points[s+'_'+state.resolution],fg=data.fungi[s],i=hit.index;
  if(hit.type==='fungus')return `<b>PH-1 真菌 RNA</b><br>芯片坐标 ${fmt(fg.points.x[i])}, ${fmt(fg.points.y[i])}<br>${fmt(fg.points.total[i])} 基因 MID · ${fmt(fg.points.nGenes[i])} 个基因<br>非 rRNA：${fmt(fg.points.nonRrna[i])} MID<br>${fg.points.inTissue[i]?'组织表达区内':'组织表达区外'}`;
  const j=fungalAt(s,p.x[i],p.y[i]),v=data.values[s];
  return `<b>${state.resolution==='cell'?'CellBin '+esc(p.id?.[i]??i):'Bin50 组织格'}</b><br>宿主总 MID：${fmt(p.total[i])}<br>${state.hostCluster?'宿主群：C'+String(hostValue(s,i)).padStart(2,'0'):`当前基因集：${fmt(v?.mid[i])} MID / ${fmt(v?.detected[i])} 个基因`}<br>同位置 Bin50 真菌：${fmt(j===undefined?0:fg.points.total[j])} 基因 MID · 非 rRNA ${fmt(j===undefined?0:fg.points.nonRrna[j])}${state.fungalMinMid && !passSupport(fg.points,j)?'（阈值以下）':''}`;
}
function renderAll(){
  $('maps').classList.toggle('single',state.sampleView!=='both');document.querySelectorAll('.map-card').forEach(el=>el.hidden=state.sampleView!=='both'&&el.dataset.sample!==state.sampleView);
  for(const s of samples){
    const p=data.points[s+'_'+state.resolution];if(!p)continue;
    $('meta-'+s).textContent=`${fmt(p.x.length)} ${state.resolution==='cell'?'CellBin':'组织格'}`;
    const v=data.values[s];let positive=0,total=0;if(v){for(let i=0;i<v.mid.length;i++){if(v.mid[i]>0)positive++;total+=v.mid[i];}}
    $('footer-'+s).innerHTML=loading?'正在读取当前功能的真实计数…':state.hostCluster?'<strong>宿主表达群 C01–C06</strong> · 探索性分群，尚非确定细胞类型':`检出位置 <strong>${fmt(positive)}</strong> / ${fmt(p.x.length)} · 基因集 <strong>${fmt(total)} MID</strong>`;
    views[s].render();
  }
  updateSupportSummary();renderLegends();renderFungalChips();
  $('interpretation').textContent=state.resolution==='cell'?'宿主为原始未扩展 CellBin；真菌以 25 µm Bin50 叠加，空间邻近不等于同一细胞。真菌 RNA 不等于菌体数量或 DON 浓度。':'宿主与真菌使用同一芯片坐标的 25 µm Bin50。共检出表示同一组织格，不能直接证明同一细胞内感染或致病因果。';
}
function renderLegends(){
  const names={rate:'基因集 MID / 1,000 宿主 MID',detected:'检出基因数',mid:'MID 计数'};
  $('hostLegend').innerHTML=state.hostCluster?hostGroupColors.map((c,i)=>`<span class="legend-item"><i class="color-dot" style="background:${c}"></i>C0${i+1}</span>`).join(''):`<span>${names[state.metric]}</span><div class="legend-scale"><span>0</span><i class="gradient"></i><span>${fmt(hostCap)}${state.scaleMode==='max'?'':'+'}</span></div><span class="legend-item"><i class="color-dot" style="background:#e1e7e9"></i>未检出</span>`;
  if(state.resolution==='cell')$('hostLegend').innerHTML+='<span class="legend-item"><i class="color-dot" style="background:#eef1f2"></i>未纳入评估</span>';
  const items=[];
  if(state.fungalTotal)items.push('<span class="legend-item"><i class="color-dot" style="background:#a44a81"></i>PH-1 RNA · 深浅为 log(1+MID)</span>');
  if(state.fungalFoci)items.push('<span class="legend-item"><i style="width:12px;height:9px;border:1.5px solid #e07836"></i>F：空间聚集区（片内编号）</span>');
  if(state.fungalClusters)items.push(...getExpressionGroups().map((g,i)=>`<span class="legend-item"><i class="color-dot" style="background:${groupColors[(g.id-1)%groupColors.length]}"></i>${esc(g.label||'E'+g.id)}</span>`));
  state.fungalGenes.forEach((id,i)=>{const g=data.fungalCatalog.genes.find(g=>g.id===id);items.push(`<span class="legend-item"><i class="color-dot" style="${state.fungalStyle==='ring'?`border:1.5px solid ${fungusColors[i]};background:transparent`:`background:${fungusColors[i]}`}"></i>${esc(g?.symbol||g?.label||id)}</span>`);});
  if(state.fungalGenes.length)items.push(`<span>${state.fungalStyle==='ring'?'空心圈：检出，中心为宿主底色':'实心点：检出'} · 不透明度 ${state.fungalOpacity}%</span>`);
  if(state.fungalGenes.length>1)items.push(`<span>分色${state.fungalStyle==='ring'?'圆环':'圆'}：同格多基因共检出</span>`);
  if(state.fungalMinMid)items.push(`<span>${thresholdText()}</span>`);
  $('fungalLegend').innerHTML=state.fungalHidden?'真菌图层已暂隐 · 所选基因和计数保留':items.join('');
}
function getExpressionGroups(){
  const groups=new Map();for(const s of samples){for(const g of data.fungi[s]?.expressionGroups||[])groups.set(g.id,g);}return [...groups.values()].sort((a,b)=>a.id-b.id);
}
function renderFungalChips(){
  const annotated=state.fungalGenes.map(id=>data.fungalCatalog.genes.find(g=>g.id===id)).filter(g=>g?.biotype==='rRNA');
  $('fungalAnnotationNote').hidden=!annotated.length;
  $('fungalAnnotationNote').innerHTML=annotated.map(g=>`<strong>${esc(g.id)}：${esc(g.symbol)}</strong> · ${esc(g.description)} ${esc(g.interpretation)} <a href="${esc(g.sources?.[1]?.url||g.sources?.[0]?.url)}" target="_blank" rel="noopener">注释来源</a>`).join('<br>');
  const root=$('fungalChips');root.replaceChildren();state.fungalGenes.forEach((id,i)=>{let g=data.fungalCatalog.genes.find(g=>g.id===id),b=document.createElement('button');b.className='fungal-chip';b.innerHTML=`<i class="color-dot" style="background:${fungusColors[i]}"></i>${esc(g?.symbol||g?.label||id)} <span aria-hidden="true">×</span>`;b.title=`移除 ${id}`;b.onclick=()=>{state.fungalGenes=state.fungalGenes.filter(x=>x!==id);renderAll();saveState();};root.append(b);});
}
function renderFungalList(){
  const q=$('fungalSearch').value.trim().toLowerCase();let genes=data.fungalCatalog.genes;
  if(activeFungalFilter==='tri')genes=genes.filter(g=>g.tri);if(activeFungalFilter==='ef')genes=genes.filter(g=>g.id==='FGSG_08811');
  if(q)genes=genes.filter(g=>(g.id+' '+g.label+' '+g.symbol).toLowerCase().includes(q));
  genes=[...genes].sort((a,b)=>(state.fungalGenes.includes(b.id)-state.fungalGenes.includes(a.id))||((b.counts?.LC_1||0)+(b.counts?.LC_3||0)-(a.counts?.LC_1||0)-(a.counts?.LC_3||0)));
  const root=$('fungalGeneList');root.replaceChildren();
  for(const g of genes.slice(0,70)){let b=document.createElement('button');b.innerHTML=`<span>${state.fungalGenes.includes(g.id)?'✓ ':''}${esc(g.symbol||g.label||g.id)}<small style="display:block">${esc(g.id)}</small></span><small>${fmt(g.counts?.LC_1)} / ${fmt(g.counts?.LC_3)} MID</small>`;b.onclick=()=>{
      if(state.fungalGenes.includes(g.id))state.fungalGenes=state.fungalGenes.filter(id=>id!==g.id);
      else if(state.fungalGenes.length<3)state.fungalGenes.push(g.id);else{toast('同时最多显示 3 个真菌基因，请先移除一个。');return;}
      renderFungalList();renderAll();saveState();
    };root.append(b);}
  if(!genes.length)root.innerHTML='<div class="empty-message">没有匹配的真菌基因。</div>';
}
function updateDetails(){
  const f=state.feature;if(!f)return;
  if(state.hostCluster){$('featureDetails').innerHTML='<p><strong>宿主表达群 C01–C06</strong></p><p>两个样本原始 CellBin 的探索性表达分群。分群使用小麦表达数据，不以空间位置或器官标签决定群号。编号不能直接作为子房、花药或细胞层的确定注释。</p>';$('exportGenesBtn').hidden=true;renderPointDetails();return;}
  $('exportGenesBtn').hidden=false;
  $('featureDetails').innerHTML=`<p><strong>${esc(featureLabel(f))}</strong> · ${esc(f.id)}</p><p>${fmt(f.genes.length)} 个基因可在本项目矩阵中查询。${f.listedGenes?`原注释集合 ${fmt(f.listedGenes)} 个基因。`:''}</p>${f.termIds?`<p>组合条目：${f.termIds.map(esc).join('、')}</p>`:''}${f.url?`<p><a href="${esc(f.url)}" target="_blank" rel="noopener">查看条目来源</a></p>`:''}<div class="gene-preview">${f.genes.slice(0,40).map(g=>esc(data.genes.ids[g])).join(' · ')}${f.genes.length>40?' …':''}</div>`;
  if(f.id==='GO:0006952')$('featureDetails').innerHTML+='<p>当前使用归档注释的确切成员。早期截图的成员定义尚未追溯一致，本图不以旧截图数值替代现算结果。</p>';
  renderPointDetails();
}
function renderPointDetails(){
  let h=state.selected;if(!h){$('pointDetails').textContent='点击切片中的一个点，查看坐标、宿主表达和附近真菌计数。';return;}
  const p=data.points[h.sample+'_'+state.resolution],fg=data.fungi[h.sample],i=h.index;
  if(h.type==='host' && i>=p.x.length){state.selected=null;return renderPointDetails();}
  const j=h.type==='fungus'?i:fungalAt(h.sample,p.x[i],p.y[i]);
  let rows=[['样本',h.sample],['芯片坐标',`${fmt(h.x)}, ${fmt(h.y)} DNB`]];
  if(h.type==='host'){rows.push(['空间单元',state.resolution==='cell'?`CellBin ${p.id?.[i]??i}`:'25 µm Bin50'],['宿主总 MID',fmt(p.total[i])]);if(!state.hostCluster){rows.push(['当前基因集 MID',fmt(data.values[h.sample]?.mid[i])],['检出成员基因',fmt(data.values[h.sample]?.detected[i])]);}}
  rows.push(['同位置真菌 Bin50',j===undefined?'未检出':`${fmt(fg.points.total[j])} 基因 MID / ${fmt(fg.points.nGenes[j])} 个基因`]);
  if(j!==undefined){rows.push(['每格真菌非 rRNA MID',fmt(fg.points.nonRrna[j])],['显示阈值',state.fungalMinMid?(passSupport(fg.points,j)?'达到':'低于')+' '+thresholdText():'0（全部）']);rows.push(['空间聚集区',fg.points.focusGroup[j]>0?'F'+String(fg.points.focusGroup[j]).padStart(2,'0'):'未达聚集区阈值'],['真菌表达群',fg.points.expressionGroup?.[j]>0?'E'+String(fg.points.expressionGroup[j]).padStart(2,'0'):'未分群']);
    for(const id of state.fungalGenes){const a=fg.genes[id];let k=a?a.i.indexOf(j):-1;const g=data.fungalCatalog.genes.find(g=>g.id===id);rows.push([g?.symbol||id,`${k<0?0:a.v[k]} MID`]);}
  }
  $('pointDetails').innerHTML=`<div class="point-grid">${rows.map(([k,v])=>`<span>${esc(k)}</span><span>${esc(v)}</span>`).join('')}</div>`;
}
function methods(){
  const m=data.manifest;
  $('methodsBody').innerHTML=`<h3>两种物种，各自可追溯的输入</h3><p>宿主使用公司 SAW 的原始小麦 TraesCS 表达矩阵（IWGSC 注释体系），不是本次 T2T 重建的宿主表达矩阵。真菌使用中国春 CS-IAAS v1.1 + PH-1 联合比对，唯一落到 PH-1、恢复芯片坐标并可分配到单一外显子基因的 reads，按原始位置、基因和 MID 去重。</p><table><tr><th>样本</th><th>组织 Bin50</th><th>宿主 CellBin</th><th>真菌全芯片基因 MID</th></tr>${samples.map(s=>`<tr><td>${s}</td><td>${fmt(m.samples[s].bin50.n)}</td><td>${fmt(m.samples[s].cell.n)}</td><td>${fmt(data.fungi[s].points.total.reduce((a,b)=>a+b,0))}</td></tr>`).join('')}</table><h3>空间尺度与颜色</h3><p>Bin50 边长 25 µm；原始芯片坐标每 DNB 为 0.5 µm。宿主原始 CellBin 仅纳入 MID ≥100 的单元，背景显示未纳入单元。所有点使用原始坐标，不做平滑或插值。基因集按唯一基因 ID 去重，表达占比 = 基因集 MID / 全部宿主 MID ×1,000；检出基因数为 MID &gt;0 的成员数。两片共享色标，默认在合并阳性值 P99 截顶显示，原始数值不截断，可切换真实最大值。</p><h3>GO、KEGG 与功能组合</h3><p>网站使用本项目现有注释，共 ${fmt(data.catalog.filter(f=>f.kind==='GO').length)} 个 GO、${fmt(data.catalog.filter(f=>f.kind==='KEGG').length)} 条 KEGG 与 ${fmt(data.catalog.filter(f=>f.kind==='module').length)} 个常用组合。可搜索 ${fmt(data.genes.ids.length)} 个宿主基因。目录中的功能不都属于免疫，也不代表已证实参与抗赤霉病。未检出不等于生物学上不存在，RNA 表达不直接代表通路活性。</p><h3>真菌的空间聚集区与表达群</h3><p>F 编号表示本片空间相连的高真菌 RNA 组织格，使用之前独立于宿主表达建立的阈值。该阈值来自原始 distinct spot MID，和逐基因 MID 求和口径不同。F 编号只在同一切片内有效，不代表菌种、菌株或细胞类型。</p><div id="fungalMethods"></div><p>真菌单基因按实测基因 MID 显示，可同时叠加 3 个；白色描边表示组织表达区外。TRI 基因 RNA 仅是相关转录证据，本站没有 DON 毒素浓度、分泌蛋白或因果作用的直接测量。</p><h3>数据来源与复现</h3><p>宿主：host_atlas_20261207/input；功能注释：项目现有 Ensembl GO、KEGG 参考；真菌：spatial_review_20261207/results；TRI 核实：tri_review_20261207。所有数据由独立导出脚本生成，检查输入校验和、矩阵行总量与导出计数。样本的处理条件与生物学重复关系尚待实验记录确认。</p><p><a href="data/host_manifest.json" target="_blank">宿主数据清单</a> · <a href="data/fungus_catalog.json" target="_blank">真菌数据与分群说明</a></p>`;
  let ex=getExpressionGroups();$('fungalMethods').innerHTML=ex.length?`<p>真菌表达分群为探索性分组，仅对足够计数的组织内 Bin50 计算。${esc(data.fungalCatalog.expressionMethod||data.fungalCatalog.meta?.expressionMethod||'分群阈值、特征和稳定性详见真菌数据清单。')} 低计数位置保留为未分群，不能当作单个真菌细胞。</p>`:'<p>真菌表达分群未通过深度混杂检查：对组织内 ≥20 MID 且 ≥10 个基因的 625 个 Bin50，试验 K=2–6 的分群。K=2 的两群 MID 中位数为 40 和 271，PC1 与 log MID 的相关系数为 0.938，主要反映计数深度。因此不把它们显示为生物学状态。<a href="data/fungus_expression_review.json" target="_blank">查看审查记录</a>。空间聚集区和各单基因仍可独立查看。</p>';
  $('fungalMethods').insertAdjacentHTML('beforeend','<p>真菌单基因默认以小型空心圈和 45% 不透明度叠加，圈内保留宿主颜色；分色圆环表示同格多个所选基因检出。空心圈大小不编码表达量或菌体大小，可点击查看实测 MID。实心点模式保留计数相关大小。图层可暂隐，或调整不透明度；所有显示操作均不更改原始计数。组织表达区外的空心圈使用虚线，实心点使用白色描边。</p>');
  $('fungalMethods').insertAdjacentHTML('beforeend','<p>信号阈值按每个 25 µm Bin50 的真菌非 rRNA 总 MID 筛选。逐格从 PH-1 全基因计数扣除参考注释中的 88 个 rRNA 基因。滑条范围为 0–20 MID，0 显示全部检出格，两个样本使用同一门槛。总 RNA 与所选单基因仍显示各自实测值。F 轮廓始终保留既有边界。表格导出保留实测值，并标出每格是否达到阈值。门槛用于比较计数支持程度，未校准单格假阳性率。</p>');
  $('methodsDialog').showModal();
}
function exportImage(){
  if(loading)return;
  const active=samples.filter(s=>state.sampleView==='both'||state.sampleView===s),w=active.length===2?1800:1100,h=1300,c=document.createElement('canvas');c.width=w;c.height=h;let ctx=c.getContext('2d');ctx.fillStyle='white';ctx.fillRect(0,0,w,h);ctx.fillStyle='#163f47';ctx.font='bold 34px "Microsoft YaHei",sans-serif';ctx.fillText(state.hostCluster?'小麦原始 CellBin 表达分群':featureLabel(state.feature),50,60);ctx.font='17px "Microsoft YaHei",sans-serif';ctx.fillStyle='#66808a';ctx.fillText(`${state.hostCluster?'C01–C06 · 探索性表达群':state.feature.id} · ${state.resolution==='cell'?'原始 CellBin':'Bin50 = 25 µm'} · 两片共享色标`,50,96);
  ctx.font='15px "Microsoft YaHei",sans-serif';
  ctx.fillText(`真菌点筛选 · ${thresholdText()} · ${state.outsideTissue?'全芯片':'组织表达区内'} · F 为原始轮廓`,50,118);
  const panelW=(w-80)/active.length;
  active.forEach((s,i)=>{const view=views[s],x=40+i*panelW;ctx.fillStyle='#244b55';ctx.font='bold 25px "Segoe UI",sans-serif';ctx.fillText(s,x+16,140);let image=view.canvas,ratio=Math.min((panelW-20)/image.width,1000/image.height);ctx.drawImage(image,x+(panelW-image.width*ratio)/2,160,image.width*ratio,image.height*ratio);});
  ctx.font='16px "Microsoft YaHei",sans-serif';ctx.fillStyle='#4e6f78';let label=state.hostCluster?'宿主群 C01–C06':`${{rate:'基因集 MID / 1,000 宿主 MID',detected:'检出基因数',mid:'MID 计数'}[state.metric]} · 共享色标 0–${fmt(hostCap)}${state.scaleMode==='max'?'':'（以上截顶显示）'}`;ctx.fillText(label,50,h-115);
  if(!state.hostCluster){let grd=ctx.createLinearGradient(50,0,330,0);grd.addColorStop(0,palette[0]);grd.addColorStop(.5,palette[128]);grd.addColorStop(1,palette[255]);ctx.fillStyle=grd;ctx.fillRect(50,h-98,280,12);}else{hostGroupColors.forEach((color,i)=>{ctx.fillStyle=color;ctx.fillRect(50+i*80,h-98,10,10);ctx.fillStyle='#56717a';ctx.fillText('C0'+(i+1),65+i*80,h-87);});}
  let legend=[];if(state.fungalHidden)legend.push('真菌图层已暂隐');else{if(state.fungalTotal)legend.push('紫色：PH-1 总基因 RNA');if(state.fungalFoci)legend.push('轮廓 F：空间聚集区');if(state.fungalGenes.length)legend.push(`${state.fungalStyle==='ring'?'空心圈':'实心点'} · 不透明度 ${state.fungalOpacity}%`);}ctx.fillStyle='#59727a';ctx.fillText(legend.join(' · '),400,h-95);
  if(!state.fungalHidden)state.fungalGenes.forEach((id,i)=>{let g=data.fungalCatalog.genes.find(g=>g.id===id);ctx.fillStyle=fungusColors[i];ctx.strokeStyle=fungusColors[i];ctx.lineWidth=1.5;ctx.beginPath();ctx.arc(60+i*330,h-55,5,0,Math.PI*2);if(state.fungalStyle==='ring')ctx.stroke();else ctx.fill();ctx.fillStyle='#59727a';ctx.fillText((g?.symbol||id)+' · '+id,75+i*330,h-49);});
  ctx.fillStyle='#87999f';ctx.font='14px "Microsoft YaHei",sans-serif';ctx.fillText('实测 RNA · 无空间插值 · 空间邻近不等于同一细胞 · TRI 表达不代表 DON 浓度',50,h-17);
  if(state.fungalGenes.length>1&&!state.fungalHidden){ctx.fillStyle='#59727a';ctx.font='14px "Microsoft YaHei",sans-serif';ctx.fillText(`分色${state.fungalStyle==='ring'?'圆环':'圆'}：同格多基因共检出`,w-290,h-49);}
  c.toBlob(blob=>download(blob,`穗境_${state.hostCluster?'host_clusters':state.feature.id.replaceAll(':','_')}_${state.resolution}.png`),'image/png');toast('已导出当前视野，包含图例和尺度。');
}
function exportData(){
  if(loading)return;
  let rows=[['sample','unit','chip_x','chip_y','host_total_MID','host_cluster','host_feature_MID','host_detected_genes','host_per1000','fungal_gene_MID_same_bin50','fungal_focus_group','fungal_expression_group','fungal_non_rrna_MID_same_bin50','min_non_rrna_MID','fungal_detected_bin_passes_threshold',...state.fungalGenes.map(id=>id+'_MID_same_bin50')].join('\t')];
  for(const s of samples){if(state.sampleView!=='both'&&state.sampleView!==s)continue;const p=data.points[s+'_'+state.resolution],v=data.values[s],fg=data.fungi[s],geneMaps=state.fungalGenes.map(id=>{let g=fg.genes[id];return g?new Map(g.i.map((i,j)=>[i,g.v[j]])):new Map();});for(let i=0;i<p.x.length;i++){const j=fungalAt(s,p.x[i],p.y[i]);rows.push([s,state.resolution==='cell'?p.id?.[i]??i:'bin50',p.x[i],p.y[i],p.total[i],p.cluster?.[i]??'',v?.mid[i]??'',v?.detected[i]??'',v?1000*v.mid[i]/p.total[i]:'',j===undefined?0:fg.points.total[j],j===undefined?0:fg.points.focusGroup[j],j===undefined?0:fg.points.expressionGroup?.[j]??0,j===undefined?0:fg.points.nonRrna[j],state.fungalMinMid,Number(passSupport(fg.points,j)),...geneMaps.map(g=>g.get(j)||0)].join('\t'));}}
  download(new Blob(['\uFEFF'+rows.join('\n')],{type:'text/tab-separated-values;charset=utf-8'}),`穗境_${state.hostCluster?'host_clusters':state.feature.id.replaceAll(':','_')}_${state.resolution}_host_units.tsv`);toast('已导出宿主单元范围内的数值及所选真菌基因；全芯片真菌可在基因选择框导出。');
}
function exportFungus(){
  let rows=[['sample','bin_x','bin_y','in_host_expression_tissue','fungal_gene_MID','detected_genes','focus_group','fungal_non_rrna_MID','min_non_rrna_MID','fungal_detected_bin_passes_threshold',...state.fungalGenes.map(id=>id+'_MID')].join('\t')];
  for(const s of samples){if(state.sampleView!=='both'&&state.sampleView!==s)continue;let fg=data.fungi[s],p=fg.points,gm=state.fungalGenes.map(id=>{let g=fg.genes[id];return g?new Map(g.i.map((i,j)=>[i,g.v[j]])):new Map();});for(let i=0;i<p.x.length;i++)rows.push([s,p.x[i],p.y[i],p.inTissue[i],p.total[i],p.nGenes[i],p.focusGroup[i],p.nonRrna[i],state.fungalMinMid,Number(passSupport(p,i)),...gm.map(g=>g.get(i)||0)].join('\t'));}
  download(new Blob(['\uFEFF'+rows.join('\n')],{type:'text/tab-separated-values;charset=utf-8'}),'穗境_PH1_all_chip.tsv');toast('已导出全芯片真菌计数，包含组织表达区外位置。');
}
function wire(){
  document.querySelectorAll('[data-tab]').forEach(b=>b.addEventListener('click',()=>{state.tab=b.dataset.tab;document.querySelectorAll('[data-tab]').forEach(t=>{t.classList.toggle('active',t===b);t.setAttribute('aria-selected',t===b);});$('hostSearch').value='';renderLibrary();}));
  let searchTimer;$('hostSearch').addEventListener('input',()=>{clearTimeout(searchTimer);searchTimer=setTimeout(renderLibrary,160);});
  $('resolution').addEventListener('change',()=>{state.selected=null;Object.values(views).forEach(v=>v.reset());updateHost();});
  $('metric').addEventListener('change',()=>{inputState();updateCap();renderAll();saveState();});
  $('scaleMode').addEventListener('change',()=>{inputState();updateCap();renderAll();saveState();});
  $('sampleView').addEventListener('change',()=>{inputState();renderAll();saveState();});
  for(const id of ['fungalTotal','fungalFoci','fungalClusters','outsideTissue','linkViews'])$(id).addEventListener('change',()=>{
    inputState();if(id==='fungalClusters'&&state.fungalClusters&&!getExpressionGroups().length){$('fungalClusters').checked=false;state.fungalClusters=false;toast('真菌表达分群未通过计数深度混杂检查；空间聚集区可正常查看。');}
    renderAll();saveState();
  });
  for(const id of ['fungalStyle','fungalHidden'])$(id).addEventListener('change',()=>{inputState();renderAll();saveState();});
  let supportFrame;
  const redrawSupport = () => {
    cancelAnimationFrame(supportFrame);
    inputState();
    if (state.selected?.type === 'fungus' && !passSupport(data.fungi[state.selected.sample].points, state.selected.index)) state.selected = null;
    for (const s of samples) $('tip-'+s).hidden = true;
    renderPointDetails();
    renderAll();
  };
  $('fungalMinMid').addEventListener('input', () => {
    cancelAnimationFrame(supportFrame);
    supportFrame = requestAnimationFrame(redrawSupport);
  });
  $('fungalMinMid').addEventListener('change', () => {
    redrawSupport();
    saveState();
  });
  $('fungalOpacity').addEventListener('input',()=>{inputState();renderAll();saveState();});
  $('clusterBtn').onclick=()=>{state.hostCluster=true;state.resolution='cell';$('resolution').value='cell';$('metric').disabled=true;state.selected=null;renderLibrary();updateHost();};
  $('fungalGeneBtn').onclick=()=>{const p=$('fungalPicker');p.hidden=!p.hidden;if(!p.hidden){renderFungalList();$('fungalSearch').focus();}};
  $('fungalSearch').addEventListener('input',()=>{activeFungalFilter='all';renderFungalList();});
  document.querySelectorAll('[data-fungal-preset]').forEach(b=>b.onclick=()=>{activeFungalFilter=b.dataset.fungalPreset;$('fungalSearch').value='';renderFungalList();});
  document.addEventListener('click',e=>{const path=e.composedPath();if(!path.includes($('fungalPicker'))&&!path.includes($('fungalGeneBtn'))){$('fungalPicker').hidden=true;}});
  document.addEventListener('keydown',e=>{if(e.key==='Escape')$('fungalPicker').hidden=true;});
  $('resetBtn').onclick=()=>{state.selected=null;Object.values(views).forEach(v=>v.reset());};
  document.querySelectorAll('[data-zoom]').forEach(b=>b.onclick=()=>{let [s,f]=b.dataset.zoom.split(':');views[s].zoomAt(Number(f));});
  $('detailsToggle').onclick=()=>{$('detailPanel').hidden=!$('detailPanel').hidden;};
  $('methodsBtn').onclick=methods;
  $('fungalClustersInfo').onclick=methods;
  document.querySelectorAll('.dialog-close,.dialog-done').forEach(b=>b.onclick=()=>$('methodsDialog').close());
  $('methodsDialog').onclick=e=>{if(e.target===$('methodsDialog')){let r=e.target.getBoundingClientRect();if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom)e.target.close();}};
  $('exportBtn').onclick=exportImage;$('exportDataBtn').onclick=exportData;
  $('exportFungusBtn').onclick=exportFungus;
  $('exportGenesBtn').onclick=()=>{const f=state.feature;download(new Blob(['\uFEFFgene_id\tdescription\n'+f.genes.map(i=>data.genes.ids[i]+'\t'+geneName(i).replaceAll('\t',' ')).join('\n')],{type:'text/tab-separated-values;charset=utf-8'}),f.id.replaceAll(':','_')+'_genes.tsv');};
}
async function init(){
  try{
    data.manifest=await readGzip('data/host_manifest.json');
    [data.genes,data.catalog,data.fungalCatalog]=await Promise.all([readGzip('data/'+data.manifest.genes),readGzip('data/'+data.manifest.catalog),readGzip('data/fungus_catalog.json')]);
    data.catalogMap=new Map(data.catalog.map(f=>[f.id,f]));
    const rrnaIds = (await readGzip('data/ph1_rrna_genes.json')).genes;
    await Promise.all(samples.map(async s=>{let entry=data.fungalCatalog.samples[s];let fg=await readGzip('data/'+entry.file);addNonRrnaCounts(fg,rrnaIds);data.fungi[s]=fg;let ix=new Map();for(let i=0;i<fg.points.x.length;i++)ix.set(fg.points.x[i]+','+fg.points.y[i],i);data.fungalIndex[s]=ix;}));
    let vals=[];for(const s of samples)vals=vals.concat(data.fungi[s].points.total);legendMetrics.fungalCap=quantile(vals,.99);
    restoreState();for(const s of samples)views[s]=new MapView(s);wire();renderLibrary();renderFungalChips();await updateHost();
  }catch(e){console.error(e);status(e.message,false,true);$('featureTitle').textContent='数据未能完整载入';$('featureSubtitle').textContent='请刷新重试；图谱只显示真实数据，不使用示例数据代替。';}
}
init();
