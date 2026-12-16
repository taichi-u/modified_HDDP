import {build} from './model.js'
import { render, camera } from './plots.js'
const $=selector=>document.querySelector(selector)
const $$=selector=>Array.from(document.querySelectorAll(selector))
const form=$('#form'), modal=$('#modal'), nameBox=$('#name'), sample=$('#sample')
const icons={
  sliders:'M4 6h5M13 6h7M4 12h10M18 12h2M4 18h2M10 18h10 M9 4v4h4V4z M14 10v4h4v-4z M6 16v4h4v-4z',
  activity:'M2 12h5l3-9 4 18 3-9h5',
  chart:'M4 3v17h17 M8 16v-5 M13 16V5 M18 16V9',
  help:'M22 12a10 10 0 1 0-20 0 10 10 0 0 0 20 0 M9 9a3 3 0 1 1 5 2.2c-1 .8-2 1.3-2 2.8 M12 17h.01',
  folder:'M3 18V5h7l2 2h8v3 M3 19l3-9h16l-3 9H3Z',
  save:'M4 3h12l5 5v13H3V3h1 M8 3v6h8V3 M7 21v-8h10v8',
  play:'M6 4l13 8-13 8V4Z', plus:'M12 5v14 M5 12h14',minus:'M5 12h14',
  fit:'M3 9V4h5 M16 4h5v5 M21 15v5h-5 M8 20H3v-5 M8 12a4 4 0 1 0 8 0 4 4 0 1 0-8 0',
  expand:'M14 4h6v6 M20 4l-6 6 M4 14v6h6 M4 20l6-6',
  refresh:'M20 11a8 8 0 1 0-2 7 M20 4v7h-7', close:'M6 6l12 12 M18 6 6 18'
}
for(const i of $$('[data-icon]')){
  i.innerHTML='<svg viewBox="0 0 24 24" fill="'+(i.dataset.icon==='play'?'currentColor':'none')+'" stroke="currentColor" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round"><path d="'+icons[i.dataset.icon]+'"/></svg>'
}
const esc=s=>String(s).replace(/[&<>"']/g,c=>'&#'+c.charCodeAt(0)+';')
const number=(n,digits=6)=>!Number.isFinite(n)?'—':n===0?'0':Math.abs(n)<.001||Math.abs(n)>=1e6?n.toExponential(3):String(+n.toPrecision(digits))
const fixed=(n,k)=>Number.isFinite(n)?n.toFixed(k):'—'
const stat=(label,value,unit='',cls='')=>'<div class="stat"><span>'+label+'</span><b class="'+cls+'">'+esc(value)+' <small>'+unit+'</small></b></div>'
const labels={solar:'太陽周回遷移',native:'ランデブー · 4 変数',cartesian:'ランデブー · 3 変数'}
const inputFiles=['config.toml','iniguess.toml','hddp.toml']
function dialog(title,html){
  $('#modal-title').textContent=title
  $('#content').innerHTML=html
  if(!modal.open) modal.showModal()
}
function status(message){ $('#status').textContent=message }
function error(message=''){
  $('#error').hidden=!message
  $('#error').textContent=message
}
function caught(e){
  if(e.name==='AbortError') return
  if(modal.open){
    const p=document.createElement('p')
    p.className='bad'
    p.textContent=e.message
    $('#content').prepend(p)
  } else if(tab==='design') error(e.message)
  status(e.message)
}

const props={continuous_thrust:'連続推力',impulse_kepler:'離散力積 + Kepler',sundman:'Sundman'}
const rules={symmetric:'両側判定',one_sided:'片側判定',symmetric_filter:'両側 + フィルター'}
let tab='design',source,initial,draft,result,selected,records=[],unit=1,chartMode='thrust'
let revision=0,match,edited,opened,modalFiles=[],saved=[]
const storageKey='hddp-studio-designs-v1'
const version='1.1.0'
const cache=new Map()
async function get(id){
  if(cache.has(id))return cache.get(id)
  const res=await fetch('./examples/'+id+'.json?v='+version)
  if(!res.ok)throw new Error('サンプルを取得できません。ページを再読み込みしてください。')
  const data=await res.json()
  cache.set(id,data)
  return data
}
function links(files,group){
  return '<div class="filelinks">'+Object.keys(files).map(f=>'<a href="#" download="'+f+'" data-group="'+group+'">↓ '+f+'</a>').join('')+'</div>'
}
document.addEventListener('click',e=>{
  const a=e.target.closest('a[data-group]')
  if(!a)return
  const url=URL.createObjectURL(new Blob([(a.dataset.group==='input'?modalFiles:opened.files)[a.download]],{type:'text/plain;charset=utf-8'}))
  a.href=url
  setTimeout(()=>URL.revokeObjectURL(url),30000)
})
const field=k=>form.elements.namedItem(k)
const vectors=['state_node','target_rv']
$('#vectors').innerHTML='<span></span><span>初期状態</span><span>終端目標</span>'+
  ['X','Y','Z','Vx','Vy','Vz'].map((label,i)=>'<span>'+label+'</span>'+vectors.map((name,j)=>
    '<input type="number" required step="any" name="'+name+i+'" aria-label="'+(j?'終端目標':'初期状態')+' '+label+'">').join('')).join('')+
  '<p>位置 [km]　速度 [km/s]</p>'
function fill(d){
  initial=d.fields
  unit=initial.tof_fwd>=86400?86400:1
  $('#timeunit').textContent=unit===1?'s':'日'
  for(const [k,v] of Object.entries(initial)){
    if(vectors.includes(k)) v.slice(0,6).forEach((x,i)=>field(k+i).value=x)
    else if(k==='record_policy') field(k).checked=v
    else field(k).value=k==='tof_fwd'?v/unit:v
  }
  field('mass').value=initial.state_node[6]
  $('#center').textContent=({10:'太陽',399:'地球',301:'月'})[d.center]||'ID '+d.center
  $('#control').textContent=d.controls===4?'推力率・方向（4 変数）':'直交 3 成分'
  $('#phase').textContent='Phase '+d.phase
  $('#frame').textContent=d.frame
  $('#customstop').hidden=!d.custom_stop
}
function request(){
  const edits={}
  for(const [k,v] of Object.entries(initial)){
    let value
    if(vectors.includes(k)){
      value=v.slice(0,6).map((_,i)=>field(k+i).valueAsNumber)
      if(k==='state_node') value.push(field('mass').valueAsNumber)
      if(value.every((x,i)=>v[i]===x)) continue
    } else if(k==='record_policy') value=field(k).checked
    else if(k==='tof_fwd') {
      if(field(k).valueAsNumber===v/unit) continue
      value=field(k).valueAsNumber*unit
    } else value=field(k).type==='number'?field(k).valueAsNumber:field(k).value
    if(value!==v) edits[k]=value
  }
  return {name:nameBox.value.trim(),source,edits}
}

function buttons(busy=false){
  $('#run').disabled=$('.actions [data-action="save"]').disabled=busy||!draft
  $('#run span').textContent=$('[data-action="run"]').firstChild.textContent=match?'計算結果を見る':'Julia 用に書き出す'
  $('.public-note').textContent=match?'サンプルは Julia で計算済みです。独自の設定はこの端末で編集・保存できます。':'初期軌道はブラウザでの近似です。独自条件の最適化にはローカル版を使います。'
}
async function load(src,title){
  const rev=++revision
  buttons(true)
  error()
  try{
    const item=src.files?null:records.find(r=>r.id===src.id||r.model===src.id)
    const data=item?await get(item.id):null
    const model=data?null:build(src.files)
    if(rev!==revision)return
    draft=data?.preview??model.preview
    edited=model
    source={id:item?.model,files:data?.inputs??src.files}
    match=item
    sample.value=item?.model??'custom'
    nameBox.value=title
    fill(draft)
    $('#compare-model').value=item?.model??''
    modal.close()
    chartMode='thrust'
    camera('reset')
    show('design')
  }catch(e){
    if(rev!==revision)return
    sample.value=source?.id??'custom'
    caught(e)
  }finally{if(rev===revision)buttons()}
}
async function edit(){
  const rev=++revision
  error()
  buttons(true)
  try{
    if([...form.elements].some(f=>f!==nameBox&&f.validity?.valid===false)){
      draft=match=null
      draw()
      return
    }
    const {edits}=request()
    const id=[source.id,field('propagation').value,field('acceptance_rule').value].join('-')
    const item=Object.keys(edits).every(k=>['propagation','acceptance_rule'].includes(k))&&records.find(r=>r.id===id)
    const data=item?await get(id):null
    if(rev!==revision)return
    match=item
    edited=item?null:build(source.files,edits)
    draft=data?.preview??edited.preview
    draw()
  }catch(e){
    if(rev===revision){draft=match=null;draw();caught(e)}
  }finally{if(rev===revision)buttons()}
}
form.addEventListener('input',e=>{
  if(e.target!==sample&&e.target!==nameBox&&initial)edit()
})
sample.onchange=()=>load({id:sample.value},labels[sample.value])
form.onsubmit=e=>{e.preventDefault();action('run').catch(caught)}
function readSaved(){
  try{return JSON.parse(localStorage.getItem(storageKey)??'[]')}catch{return []}
}
const repo='https://github.com/taichi-u/modified_HDDP'
const download='<a class="zip" href="'+repo+'/releases/download/studio-v'+version+'/HDDP-Studio.zip">HDDP Studio '+version+' をダウンロード（ZIP）</a>'
const localGuide='<p>3 ファイルを同じフォルダに保存し、ローカル版の「TOML を開く」から読み込めます。<button class="link" data-action="local">入手・起動方法</button></p><p>コマンドで実行する場合は HDDP のプロジェクト直下に置き、未使用の出力先を指定してください。</p>'+
  '<code>julia --project=. scripts/run-msjl.jl config.toml iniguess.toml hddp.toml result</code>'
function submit(cmd){
  if(!draft||$('#run').disabled||!form.reportValidity())return
  if(cmd==='run'&&match)return openResult(match.id)
  const files=match?cache.get(match.id).inputs:edited.exportFiles()
  let message=''
  if(cmd==='save'){
    try{
      const name=nameBox.value.trim()||'名称未設定'
      localStorage.setItem(storageKey,JSON.stringify([{name,files},...readSaved()]))
      message='このブラウザに保存しました。「ケースを開く」から再開できます。'
    }catch{message='ブラウザに保存できませんでした。下のファイルをダウンロードしてください。'}
  }
  modalFiles=Object.fromEntries(inputFiles.map((n,i)=>[n,files[i]]))
  dialog('設計の書き出し','<p>'+message+'</p>'+links(modalFiles,'input')+localGuide)
}
function show(next){
  if(next==='results'&&!selected)return openResult(match?.id??records[0].id).catch(caught)
  if(next!==tab)chartMode='thrust'
  tab=next
  for(const p of $$('.panel,#compare'))p.hidden=p.id!==tab
  $('#workspace').hidden=tab==='compare'
  for(const b of $$('nav [data-tab]')){
    if(b.dataset.tab===tab)b.setAttribute('aria-current','page')
    else b.removeAttribute('aria-current')
  }
  history.replaceState(null,'','#'+tab+(tab==='results'?'/'+selected:''))
  draw()
}
function compare(){
  const id=$('#compare-model').value, sort=$('#sort').value
  const items=records.filter(r=>(!id||id===r.model)&&(!$('#converged').checked||r.converged))
  if(sort!=='sequence')items.sort((a,b)=>(a[sort]??Infinity)-(b[sort]??Infinity))
  $('#compare tbody').innerHTML=items.map(r=>'<tr><td>'+labels[r.model]+'</td><td>'+props[r.propagation]+'</td><td>'+rules[r.rule]+
    '</td><td>'+recStatus(r)+'</td><td>'+number(r.mass,8)+'</td><td>'+number(r.residual)+'</td><td><button class="link" data-result="'+r.id+'">詳細 →</button></td></tr>').join('')
  status('Julia で計算済み　'+items.length+' 件　／　収束 '+items.filter(r=>r.converged).length+' 件')
}
$('#compare').addEventListener('change',compare)
function draw(){
  if(tab==='compare')return compare()
  if(tab==='results')resultList()
  const d=tab==='design'?draft:result
  const record=records.find(r=>r.id===selected)
  $('#plot-title').textContent=tab==='design'?(d?.approx?'初期軌道（近似）':'軌道プレビュー'):'計算軌道'
  $('#metric-title').textContent=tab==='design'?'初期推定':'終了判定'
  $('#stats').replaceChildren()
  $('#charttools').replaceChildren()
  $('#plot-info').textContent=''
  if(!d){
    render(null,'初期軌道を表示できません')
    status('入力値を確認してください')
    return
  }
  $('#plot-info').textContent=tab==='results'?record.name:d.frame+'　/　'+(d.nodes-1)+' 区間'
  let info=''
  if(d.diagnostics){
    const diag=d.diagnostics
    info=stat('判定',diag.status,'',record?.converged?'good':'warn')+
      stat('反復 / 採択',(d.history.cost?.value.length||0)+' / '+diag.accepted_updates)+
      stat('目的関数 J',number(diag.cost))+stat('制約残差',number(diag.residual_inf_scaled))+
      stat('終端質量',number(d.states.at(-1)[6],9),'kg')+stat('消費量',number(diag.mass_used_kg),'kg')
    status('終了理由　'+diag.termination_reason+'　　解の品質　'+diag.quality+'　　二次条件　'+diag.second_order)
  } else {
    const end=d.states.at(-1)
    const diff=d.fields.target_rv.map((x,i)=>end[i]-x)
    info=stat('制御区間',d.nodes-1)+stat('終端質量',number(end[6],9),'kg')+
      stat('推進剤消費量',number(d.states[0][6]-end[6]),'kg')+
      stat('推力の最大値',number(rangeMax(d.magnitudes),5),'N')+
      stat('終端位置誤差',number(Math.hypot(...diff.slice(0,3)),5),'km')+
      stat('終端速度誤差',number(Math.hypot(...diff.slice(3)),5),'km/s')
    status((d.approx?'ブラウザ近似　RK4　':'Julia で伝播済み　')+(d.nodes-1)+' 区間　/　'+d.nodes+' 節点　　'+d.frame)
  }
  $('#stats').innerHTML=info
  const titles={thrust:(d.fields.propagation==='impulse_kepler'?'等価推力':'推力履歴')+' [N]',mass:'質量履歴 [kg]',convergence:'制約残差'}
  const choices={thrust:'推力',mass:'質量'}
  if(d.diagnostics) choices.convergence='収束'
  if(!choices[chartMode])chartMode='thrust'
  $('#chart-title').textContent=titles[chartMode]
  $('#charttools').innerHTML=Object.keys(choices).map(k=>'<button data-mode="'+k+'" aria-pressed="'+(k===chartMode)+'">'+choices[k]+'</button>').join('')
  render(d,chartMode)
}
function rangeMax(xs){return xs.reduce((a,x)=>Math.max(a,x),0)}
const recStatus=r=>'<small class="'+(r.converged?'good':'warn')+'">'+esc(r.status)+'</small>'
const recTitle=r=>'<strong>'+labels[r.model]+'</strong><p>'+props[r.propagation]+'　·　'+rules[r.rule]+'</p>'
function resultList(){
  const items=records.filter(r=>r.state==='done'&&r.name.toLowerCase().includes($('#search').value.toLowerCase()))
  $('#resultlist').innerHTML=items.map(r=>'<button class="job '+(selected===r.id?'active':'')+'" data-result="'+r.id+'">'+
    recTitle(r)+recStatus(r)+'<p class="mono">J '+number(r.cost)+'　‖ψ‖∞ '+number(r.residual)+'</p></button>').join('')||'<p class="notice">該当する結果はありません。</p>'
  $('#downloads').innerHTML=result?'<button class="outline" data-action="restart">この条件を設計で開く</button>'+
    '<button class="outline" data-action="detail">判定の詳細</button>'+links(opened.files,'result'):''
}

let resultRev=0
async function openResult(id){
  const r=records.find(r=>r.id===id)
  if(!r)return
  const rev=++resultRev
  const data=await get(id)
  if(rev!==resultRev)return
  opened=data
  opened.files['config.toml']=data.inputs[0]
  result=data.result
  selected=id
  $('#compare-model').value=r.model
  if(tab!=='results')$('#search').value=''
  camera('reset')
  show('results')
  if(matchMedia('(max-width:730px)').matches)$('#workspace').scrollIntoView()
  else $('#resultlist .active')?.scrollIntoView({block:'nearest'})
}
function openDialog(){
  saved=readSaved()
  const items=saved.map((r,i)=>'<div class="job"><button class="link" data-load="'+i+'">'+esc(r.name)+'</button>'+
    '<button class="link remove" data-remove="'+i+'">削除</button></div>').join('')
  dialog('ケースを開く','<p>MSJL の 3 ファイルを選択してください。読み込みと保存はこのブラウザ内で行います。</p><div class="fields">'+
    ['共通設定','初期推定','HDDP 補足'].map((title,i)=>'<label>'+title+'<input id="upload'+i+'" type="file" accept=".toml"></label>').join('')+
    '</div><button class="primary" data-action="import">TOML を読み込む</button><h2>このブラウザに保存した設計</h2>'+
    (items||'<p>保存した設計はありません。</p>'))
}
async function action(cmd){
  if(['xy','3d','zoom-in','zoom-out','reset'].includes(cmd)) return camera(cmd)
  if(['run','save'].includes(cmd)) return submit(cmd)
  switch(cmd){
    case 'expand': $('#workspace').classList.toggle('expanded'); break
    case 'close': modal.close();break
    case 'new': await load({id:'solar'},'新規ケース');break
    case 'open': await openDialog();break
    case 'restart': await load({id:selected},records.find(r=>r.id===selected).name.slice(0,80));break
    case 'import': {
      const inputs=[0,1,2].map(i=>$('#upload'+i).files[0])
      if(inputs.some(f=>!f))throw new Error('3 つのファイルを選んでください。')
      if(inputs.some(f=>f.size>2*1024*1024))throw new Error('各ファイルは 2 MB 以内にしてください。')
      const files=await Promise.all(inputs.map(f=>f.text()))
      await load({files},inputs[1].name.replace(/\.toml$/i,'').slice(0,80))
      break
    }
    case 'local':
      dialog('自分の PC で最適化する','<p>計算用の Julia コードとブラウザ画面をまとめたローカル版です。入力と計算履歴は自分の PC に保存されます。</p>'+download+
        '<p>1. <a target="_blank" rel="noopener noreferrer" href="https://julialang.org/install/">Julia 1.12 以降</a> をインストールして、ZIP をすべて展開します。</p>'+
        '<p>2. Windows は <b>Start-HDDP.cmd</b> をダブルクリックします。macOS と Linux は展開した HDDP-Studio フォルダで <b>sh Start-HDDP.command</b> を実行します。</p>'+
        '<p>3. 初回は依存パッケージの取得にインターネットが必要です。端末を開いたまま数分お待ちください。ブラウザが開いたら「最適化を実行」で計算できます。</p>'+
        '<p>公開版から条件を移すには「保存」で書き出した 3 ファイルを、ローカル版の「TOML を開く」で選択します。</p>'+
        '<a href="'+repo+'/tree/studio-v'+version+'/studio" target="_blank" rel="noopener noreferrer">操作ガイドとソースコード</a>')
      break
    case 'help':
      dialog('HDDP Studio '+version+' 公開版','<p>サンプル、伝播方式、採択規則を選び「計算結果を見る」を押すと、Julia の再帰ソルバーで計算した結果が開きます。「比較」では全 27 件の残差と消費量を確認できます。</p>'+
        '<p>optimal は一次条件と二次条件の検査を通過した解、first_order_converged は一次条件を満たした解です。trust_region_failed は信頼領域を更新できずに停止した未収束の結果です。</p>'+
        '<h2>図の操作</h2><p>ドラッグで平行移動、3D 表示では回転します。ホイールで拡大・縮小できます。節点やグラフにカーソルを合わせると、経過時間と質量が表示されます。凡例を押すと表示を切り替えられます。</p>'+
        '<p>矢印は慣性系の推力を投影したものです。基準円は初期の中心距離を半径とする XY 平面上の円です。短い軌道は出発点を原点にした相対座標で表示します。</p>'+
        '<h2>独自条件での設計</h2><p>編集した条件と読み込んだファイルは外部に送信しません。固定時間・二体問題の前進区間が対象です。初期軌道はブラウザで 4 次の Runge–Kutta 法により近似します。Sundman も実時間で積分します。新しい条件での HDDP 最適化はローカル版で行ってください。</p>'+localGuide+
        '<p>Ctrl O　開く　／　Ctrl S　保存　／　Ctrl Enter　結果・書き出し</p>')
      break
    case 'detail':{
      const d=result.diagnostics, metrics=d.returned_point||{}
      dialog('返却点の診断',stat('ステータス',d.status)+stat('終了理由',d.termination_reason)+stat('詳細',d.failure_reason)+
        stat('解の品質',d.quality)+stat('二次条件',d.second_order)+stat('伝播方式',d.propagation)+
        '<h2>最適性指標</h2>'+Object.entries(metrics).map(([key,v])=>stat(esc(key),number(v))).join('')+
        '<h2>終端残差</h2>'+d.residual_rv.map((n,i)=>stat(['X','Y','Z','Vx','Vy','Vz'][i],number(n),i<3?'km':'km/s')).join(''))
      break
    }
  }
}
function menus(next){
  for(const m of $$('.menu')){
    m.lastElementChild.hidden=m!==next
    m.firstElementChild.setAttribute('aria-expanded',String(m===next))
  }
}
document.addEventListener('click',async e=>{
  const b=e.target.closest('button')
  if(b?.matches('.menu > button')){ menus(b.nextElementSibling.hidden?b.parentElement:null);return }
  menus()
  if(!b)return
  const d=b.dataset
  try {
    if(d.tab&&records.length)show(d.tab)
    if(d.mode){chartMode=d.mode;draw()}
    if(d.action)await action(d.action)
    if(d.result)await openResult(d.result)
    if(d.load)await load({files:saved[d.load].files},saved[d.load].name)
    if(d.remove&&confirm('このブラウザから設計を削除しますか？')){
      saved.splice(Number(d.remove),1)
      localStorage.setItem(storageKey,JSON.stringify(saved))
      openDialog()
    }
  } catch(e){caught(e)}
})
document.addEventListener('keydown',e=>{
  if(e.key==='Escape')menus()
  if(modal.open||!(e.ctrlKey||e.metaKey))return
  const cmd=({o:'open',s:'save',enter:'run'})[e.key.toLowerCase()]
  if(!cmd)return
  e.preventDefault()
  if(!e.repeat)action(cmd).catch(caught)
})
$('#search').addEventListener('input',resultList)

async function boot(){
  const [desired,id]=location.hash.slice(1).split('/')
  records=await get('index')
  for(const r of records)r.name=[labels[r.model],props[r.propagation],rules[r.rule]].join(' · ')
  $('#counts').textContent='HDDP　/　'+records.length+' ケース'
  await load({id:'solar'},labels.solar)
  if(desired==='results'&&records.some(r=>r.id===id))await openResult(id)
  else if(['compare','results'].includes(desired))show(desired)
}
boot().catch(caught)
