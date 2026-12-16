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
const time=s=>s.replace('T',' ').slice(0,19)
const labels=Object.fromEntries([...sample.options].filter(o=>!o.hidden).map(o=>[o.value,o.textContent]))
const inputFiles=['config.toml','iniguess.toml','hddp.toml']
function links(id,kind,files){
  return '<div class="filelinks">'+files.map(f=>'<a download href="/download/'+id+'/'+kind+'/'+f+'">↓ '+f+'</a>').join('')+'</div>'
}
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
async function api(route,params={},signal){
  const res=await fetch('/api/'+route,{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(params),signal})
  const obj=await res.json()
  if(!res.ok) throw new Error(obj.error||'リクエストに失敗しました')
  return obj
}

let tab='design', source, initial, draft, result, selected, active, records=[], loading=false, posting=false
let timer, controller, unit=1, chartMode='thrust', runningData, lastId
const field=k=>form.elements.namedItem(k)
const vectors=['state_node','target_rv']
$('#vectors').innerHTML='<span></span><span>初期状態</span><span>終端目標</span>'+
  ['X','Y','Z','Vx','Vy','Vz'].map((label,i)=>'<span>'+label+'</span>'+vectors.map((name,j)=>
    '<input type="number" required step="any" name="'+name+i+'" aria-label="'+(j?'終端目標':'初期状態')+' '+label+'">').join('')).join('')+
  '<p>位置 [km]　速度 [km/s]</p>'
function fill(d){
  initial=d.fields
  const angle=d.fixed_angle
  field('tof_fwd').disabled=field('propagation').disabled=!!angle
  $('#angle-info').hidden=!angle
  if(angle){
    const target=angle.terminal==='equatorial_orbit'
      ? '赤道面で半径 '+number(angle.radius_km,9)+' km、速さ '+number(angle.speed_km_s,9)+' km/s'
      : '遠い側の交点半径 '+number(angle.node_radius_km,9)+' km'
    $('#angle-info').textContent='終端条件は'+target+'。補足設定の角度刻み '+number(angle.step_rad)+' rad から飛行時間を計算します。'
  }
  $('#vectors').classList.toggle('angle',!!angle)
  for(let i=0;i<6;i++) field('target_rv'+i).disabled=!!angle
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
      if(field(k).disabled) continue
      if(field(k).valueAsNumber===v/unit) continue
      value=field(k).valueAsNumber*unit
    } else value=field(k).type==='number'?field(k).valueAsNumber:field(k).value
    if(value!==v) edits[k]=value
  }
  return {name:nameBox.value.trim(),source,edits}
}
function buttons(){
  const disabled=posting || loading || !draft
  $('#run').disabled=disabled || !!active
  $('.actions [data-action="save"]').disabled=disabled
}
function invalidate(){
  clearTimeout(timer)
  controller?.abort()
  controller=new AbortController()
  return controller.signal
}
async function load(src,title){
  const signal=invalidate()
  loading=true;buttons();error()
  status('初期軌道を計算中…')
  try {
    const d=await api('preview',{source:src},signal)
    if(signal.aborted) return
    source=src;draft=d
    sample.value=labels[src.id]?src.id:'custom'
    nameBox.value=title
    fill(d)
    modal.close()
    chartMode='thrust'
    camera('reset')
    show('design')
  } catch(e){
    sample.value=labels[source?.id]?source.id:'custom'
    caught(e)
  } finally { if(!signal.aborted){loading=false;buttons()} }
}
function edit(){
  const signal=invalidate()
  loading=true;buttons();error()
  if([...form.elements].some(f=>f!==nameBox && f.validity?.valid===false)){
    draft=null;loading=false;buttons();draw()
    return
  }
  status('初期軌道を更新中…')
  timer=setTimeout(async()=>{
    try {
      const d=await api('preview',request(),signal)
      if(!signal.aborted){
        draft=d
        if(d.fixed_angle) field('tof_fwd').value=d.elapsed_s.at(-1)/unit
      }
    } catch(e){
      if(!signal.aborted){ draft=null;caught(e) }
    } finally {
      if(!signal.aborted){ loading=false;buttons();draw() }
    }
  },320)
}
form.addEventListener('input',e=>{
  if(e.target!==sample && e.target!==nameBox && initial) edit()
})
sample.onchange=()=>load({id:sample.value},labels[sample.value])
form.onsubmit=e=>{ e.preventDefault(); submit('run') }
async function submit(action){
  if(tab!=='design') show('design')
  if(posting||!initial||!form.reportValidity()) return
  if(action==='run' && active) return show('running')
  // A keyboard shortcut may arrive before the debounced preview.
  if(loading||!draft) { status('軌道と入力値を確認してください');return }
  const req=request()
  posting=true;buttons();error()
  status(action==='run'?'ジョブを開始しています…':'設計を保存しています…')
  try {
    const rec=await api(action,req)
    if(action==='save'){
      status('設計を保存しました　'+rec.name)
      dialog('設計を保存しました','<p>'+esc(rec.name)+'</p>'+links(rec.id,'input',inputFiles)+'<p>「ファイル」からこのケースを再度開けます。</p>')
    } else {
      lastId=rec.id
      active={info:rec,rows:[],seconds:0}
      runningData=draft
      show('running')
    }
    await refresh()
    if(tab==='running' && active) draw()
  } catch(e){caught(e)}
  finally {posting=false;buttons()}
}

function show(next){
  if(next!==tab) chartMode='thrust'
  tab=next
  for(const p of $$('.panel')) p.hidden=p.id!==tab
  for(const b of $$('nav [data-tab]')){
    if(b.dataset.tab===tab) b.setAttribute('aria-current','page')
    else b.removeAttribute('aria-current')
  }
  history.replaceState(null,'','#'+tab)
  if(tab==='results'&&!selected){
    const rec=records.find(r=>r.state==='done')
    if(rec) { openResult(rec.id);return }
  }
  draw()
}
function draw(){
  $('#workspace').classList.toggle('running',tab==='running')
  $('.tools').hidden=tab==='running'
  if(tab==='results') resultList()
  if(tab==='running') jobList()
  const d=tab==='design'?draft:tab==='results'?result:runningData
  const live=tab==='running'&&active
  const record=records.find(r=>r.id===selected)
  $('#plot-title').textContent=tab==='design'?'軌道プレビュー':tab==='results'?'計算軌道':'収束履歴'
  $('#plot-info').textContent=''
  $('#metric-title').textContent=tab==='design'?'初期推定':tab==='running'?'実行状況':'終了判定'
  $('#stats').replaceChildren()
  $('#charttools').replaceChildren()
  $('#chart-title').textContent='推力履歴'
  if(!d || (tab==='running' && !live)){
    const msg=tab==='running'?'実行中のジョブはありません':tab==='results'?(selected?'結果を読み込み中…':'計算が完了すると、ここに結果が表示されます'):'初期軌道を表示できません'
    render(null,msg);status(msg);return
  }
  $('#plot-info').textContent=live?active.info.name:tab==='results'?record?.name||'':d.frame+'　/　'+(d.nodes-1)+' 区間'
  let info=''
  if(live){
    const row=live.rows.at(-1)
    info=stat('状態',live.stopping?'停止待ち':'実行中','','warn')+
      stat('経過時間',fixed(live.seconds,1),'s')+
      stat('反復回数',live.rows.length+' / '+live.info.max)+stat('採択',live.rows.filter(r=>r.accepted).length)+
      stat('目的関数 J',number(row?.cost))+stat('制約残差',number(row?.residual_inf))
    status(live.stopping?'現在の反復が終わると停止します':'HDDP を実行中　'+live.info.name)
  } else if(d.diagnostics){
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
      (d.fixed_angle
        ? stat('終端制約残差',number(d.residual_inf_scaled))+stat('飛行時間',number(d.elapsed_s.at(-1),8),'s')
        : stat('終端位置誤差',number(Math.hypot(...diff.slice(0,3)),5),'km')+
          stat('終端速度誤差',number(Math.hypot(...diff.slice(3)),5),'km/s'))
    status('初期推定を伝播済み　　'+(d.nodes-1)+' 区間　/　'+d.nodes+' 節点　　'+d.frame)
  }
  $('#stats').innerHTML=info
  const titles={thrust:(live?'初期推力':d.fields.propagation==='impulse_kepler'?'等価推力':'推力履歴')+' [N]',mass:'質量履歴 [kg]',convergence:'制約残差'}
  const choices={thrust:'推力',mass:'質量'}
  if(d.diagnostics) choices.convergence='収束'
  if(!choices[chartMode])chartMode='thrust'
  $('#chart-title').textContent=titles[chartMode]
  $('#charttools').innerHTML=Object.keys(choices).map(k=>'<button data-mode="'+k+'" aria-pressed="'+(k===chartMode)+'">'+choices[k]+'</button>').join('')
  const shown=live?{...d,running:true,waiting:true,history:{phase_constraint:{value:live.rows.map(r=>r.residual_inf)}}}:d
  render(shown,chartMode)
}
function rangeMax(xs){ return xs.reduce((a,x)=>Math.max(a,x),0) }
const recTitle=r=>'<strong>'+esc(r.name)+'</strong><p>'+esc(time(r.created))+'　·　'+r.controls+' 変数</p>'
const recStatus=r=>'<small class="'+(r.converged?'good':'warn')+'">'+esc(r.status||({error:'エラー',stopped:'停止しました',running:'実行中',interrupted:'中断',saved:'保存済み'})[r.state]||r.state)+'</small>'
function resultList(){
  const items=records.filter(r=>r.state==='done'&&r.name.toLowerCase().includes($('#search').value.toLowerCase()))
  $('#resultlist').innerHTML=items.map(r=>'<button class="job '+(selected===r.id?'active':'')+'" data-result="'+r.id+'">'+
    recTitle(r)+recStatus(r)+'<p class="mono">J '+number(r.cost)+'　‖ψ‖∞ '+number(r.residual)+'</p></button>').join('')||'<p class="notice">該当する結果はありません。</p>'
  $('#downloads').innerHTML=result?'<button class="outline" data-action="restart">この解を初期推定に使う</button>'+
    '<button class="outline" data-action="detail">判定の詳細</button>'+links(selected,'result',result.files)+links(selected,'input',['config.toml']):''
}
function jobList(){
  const jobs=records.filter(r=>r.state!=='saved'&&r.id!==active?.info.id)
  const live=active?'<div class="job active">'+recTitle(active.info)+'<p class="warn">'+(active.stopping?'停止待ち':active.rows.length?'実行中':'準備中・初回コンパイル')+
    '</p><button class="outline" data-action="stop" '+(active.stopping?'disabled':'')+'>停止</button></div>':''
  $('#jobs').innerHTML=live+jobs.map(r=>'<div class="job">'+recTitle(r)+recStatus(r)+
    (r.error?'<p>'+esc(r.error)+'</p>':'')+'<div>'+(r.state==='done'?'<button class="outline" data-result="'+r.id+'">結果を見る</button>':'')+
    '<button class="outline" data-load="'+r.id+'">設計を開く</button></div></div>').join('')||'<p class="notice">設計画面で最適化を実行してください。</p>'
}
async function openResult(id){
  selected=id
  result=null
  show('results')
  const d=await api('result',{id})
  if(id!==selected) return
  result=d
  camera('reset')
  draw()
}
async function refresh(){
  records=await api('index')
  $('#counts').textContent='保存 '+records.filter(r=>r.state==='saved').length+'　　結果 '+records.filter(r=>r.state==='done').length
  if(tab==='results') resultList()
  if(tab==='running') jobList()
}
async function poll(){
  try {
    const before=lastId
    const live=await api('active')
    // Discard an idle response that was sent before a new submission.
    if(before!==lastId && live?.info.id!==lastId) return
    $('.connection').className='connection ok'
    $('.connection span').textContent='local  /  Julia'
    if(live && live.info.id!==lastId){
      runningData=await api('preview',{source:{id:live.info.id}})
      lastId=live.info.id
    }
    const previous=active
    active=live
    if(!active && previous){
      await refresh()
      const done=records.find(r=>r.id===previous.info.id)
      if(tab==='running' && done?.state==='done') await openResult(done.id)
      else if(tab==='running') draw()
      else status('計算終了　'+previous.info.name+'　'+(done?.error||done?.status||done?.state||''))
    }
    if(active && tab==='running') draw()
    if($('.connection').dataset.retry){
      delete $('.connection').dataset.retry
      await refresh()
      if(!initial && !loading) await load({id:'solar'},labels.solar)
      else draw()
    }
    $('nav [data-tab="running"]').classList.toggle('busy',!!active)
    buttons()
  } catch(e){
    $('.connection').className='connection off'
    $('.connection').dataset.retry='1'
    $('.connection span').textContent='未接続'
    status('接続エラー　'+e.message)
  } finally {setTimeout(poll,active?600:2500)}
}
async function openDialog(){
  await refresh()
  const saved=records.map(r=>'<div class="job"><button class="link" data-load="'+r.id+'">'+esc(r.name)+'</button>'+
    '<p>'+esc(time(r.created))+'　'+recStatus(r)+'</p>'+links(r.id,'input',inputFiles)+'</div>').join('')
  dialog('ケースを開く','<p>MSJL 共通設定、初期推定、HDDP 補足設定を選択してください。</p><div class="fields">'+
    ['共通設定','初期推定','HDDP 補足'].map((title,i)=>'<label>'+title+'<input id="upload'+i+'" type="file" accept=".toml"></label>').join('')+
    '</div><button class="primary" data-action="import">TOML を読み込む</button><h2>保存した設計と実行時の入力</h2>'+
    (saved||'<p>保存した設計はありません。</p>'))
}
async function action(cmd){
  if(['xy','3d','zoom-in','zoom-out','reset'].includes(cmd)) return camera(cmd)
  if(['run','save'].includes(cmd)) return submit(cmd)
  switch(cmd){
    case 'reload': await refresh(); if(selected)await openResult(selected); break
    case 'expand': $('#workspace').classList.toggle('expanded'); break
    case 'close': modal.close();break
    case 'new': await load({id:'solar'},'新規ケース');break
    case 'open': await openDialog();break
    case 'restart': await load({id:selected,restart:true},records.find(r=>r.id===selected).name.slice(0,74)+' 再計算');break
    case 'import': {
      const inputs=[0,1,2].map(i=>$('#upload'+i).files[0])
      if(inputs.some(f=>!f))throw new Error('3 つのファイルを選んでください。')
      const files=await Promise.all(inputs.map(f=>f.text()))
      await load({files},inputs[1].name.replace(/\.toml$/i,'').slice(0,80))
      break
    }
    case 'stop':
      if(active){await api('stop',{id:active.info.id}); if(active)active.stopping=true;draw()}
      break
    case 'help':
      dialog('HDDP Studio の使い方','<p>サンプルを選ぶか、3 つの TOML から設計を開きます。指定フェーズの単一前進区間を計算します。等角度の例では飛行時間を積分し、終端条件と刻みは補足 TOML で設定します。</p>'+
        '<h2>図の操作</h2><p>ドラッグで平行移動、3D 表示では回転します。ホイールで拡大・縮小できます。節点やグラフにカーソルを合わせると、経過時間と質量が表示されます。凡例を押すと表示を切り替えられます。</p>'+
        '<p>矢印は慣性系の推力を投影したものです。基準円は初期の中心距離を半径とする XY 平面上の円です。短い軌道は出発点を原点にした相対座標で表示します。</p>'+
        '<h2>計算と再開</h2><p>実行中は無次元の制約残差を対数表示します。最初の実行にはコンパイル時間がかかります。停止は次の反復判定時に反映されます。結果のうち optimal と first_order_converged が収束扱いです。未収束の計算でも有限な軌道は保存します。</p>'+
        '<p>Ctrl O で入力を開く　／　Ctrl S で保存　／　Ctrl Enter で実行</p>')
      break
    case 'detail':{
      const d=result.diagnostics, metrics=d.returned_point||{}
      dialog('返却点の診断',stat('ステータス',d.status)+stat('終了理由',d.termination_reason)+stat('詳細',d.failure_reason)+
        stat('解の品質',d.quality)+stat('二次条件',d.second_order)+stat('伝播方式',d.propagation)+
        '<h2>最適性指標</h2>'+Object.entries(metrics).map(([key,v])=>stat(esc(key),number(v))).join('')+
        (d.residual_rv
          ? '<h2>終端残差</h2>'+d.residual_rv.map((n,i)=>stat(['X','Y','Z','Vx','Vy','Vz'][i],number(n),i<3?'km':'km/s')).join('')
          : '<h2>終端残差（無次元）</h2>'+d.residual_scaled.map((n,i)=>stat(esc(d.residual_names[i]),number(n))).join('')+
            stat('飛行時間',number(d.duration_s,9),'s')))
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
    if(d.tab)show(d.tab)
    if(d.mode){chartMode=d.mode;draw()}
    if(d.action)await action(d.action)
    if(d.result)await openResult(d.result)
    if(d.load)await load({id:d.load},records.find(r=>r.id===d.load).name)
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
  const desired=location.hash.slice(1)
  poll()
  await Promise.all([load({id:'solar'},labels.solar),refresh()])
  if(['running','results'].includes(desired))show(desired)
}
boot().catch(caught)
