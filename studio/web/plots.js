const AU = 149597870.7
const ink = '#e5e9ed', grid = '#272b31', axis = '#41474f'
const orange = '#ff9148', blue = '#6bb6ff', teal = '#61d1b8', purple = '#bd9aff'
const orbit = document.querySelector('#orbit'), chart = document.querySelector('#chart')
const px = x => Math.round(x * 100) / 100
const path = (points, color, width=1, attrs='') =>
  '<path d="M' + points.map(([x,y]) => px(x)+','+px(y)).join('L') + '" stroke="'+color+'" fill="none" stroke-width="'+width+'" '+attrs+'/>'
const line = (x,y,X,Y,c=grid,w=1,attrs='') => path([[x,y],[X,Y]],c,w,attrs)
const circle = (x,y,r,stroke,fill='none',width=1,attrs='') =>
  '<circle cx="'+x+'" cy="'+y+'" r="'+r+'" stroke="'+stroke+'" fill="'+fill+'" stroke-width="'+width+'" '+attrs+'/>'
const text = (x,y,s,anchor='middle',cls='') =>
  '<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'" class="'+cls+'">'+s+'</text>'
const svg = body => '<svg xmlns="http://www.w3.org/2000/svg">'+body+'<g class="pointer"></g></svg>'
const finite = Number.isFinite
const fmt = n => n === 0 ? '0' : !finite(n) ? '—' : +n.toPrecision(5)
const clamp = (x,lo,hi) => Math.min(hi,Math.max(lo,x))
const range = values => values.reduce(([lo,hi],n)=>[Math.min(lo,n),Math.max(hi,n)],[Infinity,-Infinity])
function spacing(n) {
  const d = 10 ** Math.floor(Math.log10(n))
  return d * [1,2,2.5,5,10].find(m=>m*d >= n*.999999)
}
function ticks(min,max,step) {
  if (!(step>0) || !finite(step)) return []
  const start = Math.ceil(min/step-1e-10)
  const count = clamp(Math.floor(max/step+1e-10)-start+1,0,80)
  return Array.from({length:count},(_,i)=>(i+start)*step)
}
const hidden = new Set()
function legend(lines) {
  return '<div class="legend">'+lines.map(([key,color,shape]) => {
    const icon = shape==='circle' ? circle(9,5.5,3.5,color,'none',1.6) :
      shape==='arrow' ? path([[0,6],[16,6],[11,2],[16,6],[11,10]],color,1.4) :
      line(0,6,17,6,color,shape==='dash'?1:2,shape==='dash'?'stroke-dasharray="4 3"':'')
    return '<button data-line="'+key+'" aria-pressed="'+(!hidden.has(key))+'"><svg>'+icon+'</svg>'+key+'</button>'
  }).join('')+'</div>'
}
for (const el of [chart,orbit]) el.addEventListener('click',e=>{
  const key = e.target.closest('[data-line]')?.dataset.line
  if (!key) return
  hidden.has(key) ? hidden.delete(key) : hidden.add(key)
  draw()
})

let data, mode='Julia で初期軌道を計算しています…', xy=true, zoom=1, yaw=0, pitch=.65, pan=[0,0], dragging, points=[], timePlot
const clock = t => t>=86400 ? [86400,'日'] : t>=3600 ? [3600,'h'] : [1,'s']
function trajectory(d) {
  const W=orbit.clientWidth, H=orbit.clientHeight
  const L=58, T=51, R=W-24, B=H-40, w=R-L, h=B-T
  if (w<50 || h<50) return
  const states=d.states, start=states[0], target=d.fields.target_rv
  const span=Math.max(...[0,1,2].map(i=>{
    const [a,b]=range(states.map(s=>s[i]))
    return b-a
  }))
  const relative=span<Math.hypot(...start.slice(0,3))*.08
  const unit=d.center===10 && !relative ? AU : 1
  const units=unit===AU?'au':'km'
  function rotate(x,y,z) {
    if (xy) return [x,y]
    return [Math.cos(yaw)*x-Math.sin(yaw)*y,
      (Math.sin(yaw)*x+Math.cos(yaw)*y)*Math.cos(pitch)-Math.sin(pitch)*z]
  }
  function project(s) {
    return rotate(...[0,1,2].map(i=>(s[i]-(relative?start[i]:0))/unit))
  }
  const projected=states.map(project), hasTarget=target.length===6
  const ends=hasTarget?[...projected,project(target)]:projected
  const [x1,x2]=range(ends.map(s=>s[0])), [y1,y2]=range(ends.map(s=>s[1]))
  const scale=zoom*Math.min((w-48)/Math.max(x2-x1,.000001),(h-50)/Math.max(y2-y1,.000001))
  const ox=L+w/2-(x1+x2)*scale/2+pan[0], oy=T+h/2+(y1+y2)*scale/2+pan[1]
  const screen=([x,y])=>[ox+x*scale,oy-y*scale]
  points=projected.map(screen)
  const [tx,ty]=hasTarget?screen(project(target)):[]
  const step=spacing(Math.max(49,h/8,w/14)/scale)
  let g='<defs><clipPath id="bounds"><rect x="'+L+'" y="'+T+'" width="'+w+'" height="'+h+'"/></clipPath>'+
    '<radialGradient id="halo"><stop stop-color="#ffb332" stop-opacity=".4"/><stop offset="1" stop-color="#ffb332" stop-opacity="0"/></radialGradient></defs>'
  for(const a of ticks((L-ox)/scale,(R-ox)/scale,step)){
    const x=ox+a*scale
    g+=line(x,T,x,B,a===0?axis:grid)+text(x,B+16,fmt(a))
  }
  for(const a of ticks((oy-B)/scale,(oy-T)/scale,step)){
    const y=oy-a*scale
    g+=line(L,y,R,y,a===0?axis:grid)+text(L-9,y+4,fmt(a),'end')
  }
  const prefix=relative?'Δ':''
  g+=line(L,T,L,B,axis)+line(L,B,R,B,axis)
  g+=text(L+w/2,H-6,prefix+(xy?'X':'X′')+' ['+units+']')
  g+='<g transform="translate(14 '+(T+h/2)+') rotate(-90)">'+text(0,0,prefix+(xy?'Y':'Y′')+' ['+units+']')+'</g>'
  const key=d.diagnostics?'計算軌道':'初期軌道'
  const legends=[[key,orange],['推力方向',teal,'arrow']]
  if(hasTarget) legends.push(['目標',blue,'circle'])
  g+='<g clip-path="url(#bounds)">'
  if (!relative) {
    const radius=Math.hypot(...start.slice(0,3))/unit
    const guide='基準円 '+fmt(radius)+' '+units
    legends.push([guide,'#868d97','dash'])
    if(!hidden.has(guide)) {
      const ref=Array.from({length:241},(_,j)=>screen(rotate(radius*Math.cos(j*Math.PI/120),radius*Math.sin(j*Math.PI/120),0)))
      g+=path(ref,'#59616c',1,'stroke-dasharray="5 5"')
    }
    const sun=d.center===10, color=sun?'#ffbf53':blue
    g+=circle(ox,oy,22,'none','url(#halo)')+circle(ox,oy,6,color,color)
    g+=text(ox+12,oy+4,sun?'太陽':d.center===399?'地球':'中心天体','start','label')
  }
  if(!hidden.has(key)){
    g+=path(points,orange,2.45,'stroke-linejoin="round"')
    for(let i=0;i<points.length;i+=Math.ceil(points.length/80))
      g+=circle(...points[i],2.1,orange,'#202125',1.15)
  }
  if(!hidden.has('推力方向')) {
    const stride=Math.max(1,Math.ceil(points.length/Math.max(8,w/51)))
    d.thrust.forEach(([fx,fy,fz],j)=>{
      if(j%stride) return
      const [x,y]=points[j], [a,b]=rotate(fx,fy,fz)
      const len=Math.hypot(a,b)
      if(!(len>0)) return
      const u=a/len,v=-b/len, size=len/d.fields.Tmax*clamp(w*.06,30,60)
      if(size<3) return
      const ex=x+size*u,ey=y+size*v, head=Math.min(5,size/3)
      g+=line(x,y,ex,ey,teal,1.4)+path([[ex-head*u+head*.75*v,ey-head*v-head*.75*u],[ex,ey],[ex-head*u-head*.75*v,ey-head*v+head*.75*u]],teal,1.65)
    })
  }
  if(hasTarget&&!hidden.has('目標')) g+=circle(tx,ty,6,blue,'#15171a',1.7)+circle(tx,ty,1.9,'none',blue)
  const place=(x,y,label,color,dy)=>{
    const margin=42+label.length*12
    const dir=x<L+margin?1:x>R-margin?-1:x<L+w/2?-1:1
    const endX=clamp(x+dir*32,L+36,R-36), endY=clamp(y+dy,T+13,B-12)
    return path([[x,y],[endX-dir*12,endY],[endX,endY]],color,1)+text(endX+dir*5,endY+4,label,dir>0?'start':'end','label')
  }
  const [sx,sy]=points[0],[ex,ey]=points.at(-1)
  g+=circle(sx,sy,5,ink,'#1a1d21',2)+place(sx,sy,'出発',ink,sy>T+60?-29:30)
  g+=circle(ex,ey,4,orange,orange)
  if(!hasTarget) g+=place(ex,ey,'終端',orange,29)
  else if(!hidden.has('目標')){
    const near=Math.hypot(tx-ex,ty-ey)<9
    g+=place(tx,ty,near?'終端・目標':'目標',blue,ty<=ey?-30:30)
    if(!near) g+=place(ex,ey,'終端',orange,ty<=ey?29:-29)
  }
  g+='</g>'
  if(!xy) {
    const u=R-37,v=T+30
    for(const [i,name,c] of [[0,'X',orange],[1,'Y',teal],[2,'Z',blue]]){
      const [dx,dy]=rotate(+(i===0),+(i===1),+(i===2))
      g+=line(u,v,u+dx*21,v-dy*21,c,1.6)+text(u+dx*29,v-dy*29+4,name)
    }
  }
  orbit.innerHTML=legend(legends)+svg(g)
  orbit.classList.add('drag')
}

function series(el,d,kind) {
  const W=el.clientWidth,H=el.clientHeight
  const duration=d.elapsed_s?.at(-1)??d.fields.tof_fwd
  const [factor,unit]=clock(duration)
  const convergence=kind==='convergence', mass=kind==='mass'
  const lines = convergence ? [['制約残差',orange,d.history.phase_constraint?.value || []]] :
    mass ? [['質量',blue,d.states.map(s=>s[6])]] :
      [['|F|',orange,d.magnitudes],...['Fx','Fy','Fz'].map((s,i)=>[s,[blue,teal,purple][i],d.thrust.map(v=>v[i])])]
  let ys=lines.flatMap(a=>a[2]).filter(finite)
  const count=lines[0][2].length
  if(!count) {
    el.innerHTML='<span class="empty">'+(d.waiting?'最初の反復を待っています…':'反復履歴がありません')+'</span>'
    return
  }
  const xmax=convergence?Math.max(count,2):duration/factor
  const log=y=>Math.log10(Math.max(1e-16, y))
  if(convergence) ys=ys.map(log)
  if(!mass&&!convergence) ys.push(0)
  let [lo,hi]=range(ys)
  const T=39,L=mass?88:58,R=W-19,B=H-33,w=R-L,h=B-T
  if(w<20 || h<20) return
  if(hi===lo) { hi+=.5;lo-=.5 }
  let step=spacing((hi-lo)/Math.max(3,Math.floor(h/32)))
  if(convergence) step=Math.max(1,Math.ceil(step))
  lo=Math.floor(lo/step)*step
  hi=Math.ceil(hi/step)*step
  const X=t=>L+t/xmax*w,Y=y=>B-(y-lo)/(hi-lo)*h
  const x=i=>X(convergence?i+1:d.elapsed_s?d.elapsed_s[i]/factor:xmax*i/(mass?count-1:count))
  const y=v=>Y(convergence?log(v):v)
  let g=''
  for(const a of ticks(lo,hi,step)){
    const lab=convergence?'1e'+a:mass?+a.toPrecision(8):fmt(a)
    g+=line(L,Y(a),R,Y(a),a===0?axis:grid)+text(L-7,Y(a)+4,lab,'end')
  }
  for(const a of ticks(0,xmax,Math.max(convergence?1:0,spacing(xmax/Math.max(w/55,2))))) {
    g+=line(X(a),T,X(a),B)+text(X(a),B+14,fmt(a))
  }
  g+=text(L+w/2,H-4,convergence?'反復回数':'経過時間 ['+unit+']')
  g+=line(L,T,L,B,axis)+line(L,B,R,B,axis)
  for(const [name,color,values] of lines) {
    if(hidden.has(name)) continue
    const pts=[]
    values.forEach((v,i)=>{
      if(!finite(v)) return
      pts.push([x(i),y(v)])
      if(!mass&&!convergence) pts.push([x(i+1),y(v)])
    })
    if(pts.length>1) g+=path(pts,color,color===orange?2:1.5)
    if(pts.length && convergence) g+=circle(...pts.at(-1),3,color,color)
  }
  el.innerHTML=legend(lines)+svg(g)
  if(!convergence) timePlot={x,y,lines,mass,count,factor,unit,xmax,L,w,T,B}
}

function highlight(index) {
  const a=orbit.querySelector('.pointer'), b=chart.querySelector('.pointer')
  if(!a || !timePlot) return
  a.innerHTML=''
  if(b) b.innerHTML=''
  if(index<0 || !points[index]) return
  const [x,y]=points[index], {x:at,lines,mass,count,factor,unit,T,B}=timePlot
  const t=fmt((data.elapsed_s?.[index]??data.fields.tof_fwd*index/(points.length-1))/factor)
  const label='T + '+t+' '+unit+'   '+fmt(data.states[index][6])+' kg'
  const w=label.length*7+13, tx=clamp(x+10,0,orbit.clientWidth-w),ty=clamp(y-30,40,orbit.clientHeight-27)
  a.innerHTML=circle(x,y,5,ink,orange,1.5)+'<rect x="'+tx+'" y="'+ty+'" width="'+w+'" height="23" rx="3" fill="#31363d"/>'+text(tx+7,ty+16,label,'start','tag')
  if(!b) return
  const k=Math.min(index,count-1)
  const num=Number(lines[0][2][k].toPrecision(7))
  const s=mass?num+' kg':num+' N'
  const bx=clamp(at(index),57,chart.clientWidth-58)
  b.innerHTML=line(at(index),T,at(index),B,ink,1,'stroke-dasharray="3 3"')+
    '<rect x="'+(bx-56)+'" y="7" width="112" height="23" rx="3" fill="#353a43"/>'+text(bx,23,s,'middle','tag')
}
function draw() {
  points=[]; timePlot=null
  if(!data) {
    orbit.classList.remove('drag')
    orbit.innerHTML='<span class="empty"></span>'
    orbit.firstChild.textContent=mode
    chart.replaceChildren()
    return
  }
  if(data.running){
    orbit.classList.remove('drag')
    series(orbit,data,'convergence')
  } else trajectory(data)
  series(chart,data,mode)
}
export function render(d,kind) { data=d;mode=kind;draw() }
export function camera(action){
  if(action==='xy'||action==='3d') xy=action==='xy'
  if(action==='zoom-in'||action==='zoom-out') zoom=clamp(zoom*(action==='zoom-in'?1.24:1/1.24),.3,50)
  else { zoom=1;yaw=-.22;pitch=.69;pan=[0,0] }
  for(const key of ['xy','3d'])
    document.querySelector('.toggle [data-action="'+key+'"]').setAttribute('aria-pressed',String((key==='xy')===xy))
  draw()
}
orbit.addEventListener('wheel',e=>{
  if(!points.length) return
  e.preventDefault()
  camera(e.deltaY<0?'zoom-in':'zoom-out')
},{passive:false})
orbit.addEventListener('pointerdown',e=>{
  if(!points.length || e.target.closest('button')) return
  orbit.setPointerCapture(e.pointerId)
  dragging=[e.clientX,e.clientY]
})
orbit.addEventListener('lostpointercapture',()=>dragging=null)
orbit.addEventListener('pointermove',e=>{
  if(!points.length) return
  if(dragging){
    const dx=e.clientX-dragging[0],dy=e.clientY-dragging[1]
    dragging=[e.clientX,e.clientY]
    if(xy||e.shiftKey) pan=[pan[0]+dx,pan[1]+dy]
    else { yaw+=dx*.009; pitch=clamp(pitch+dy*.009,-Math.PI,Math.PI) }
    trajectory(data)
  } else {
    const rect=orbit.getBoundingClientRect()
    let dist=24,index=-1
    points.forEach(([x,y],i)=>{
      const r=Math.hypot(e.clientX-rect.left-x,e.clientY-rect.top-y)
      if(r<dist) { dist=r; index=i }
    })
    highlight(index)
  }
})
chart.addEventListener('pointermove',e=>{
  if(!timePlot || !points.length) return
  const {L,w,mass}=timePlot
  const t=clamp((e.clientX-chart.getBoundingClientRect().left-L)/w,0,1)
  const knots=data.elapsed_s
  if(!knots) return highlight(Math[mass?'round':'floor'](t*(points.length-1)))
  const at=t*knots.at(-1)
  let i=knots.findLastIndex(v=>v<=at)
  if(mass && i+1<knots.length && at-knots[i]>knots[i+1]-at) i++
  highlight(i)
})
for(const el of [orbit,chart]) el.addEventListener('pointerleave',()=>highlight(-1))
const ro=new ResizeObserver(draw)
ro.observe(orbit); ro.observe(chart)
