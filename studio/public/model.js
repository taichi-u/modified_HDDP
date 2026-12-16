import {parse,stringify} from './toml/index.js'

function check(ok,message){
  if(!ok)throw new Error(message)
}
const positive=x=>Number.isFinite(x)&&x>0
const vector=(a,n)=>Array.isArray(a)&&a.length===n&&a.every(Number.isFinite)
const radius=x=>Math.hypot(x[0],x[1],x[2])

// Private edits stay in the browser. This integrates only the fixed-time
// forward guess in physical units. The optimizer runs separately in Julia.
export function build(files,edits={}){
  const [cfg,guess,h]=files.map(s=>parse(s.replace(/^\uFEFF/,''),{maxDepth:80}))
  const i=h.phase_index-1, stage=cfg.phase?.[i], p=guess.phase?.[i]
  check(Number.isInteger(h.phase_index)&&i>=0&&stage&&p&&cfg.phase.length===guess.phase.length&&!h.phase&&!h.link&&!h.solver?.algorithm,
    '単一の前進区間を指定した MSJL 入力を選んでください。phase_index を確認してください。')
  const local=stage.auxdata??={}, aux={...cfg.auxdata,...local}
  const solver=h.solver??={}, trust=h.trust_region??(solver.trust_region??={})
  const engine=local.engine??={}
  for(const [k,v] of Object.entries(edits)){
    if(k==='propagation'){
      for(const d of [cfg.dynamics,stage.dynamics])if(d?.propagation)d.propagation=v
      ;(h.dynamics??={}).propagation=v
    }else if(k==='Tmax'||k==='Isp')engine[k]=v
    else if(k==='state_node'||k==='tof_fwd')p[k]=v
    else if(k==='target_rv')h[k]=v
    else if(k==='Δ_ini'||k==='acceptance_rule')trust[k]=v
    else solver[k]=v
  }
  for(const k of ['history','diagnostics','trajectory','thrust'])delete h[k]
  const {Tmax,Isp}={...cfg.auxdata?.engine,...engine}
  const {lsf,msf,tsf}={...cfg.auxdata?.scaling,...local.scaling}
  const {g0,dm_eps=1e-7}=aux, mu=h.gm_km3_s2
  const native=(h.control_formulation??(aux.massflow_model==='physical_norm'?'cartesian':aux.control_formulation))==='magnitude_relaxed_direction'
  const propagation=h.dynamics?.propagation??stage.dynamics?.propagation??cfg.dynamics?.propagation??'continuous_thrust'
  const fields={
    state_node:p.state_node,target_rv:h.target_rv,Tmax,Isp,tof_fwd:p.tof_fwd,propagation,
    max_minor_iter:solver.max_minor_iter??300,tol_optimal:solver.tol_optimal??1e-10,
    tol_feasible:solver.tol_feasible??1e-10,Δ_ini:trust.Δ_ini??(native ? 0.2 : 0.1),
    record_policy:solver.record_policy??true,acceptance_rule:trust.acceptance_rule??(solver.recursive?.use_filter?'symmetric_filter':'symmetric')
  }
  check(['continuous_thrust','impulse_kepler','sundman'].includes(propagation)&&['symmetric','one_sided','symmetric_filter'].includes(fields.acceptance_rule),'伝播方式または採択規則に対応していません。')
  check(aux.id_center===h.center_id&&aux.ref_frame===h.target_frame&&['J2000','ECLIPJ2000'].includes(h.target_frame),'中心天体と慣性座標系を確認してください。')
  check(['2bp','two_body'].includes(stage.dynamics?.model?.toLowerCase())||
    (stage.dynamics?.model?.toLowerCase()==='nbp'&&stage.dynamics.nbp?.list_bodies?.length===1&&stage.dynamics.nbp.list_bodies[0]===h.center_id),'プレビューは二体問題専用です。')
  check(vector(p.state_node,7)&&radius(p.state_node)>0&&positive(p.state_node[6])&&vector(h.target_rv,6),'初期位置・速度・質量と終端目標を確認してください。')
  check([lsf,msf,tsf,mu,g0,Tmax,Isp,p.tof_fwd,fields.Δ_ini,fields.tol_optimal,fields.tol_feasible].every(positive)&&dm_eps>=0,'飛行時間・エンジン・スケール・許容値には正の数を入力してください。')
  check(Number.isInteger(fields.max_minor_iter)&&fields.max_minor_iter>=0&&fields.max_minor_iter<=100000,'最大反復回数は 0 から 100000 までの整数です。')
  const n=p.tau_fwd?.length-1
  check(n>=1&&n<=5000&&p.tau_fwd.every((v,j)=>Number.isFinite(v)&&Math.abs(v-j/n)<1e-9),'1〜5000 区間の等間隔グリッドが必要です。')
  const u=p.control_fwd,q=p.native_control_fwd,layout=p.physical_control_layout??'component_major'
  const matrix=Array.isArray(u)&&u.length===3&&u.every(a=>vector(a,n))
  check((matrix||vector(u,3*n))&&['column_major','component_major'].includes(layout),'control_fwd の長さと並びを確認してください。')
  if(q)check(native&&vector(q,4*n),'native_control_fwd を確認してください。')
  const states=[p.state_node],thrust=[],magnitudes=[],dt=p.tof_fwd/n
  const eps2=native?0:dm_eps*(1000*msf*lsf/tsf**2)**2
  const ve=1000*g0*Isp
  let budget=50000
  for(let j=0;j<n;j++){
    const f=[0,1,2].map(k=>matrix?u[k][j]:layout==='column_major'?u[3*j+k]:u[n*k+j])
    const norm=Math.hypot(...f)
    check(norm<=Tmax*(1+1e-12),'初期推力が最大推力を超えています。最大推力または入力ファイルを調整してください。')
    if(q)check(q[4*j]>=0&&q[4*j]<=1&&f.every((x,k)=>Math.abs(x-q[4*j]*Tmax*q[4*j+1+k])<=1e-10*Tmax),'推力率・方向と直交成分が一致しません。')
    const flow=q?q[4*j]*Tmax:Math.sqrt(norm**2+eps2)
    thrust.push(f)
    magnitudes.push(q?flow:norm)
    let x=states[j].slice()
    const impulse=propagation==='impulse_kepler'
    if(impulse){
      for(let k=0;k<3;k++)x[3+k]+=dt*f[k]/(1000*x[6])
      x[6]*=Math.exp(-dt*flow/(ve*x[6]))
    }
    const slope=y=>{
      const a=-mu/radius(y)**3, b=impulse?0:1/(1000*y[6])
      return [y[3],y[4],y[5],a*y[0]+b*f[0],a*y[1]+b*f[1],a*y[2]+b*f[2],impulse?0:-flow/ve]
    }
    // Sundman and continuous thrust use the same physical-time ODE here.
    for(let left=dt;left>0;){
      const step=Math.min(left,.0015*Math.sqrt(radius(x)**3/mu))
      check(--budget>=0&&positive(step),'この飛行時間と初期位置はブラウザの計算範囲を超えています。')
      const shift=(s,t)=>x.map((v,k)=>v+s[k]*t)
      const a=slope(x),b=slope(shift(a,step/2)),c=slope(shift(b,step/2)),d=slope(shift(c,step))
      x=x.map((v,k)=>v+step*(a[k]+2*b[k]+2*c[k]+d[k])/6)
      check(x.every(Number.isFinite)&&x[6]>0,'質量または軌道が計算範囲を超えました。')
      left-=step
    }
    states.push(x)
  }
  return {preview:{fields,frame:h.target_frame,center:h.center_id,phase:i+1,nodes:n+1,controls:native?4:3,
    custom_stop:!!(solver.optimality||solver.quality),states,thrust,magnitudes,approx:true},
    exportFiles:()=>[cfg,guess,h].map(v=>stringify(v))}
}
