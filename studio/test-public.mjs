// Run from the repository root with node --test studio/test-public.mjs.
import test from 'node:test'
import {strict as assert} from 'node:assert'
import {readFileSync} from 'node:fs'
import {build} from './public/model.js'

const read=id=>JSON.parse(readFileSync(new URL('./public/examples/'+id+'.json',import.meta.url)))
const cases=read('index')
test('complete matrix of published samples',()=>{
  assert.equal(cases.length,27)
  assert.equal(new Set(cases.map(r=>r.id)).size,27)
})
for(const r of cases)test(r.id,()=>{
  const {preview,inputs,result,files}=read(r.id)
  assert.equal(r.id,[r.model,r.propagation,r.rule].join('-'))
  assert.equal(preview.fields.propagation,r.propagation)
  assert.equal(preview.fields.acceptance_rule,r.rule)
  assert.equal(result.diagnostics.status,r.status)
  assert.equal(result.diagnostics.method,'recursive_hddp')
  assert.equal(r.converged,['optimal','first_order_converged'].includes(r.status))
  if(r.model==='solar')assert.equal(preview.fields.Δ_ini,0.001)
  assert.equal(result.states.length,preview.nodes)
  for(const f of result.files)assert.ok(files[f]?.length)
  const approx=build(inputs)
  assert.deepEqual(build(approx.exportFiles()).preview.fields,preview.fields)
  for(const [i,state] of approx.preview.states.entries())for(const [j,value] of state.entries()){
    assert.ok(Math.abs(value-preview.states[i][j])<(j<3 ? .001 : 1e-7))
  }
  const edited=build(inputs,{Isp:2020,acceptance_rule:'one_sided',record_policy:false})
  const reloaded=build(edited.exportFiles()).preview
  assert.equal(reloaded.fields.Isp,2020)
  assert.equal(reloaded.fields.acceptance_rule,'one_sided')
  assert.equal(reloaded.fields.record_policy,false)
  assert.ok(reloaded.states.at(-1)[6]>preview.states.at(-1)[6])
  assert.throws(()=>build(inputs,{Tmax:.001}))
})
