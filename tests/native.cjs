const test=require('node:test'),assert=require('node:assert/strict')
const F=require('../field-lab/yee.js'),l=require('../studies/criteria.json')
const params=p=>({...F.base,...p})
const run=p=>F.run(params(p),l)
test('replay accepts historical presets and rejects conductive diagnostics',()=>{
  const replay=p=>require('node:child_process').spawnSync(process.execPath,['field-lab/run.cjs'],
    {input:JSON.stringify([p]),encoding:'utf8'})
  const {sigma,...preset}=F.base
  const ok=replay(preset)
  assert.equal(ok.status,0)
  assert.equal(JSON.parse(ok.stdout)[0].p.sigma,0)
  const lossy=replay({...preset,sigma:0.005})
  assert.notEqual(lossy.status,0)
  assert.match(lossy.stderr,/Replay requires sigma = 0/)
  assert.equal(lossy.stdout,'')
})
test('invalid meshes, CFL, NaN, units, wrong walls and resource guards',()=>{
  for(const p of [{S:1.01},{cells:1202},{cells:299},{f:NaN},{eps:0},{A:'1V'},{S:0},{mode:100},{kind:'cavity'},{cells:60}])
    assert.throws(()=>run(p))
})
test('matched impedance and identical medium',()=>{
  const r=run({eps:1})
  assert.equal(r.data.R,0)
  assert.ok(r.checks.every(c=>c.passed))
})
test('fine grid obeys both references and lossless power target',()=>{
  assert.ok(run({}).checks.every(c=>c.passed))
})
test('coarse mesh follows discrete theory but misses continuum',()=>{
  assert.deepEqual(run({cells:200}).checks.map(c=>c.passed),[false,false,false,true,true])
})
test('vacuum, slower dielectric and magnetic media',()=>{
  for(const eps of [1,2,4])assert.ok(run({kind:'wave',eps,mu:2,f:250}).checks[0].passed)
})
test('free mode, conducting walls and field reconstruction',()=>{
  const p=params({kind:'cavity',boundary:'PEC',cells:240})
  assert.ok(run(p).checks[0].passed)
  const g=F.grid(p)
  assert.ok(Math.max(...g.snapshot(0).H.map(Math.abs))<1e-12)
  for(let i=0;i<100;i++)g.step()
  assert.equal(g.E[0],0);assert.equal(g.E[240],0)
})
test('outgoing boundary reduces late electric norm',()=>{
  const energy=boundary=>{
    const g=F.grid(params({kind:'wave',eps:1,boundary}))
    for(let k=0;k<1500;k++)g.step()
    return g.E.reduce((a,b)=>a+b*b,0)
  }
  assert.ok(energy('Mur')<.01*energy('PEC'))
})
test('second-order regime and vanishing-error floor',()=>{
  assert.ok(F.sweep(F.base,l).passed)
  assert.equal(F.sweep(params({S:1}),l).passed,null)
})
test('Meep artifact matches source, shape, reference and fixed target',()=>{
  const r=require('../evidence/square.json')
  const hash=require('node:crypto').createHash('sha256').update(require('node:fs').readFileSync('field-lab/meep_square.py')).digest('hex')
  assert.equal(hash,r.source_sha256)
  assert.equal(l.squareRelative,r.tolerance)
  for(const v of r.runs){
    assert.equal(v.field.length,v.n)
    assert.ok(v.field.every(row=>row.length===v.n&&row.every(Number.isFinite)))
    assert.ok(Math.abs(v.frequency/Math.SQRT1_2-1)<l.squareRelative)
  }
})
test('virtual rectangular loop satisfies discrete Faraday law',()=>{
  const loop=require('../field-lab/loop.js')
  const g=F.grid(F.base),i=190,old=g.h[i],e=loop(g.E,i)
  g.step()
  const minusFluxRate=-(g.h[i]-old)/F.c*g.dx*.001/g.dt
  assert.ok(Math.abs(e.volts-minusFluxRate)<1e-14)
})
test('sigma=0 fields are bit-identical to the stored v1.0.0 fingerprints',()=>{
  const crypto=require('node:crypto'),fs=require('node:fs')
  const hash=a=>crypto.createHash('sha256').update(Buffer.from(a.buffer,a.byteOffset,a.length*8)).digest('hex')
  const want=Object.fromEntries(fs.readFileSync('tests/lossless.sha256','utf8').trim().split('\n').map(l=>l.split(' ')))
  const g=F.grid({...F.base,kind:'wave',cells:480,boundary:'PEC'})
  for(let i=0;i<777;i++)g.step()
  assert.equal(hash(g.E),want['wave480-E']);assert.equal(hash(g.h),want['wave480-h'])
  const g2=F.grid(F.base)
  for(let i=0;i<311;i++)g2.step()
  assert.equal(hash(g2.E),want['base-E']);assert.equal(hash(g2.h),want['base-h'])
  const g3=F.grid({...F.base,kind:'cavity',boundary:'PEC',cells:240})
  for(let i=0;i<555;i++)g3.step()
  assert.equal(hash(g3.E),want['cavity-E']);assert.equal(hash(g3.h),want['cavity-h'])
})
test('conductive decay matches SI epsilon0 known answers',()=>{
  // Independent of solver constants: x = sigma * dt_seconds / eps0 with eps0 = 8.8541878188e-12 F/m.
  // Reference value: sigma=0.01 S/m, eps_r=1, 240 cells over 10 m, S=0.8 -> 0.88198805.
  const g=F.grid(params({kind:'wave',eps:1,mu:1,boundary:'PEC',cells:240,sigma:0.01}))
  const want=Math.exp(-0.01*g.dt*1e-9/8.8541878188e-12)
  assert.ok(Math.abs(want-0.88198805)<5e-7)
  g.E.fill(1);g.h.fill(0);g.step()
  for(let i=1;i<g.E.length-1;i++)assert.ok(Math.abs(g.E[i]/want-1)<1e-8)
  // Compound 200 steps in a wall-synced curl-free state: E must reach exp(-gamma t).
  const m=200
  for(let k=1;k<m;k++){g.E[0]=g.E[g.E.length-1]=g.E[1];g.step()}
  const wm=Math.exp(-m*0.01*g.dt*1e-9/8.8541878188e-12)
  assert.ok(wm>0)
  for(let i=1;i<g.E.length-1;i++)assert.ok(Math.abs(g.E[i]/wm-1)<1e-6)
})
test('extremely small positive sigma keeps the lossless update bit-for-bit',()=>{
  // x ~ 1.5e-300: exp(-x) rounds to exactly 1 and -expm1(-x)/x is exactly 1, so the
  // conductive branch must reproduce the lossless stencil bit-for-bit (x -> 0 limit).
  const a=F.grid(F.base),b=F.grid({...F.base,sigma:1e-300})
  for(let k=0;k<50;k++){a.step();b.step()}
  assert.deepEqual(b.E,a.E);assert.deepEqual(b.h,a.h)
})
test('tiny conductivity perturbs the lossless field continuously',()=>{
  const field=sigma=>{const g=F.grid(params({kind:'wave',cells:240,boundary:'PEC',sigma}))
    for(let k=0;k<400;k++)g.step()
    return g.E}
  const e0=field(0),e1=field(1e-9)
  let max=0
  for(let i=0;i<e0.length;i++)max=Math.max(max,Math.abs(e1[i]-e0[i]))
  assert.ok(max>0&&max<1e-3)
})
test('conductivity controls reject invalid sigma and order the dissipation',()=>{
  for(const sigma of [-1,1e9+1,NaN,Infinity,'1',null])assert.throws(()=>F.grid(params({sigma})))
  const energy=sigma=>{const g=F.grid(params({kind:'wave',cells:240,boundary:'PEC',sigma}))
    for(let k=0;k<300;k++)g.step()
    return g.E.reduce((a,b)=>a+b*b,0)}
  const [e0,e1,e2]=[energy(0),energy(1e-3),energy(1e-2)]
  assert.ok(e2<e1&&e1<e0)
})
test('conducting pulse attenuation and phase speed match the SI complex propagation constant',()=>{
  // Independent SI analytics: Gamma = sqrt(j w mu (sigma + j w eps)) = alpha + j beta.
  // Attenuation from ln(U_lossy/U_lossless) energy ratio (slope -2 alpha v_g), v_g from the E^2
  // centroid, beta from the log-spectrum vertex of the profile (Gaussian packet -> parabolic
  // log-spectrum). Measured errors ~0.8% at ppw ~ 24; tolerances leave generous margin.
  const E0=8.8541878188e-12,M0=1.25663706127e-6,f=300,eps=4,mu=1,sigma=0.01,cells=480
  const w=2*Math.PI*f*1e6,ep=E0*eps,mu0=M0*mu,re=-w*w*mu0*ep,im=w*mu0*sigma,mag=Math.hypot(re,im)
  const alphaAn=Math.sqrt((mag+re)/2),betaAn=Math.sqrt((mag-re)/2),vphAn=w/betaAn/1e9
  const base={kind:'wave',cells,S:0.8,eps,mu,A:1,f,x:3,boundary:'PEC',mode:4}
  const g=F.grid({...base,sigma}),r=F.grid({...base,sigma:0}),n=Math.round(12/g.dt)
  const U=gr=>gr.dx*gr.E.reduce((a,b)=>a+b*b,0)
  const ts=[],ls=[],cs=[]
  let lam=null
  for(let k=0;k<=n;k++){
    if(k%4===0&&k*g.dt>0.5){ts.push(k*g.dt);ls.push(Math.log(U(g)/U(r)));cs.push(F.centroid(g.E,g.dx))}
    if(Math.abs(k*g.dt-8)<g.dt/2)lam=Array.from(g.E)
    if(k<n){g.step();r.step()}
  }
  const N=ts.length,sx=ts.reduce((a,b)=>a+b,0)
  const slope=(x,y)=>{const sy=y.reduce((a,b)=>a+b,0),sxx=x.reduce((a,b)=>a+b*b,0),sxy=x.reduce((a,b,i)=>a+b*y[i],0);return (N*sxy-sx*sy)/(N*sxx-sx*sx)}
  const alpha=-slope(ts,ls)/(2*slope(ts,cs))
  const dx=10/cells,Np=cells+1,X=[]
  for(let b=1;b<=Np/2;b++){let re=0,im=0;for(let i=0;i<Np;i++){const a=-2*Math.PI*b*i/Np;re+=lam[i]*Math.cos(a);im+=lam[i]*Math.sin(a)}X.push(Math.hypot(re,im))}
  const g0=Math.round(2*Math.PI*(f/1000)*Math.sqrt(eps*mu)/F.c*Np*dx/(2*Math.PI))-1
  let m0=g0;for(let j=g0-4;j<=g0+4;j++)if(X[j]>X[m0])m0=j
  const y=j=>Math.log(X[j]),vx=0.5*(y(m0-1)-y(m0+1))/(y(m0-1)-2*y(m0)+y(m0+1))
  const vph=f/1000*Np*dx/(m0+vx+1)
  assert.ok(Math.abs(alpha/alphaAn-1)<0.03)
  assert.ok(Math.abs(vph/vphAn-1)<0.025)
})
