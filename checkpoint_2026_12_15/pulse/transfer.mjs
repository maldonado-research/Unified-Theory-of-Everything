// Reproduce with node transfer.mjs. No package dependencies.
// The central guarded row in checkpoint_2026_12_12/autonomous/AUTONOMOUS.json.
const initial = {
  "a": 4.699510141165406,
  "H": -0.01344038495171223,
  "mu": 9.39599058433817,
  "x": 0.16131144996996663,
  "D": 0.0000020445004155716714,
  "rho": 6.233195525438732e-7
}
const mu = initial.mu, c0 = initial.a/4.7
const X0 = c0*c0*initial.x, d0 = c0**4*initial.D, r0 = c0**4*initial.rho
const gate = 2.4e-6, rise = 2e-7, W = .00004, crest = .0012, width = .00003
const Vb = .01272, mass2 = .0025
const horizon = Math.sqrt((Math.sqrt(1+4*mu)-1)/2)
const b0 = Math.sqrt(1+horizon*horizon)
const {abs, sin, cos, sqrt, PI, min, max} = Math
function requireTrue(q, message) { if (!q) throw Error(message) }
function tortoise(r) {
  return -(horizon*Math.atanh(horizon/r)+b0*Math.atan(b0/r))/(horizon**2+b0**2)
}
// Solve for the radius as a function of inward tortoise distance by RK4.
// Cubic Hermite interpolation uses dr/d(distance) = -f.
function radial() {
  const f = r => -(1+r*r-mu/(r*r)), h = 1/4096, radius = [4.7]
  const offset = tortoise(4.7)
  for (let i=0; i<2304; ++i) {
    const r=radius[i], a=f(r), b=f(r+h*a/2), c=f(r+h*b/2), d=f(r+h*c)
    const y = r+h*(a+2*b+2*c+d)/6
    requireTrue(abs(tortoise(y)-offset+(i+1)*h)<1e-11,'inverse radial map')
    radius.push(y)
  }
  return distance => {
    const i=Math.floor(distance/h), z=distance/h-i
    const a=radius[i], b=radius[i+1]
    return a+(b-a)*z*z*(3-2*z)+h*z*(1-z)*((1-z)*f(a)-z*f(b))
  }
}
const radius=radial()

// Chebyshev points in increasing order, differentiation by barycentric weights,
// integration by the cosine expansion of each cardinal polynomial.
function grid(n) {
  const z=[], weights=[], D=[], I=[]
  for (let i=0;i<=n;i++) {
    z.push((1-cos(i*PI/n))/2)
    weights.push((-1)**i*(i===0||i===n ? .5:1))
  }
  for (let i=0;i<=n;i++) {
    const d=[], integral=[], x=2*z[i]-1, poly=[1,x]
    for(let k=2;k<=n+1;k++) poly.push(2*x*poly[k-1]-poly[k-2])
    for(let j=0;j<=n;j++) {
      d.push(i===j?0:weights[j]/(weights[i]*(z[i]-z[j])))
      let value=z[i]/2
      for(let k=1;k<=n;k++) {
        const area = k===1 ? (x*x-1)/4 :
          ((poly[k+1]-(-1)**(k+1))/(k+1)-(poly[k-1]-(-1)**(k-1))/(k-1))/4
        value+=cos(k*(n-j)*PI/n)*area*(k===n ? .5:1)
      }
      integral.push(value*2*abs(weights[j])/n)
    }
    d[i]=-d.reduce((s,v)=>s+v,0)
    D.push(d)
    I.push(integral)
    const test = row => row.reduce((s,v,j)=>s+v*z[j]**4,0)
    requireTrue(abs(test(d)-4*z[i]**3)<1e-10 && abs(test(integral)-z[i]**5/5)<1e-12,'polynomial test')
  }
  return {z,D,I}
}
function wavePotential(r,m) {
  const x=mu/r**2, q=m+6*x
  const Q=((2160*x*x-432*m*x-4*m*m)*r*r+1296*x**3+12*(52*m-12)*x*x
           -36*(12-m)*m*x+16*m**3+60*m*m)
  return (1+r*r-x)*Q/(16*r*r*q*q)
}
function scalar(phi,phase) {
  if (phase===0) {
    const v=phi/crest
    return [Vb*v*v*(3-2*v),6*Vb*v*(1-v)/crest,6*Vb*(1-2*v)/crest**2,1,0]
  }
  if (phase===1) {
    const v=(phi-crest)/width, pp=v*v*(3-2*v)
    const s=Math.sqrt(2*Vb/mass2)-width*v**3*(1-v/2), g=sqrt(1+7*v)
    return [mass2*s*s/2,-mass2*s*pp,mass2*(pp**2-6*s*v*(1-v)/width),g,3.5/(width*g)]
  }
  const d=phi-crest-width/2-sqrt(2*Vb/mass2)
  return [mass2*d*d/2,mass2*d,mass2,sqrt(8),0]
}
function couplings(phi,d) {
  const q=min(1,max(0,phi/W)), v=max(0,(q-.04)/.96), y=min(1,max(0,(d-gate)/rise))
  const trigger=y*y*(3-2*y), s=(1-q)**2*(1+2*q)
  return [30*.161/(.96*W)*v*v*(1-v)**2+50*trigger*s,
          60*.161/(.96*W)**2*v*(1-v)*(1-2*v)-300*trigger*q*(1-q)/W,
          300*y*(1-y)*s/rise]
}
function equations(ell,n,span) {
  const {z,D,I}=grid(n), lambda=ell*(ell+2), m=lambda-3
  const Uend=span-tortoise(initial.a)
  return (y,phase,observe=false)=>{
    const [a,H,phi,u,X,d,Z,E,T,Y,normal,chi,s,de,mom,N,dz,dx,dd,dE,clock]=y
    const c=a/4.7, [V,Vp,Vpp,g,gp]=scalar(phi,phase), [B,Bphi,Bd]=couplings(phi,d)
    const F=(X*B-g*Z)/c**4, R=(X*X/2+d+r0+E)/c**4
    const e=R+V+u*u/2, hm=4*R/3, h=hm+u*u, beta=-(1+e)
    const frac=mu/a**2, f=1+a*a-frac, Hd=(1-2*frac)/a**2+3*beta*h
    const q=m+6*frac, wave=a**1.5*q, L=1/(2*a*q), G=1.5-12*frac/q
    const D0=q/(3*a*a)-1-frac/(a*a), U0=2*((G-1)*D0+(2*m-q+12*frac)/(3*a*a))
    const K=lambda/a**2, J=mom-u*chi, Ud=1/(a*(-beta+H)), Vd=1/(a*(-beta-H))
    const x=tortoise(a), length=Uend-T+x
    const w=2*wave*Ud*y[21]-normal+G*(beta+H)*Y, shift=-L*w
    const A=L*(-(D0+U0)*Y/2+(3*h+(.5-G)*beta)*normal+H*w)
    const psi=-L*(D0*Y+beta*normal)
    const psi_t=H*Y/(6*a**3)+3*beta*J+K*shift/3-H*A
    const r=de-u*s-Vp*chi, dp=u*s-Vp*chi+r/3, dN=3*psi_t+K*(mom/hm-shift)
    const dB=Bphi*chi+Bd*dd, dF=4*F*N/3+(B*dx+X*dB-g*dz-gp*chi*Z)/c**4
    const dchi=s+u*A, Rdot=-4*H*R-u*F
    if(observe) {
      const theta=-psi_t-H*A-K*(mom/hm-shift)/3, dt=-theta/Hd
      const pdot=u*(F-2*Vp-3*H*u)+Rdot/3
      const ap=(-r/3+F*chi+(u*F-Rdot/3)*mom/hm)/hm
      const accel=(-beta-3*h)*de+3*beta*(dp+pdot*dt)+2*m*psi/(3*a*a)-K*ap/3
      return {theta,energy:de,pressure:dp+pdot*dt,material:(r+Rdot*dt)/R,
              shift:dt+clock,accel,field:chi+u*dt,delta:de-3*H*J,
              exitShift:clock-chi/u,exitMaterial:(r-Rdot*chi/u)/R,
              junction:normal-beta*Y+6*a**3*(de-3*H*J),
              matter:r-hm*N-(X*dx+dd-4*r0/3+dE)/c**4,
              friedmann:H*H-e*(2+e)+(1-frac)/a**2}
    }
    const out=[a*H,Hd,u,F-Vp-3*H*u,-.01*X-B*u,.01*X*X,100*(g*u-Z/c),
               g*Z*u,-a*beta/f,w,beta*w-6*a*q*J,dchi,
               -3*H*s-(K+Vpp)*chi+3*u*psi_t+A*(F-Vp)+dF-u*K*shift,
               -3*H*(de+dp)+3*h*psi_t+K*(J-h*shift),
               -3*H*mom-r/3-hm*A+F*chi,dN,
               100*(g*dchi+gp*chi*u-(dz+Z*(A+N/3))/c),
               -.01*(dx+A*X)-B*dchi-u*dB,.01*(2*X*dx+A*X*X),(gp*chi*Z+g*dz)*u+g*Z*dchi,A]
    for(let i=0;i<=n;i++) {
      let grad=0,area=0
      for(let j=0;j<=n;j++) {
        grad+=D[i][j]*y[21+j]
        area+=I[i][j]*y[21+j]
      }
      const rad=radius(tortoise(4.7)-x+length*z[i]/2)
      out.push(Ud*(1-z[i])/length*grad-.25*Vd*wavePotential(rad,m)*(Y/wave+length*area))
    }
    return out
  }
}

// Classical RK4. The switches end steps. Root finding re-integrates each
// shortened step on the correct side of a join in V'' or g'.
function rk4(y,dt,rhs,phase) {
  const advance=(v,f)=>y.map((a,i)=>a+f*v[i])
  const a=rhs(y,phase), b=rhs(advance(a,.5*dt),phase)
  const c=rhs(advance(b,.5*dt),phase), d=rhs(advance(c,dt),phase)
  return y.map((e,i)=>e+dt/6*(a[i]+2*(b[i]+c[i])+d[i]))
}
function run(ell,n,refine,span) {
  const rhs=equations(ell,n,span)
  let t=0, y=[initial.a,initial.H,0,0,X0,d0,0,0,0,0,0,0,0,0,0,1,0,-2*X0/3,-4*d0/3,0,0,
              ...Array(n+1).fill(0)]
  let exit,turn,err=[0,0,0],joins=[]
  for(const [index,goal,step,phase] of [
    [5,gate,.0001,0],[5,gate+rise,.000004,0],[2,.04*W,.000001,0],
    [2,W,.0000004,0],[2,crest,.00002,0],[2,crest+width,.000006,1],[1,0,.002,2]
  ]) {
    let done=false
    while(!done) {
      let dt=step/refine, next=rk4(y,dt,rhs,phase)
      if(next[index]>=goal) {
        let lo=0,hi=dt
        for(let i=0;i<43;i++) {
          dt=(lo+hi)/2
          next=rk4(y,dt,rhs,phase)
          if(next[index]<goal) lo=dt
          else hi=dt
        }
        done=true
      }
      y=next
      t+=dt
      requireTrue(t<3.3 && Number.isFinite(y[0]),'invalid trajectory')
      if(done || y[2]>0) {
        const o=rhs(y,phase,true)
        err=[o.junction,o.matter,o.friedmann].map((v,i)=>max(err[i],abs(v)))
        if(done && goal===W) exit=o
        if(done && index===1) turn=o
      }
    }
    joins.push(t)
  }
  return {ell,joins,early:exit.delta,release:exit.exitMaterial,
          energy:turn.energy,material:turn.material,shift:turn.shift,accel:turn.accel,err}
}

// Reference values from a separate DOP853 integration, with 40 spatial
// intervals, relative tolerance 1e-12 and an extended radial span of 0.97.
const reference = [
  [2,6.155461904e-9, 21.52360408, -.00012984112355, -.43505258446,.67324857471,-.023275092792],
  [12,1.365530669e-7,21.50852726,.00096932991523,.84950273149,-87.832435778,1.7107517834],
  [20,3.582282249e-7,21.48289675,-.0019611879358,-.82024329044,220.73217188,-8.8228170571],
  [48,1.955564653e-6,21.29820941,-.0020042052381,-161.01797699,-7801.7737367,-50.889953379]
]
for(const [ell,...ref] of reference) {
  for(const [n,refine,span] of [[14,1,.9],[24,2,.94]]) {
    const row=run(ell,n,refine,span)
    const diff=['early','release','energy','material','shift','accel'].map((k,i)=>abs(row[k]/ref[i]-1))
    console.log(JSON.stringify({n,refine,span,...row,diff}))
    requireTrue(max(...diff)<(refine===1 ? 1e-4 : 1e-6),'response mismatch')
    requireTrue(max(...row.err)<1e-8,'constraint drift')
    requireTrue(abs(row.joins[6]-3.19634332449)<5e-7,'turn')
  }
}
