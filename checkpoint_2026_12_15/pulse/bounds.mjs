// Standalone numerical and arithmetic cross-checks. Run with node bounds.mjs.
// The accompanying proofs state the analytic assumptions.
function check(q,why) { if(!q) throw Error(why) }
const {min,max,abs,exp,log,PI,cos,sin,sqrt}=Math
const lambda=.01, threshold=2.4e-6, c0=4.699510141165406/4.7
const X0=c0*c0*.16131144996996663, d0=c0**4*2.0445004155716714e-6
const trigger=m=>-Math.log1p(-2*(threshold*m**(4/3)-d0)/X0**2)/(2*lambda)
const delay=m=>4*threshold*m**(1/3)/(3*lambda*(X0**2-2*(threshold*m**(4/3)-d0)))
check(2*lambda*.00882*.01303<threshold*.99**(4/3),'loading')
check(abs(trigger(1)-.00137004739507)<1e-12,'activation')
check(abs(delay(1)-(trigger(1.00001)-trigger(.99999))/.00002)<1e-10,'clock slope')
check(delay(1.01)<.01251 && 1.014*.22*.01251*.01*48<.0014,'spacelike trigger')
// Central numerical trajectory. Even if the donor stopped receding at
// cutoff, round-trip travel from activation would exceed the available time.
const cutoffRadius=4.694680580530014 // tensor/PATHS.json
const minWall=4.699510141165406*(1-.017*.00312)
const earliest=2*(minWall-cutoffRadius)/(1+4.7**2)
const elapsed=.22*(.00312-.00137)
check(earliest>elapsed,'causal margin')
console.log({earliest,elapsed,activation:trigger(1),slope:delay(1)})
const a=4.7, r=.00051, h=.00102
check(12*a*a*(3*h+8*r)*3*r<.003,'Lipschitz penalty')
check(12*a*a*6*h*r<.00083,'count correction slope')
check((.55-3*6**2/220)/(12*a*a)>.00022,'all degree 6 profiles')
check((1.81-(3*12**2-.00083)/220)/(12*a*a)<-.00057,'degree 12 example')
for(let m=2;m<=128;++m){
  let sum=0
  for(let j=1;j<=m;j++){
    const v=1/(1-cos(PI*j/m))
    const cardinal=2*v/(j===m ? 2 : 1)
    check(cardinal>=.5,'endpoint derivative')
    sum+=v+cardinal
  }
  check(abs(sum-m*m)<1e-9*m*m,'Chebyshev identity')
}
console.log('Angular bounds passed')
const N=16384,K=4096,q=10/K**2,b=.01
check(8*(K-1)+1<=2*N-1,'frequency support')
check(.522<PI/6.006 && PI/5.994<.525,'frequency interval')
const lo=t=>t-t**3/6
check(2*lo(.522*b)/b*lo(.522*.394)>.2 && 2*.525**2*.416<.23,'envelope')
check(.99*(1-(1-2.3/6)**5)/(5*2.3/6)>.47,'lower area')
check(1.5*(.000443*.46/1.002-.14*q)/q**2>8.5e8 && 1.5*q/b**4<90,'necessary rate')
check(exp(6.006*2.001e-8*N)-1<.002,'frequency transport')
check(2.828*.966*.00065/4>.000443 && 2*2.83*(.008+.01631)<.14,'event bounds')
const drift=8*(138/.95**2+4*.00502/.95)+3*(4*1.7**3*.008+2*1.7**3*.0025*.2+1.7**2*.07)
check(drift<1230 && (8.5e8*.55/440-90-1230)/8.67>120000,'rate conversion')
check(1.7*1.4*50000<120000,'two proper rates')
check(2-cos(.522*.394)>1.02,'extrapolation point')
// Exact integer comparison using T_K - 1 > (1.22)^K/4.
check(998n*122n**16384n > 2000n*100n**16384n*(4n*4096n**2n)**4n*10n**1380n,'coefficient growth')
check(2*N*1.002**2<1e5,'Gram ratio')
const w=.00047
check(1/(K*.521)<w && ((K*.525*w)**2)/3<.341,'smooth filter scale')
check(.999*[1,-4,6,-4,1].reduce((s,t,i)=>s+t*.341**i/(2*i+1),0)>.66,'smooth area')
check(2e-6*.65*w-1.002*(.0004*2*w*w/3+5*8*w**3/15+(w/b)**8)>2.4e-10,'smooth integral')
check(4/5.994*(16*w/15+3.003*(w/b)**16)<.019**2 && exp(N*4.002e-8)<1.002,'coefficient norm')
check(sqrt(40000*(1-1e-8)/(6.006*((32767*.525)**2+1e4)))>.0047,'coupling')
check(2.4e-10*.0047/.021>5e-11 && 2.4e-10*.0047/1.002>1e-12,'pair discrepancies')
check(2.83*(.008+.01631)/219+8/.966**2*sqrt(101*N)*1e-12<.0004,'derivative allowance')
console.log('Moment bounds and conditioning checks passed')
