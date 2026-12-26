//! Experimental fully spatial 3D compressible Navier-Stokes finite-volume kernel.
//! Periodic Cartesian verification domain only: not yet a moving lip/cut-cell solver.
//! Conservative state [rho,rho*u,rho*v,rho*w,total energy per volume] in SI.
//! First-order Rusanov inviscid flux is a robust baseline, potentially too diffusive
//! for low-Mach acoustic production. Do not use it to rank instrument designs.
use super::Result;
pub type State=[f64;5];
const GAMMA:f64=1.4;
const GAS_R:f64=287.05;
#[derive(Clone,Copy)]
pub struct Gas{pub mu:f64,pub pr:f64}
impl Default for Gas{fn default()->Self{Self{mu:1.8e-5,pr:0.71}}}
#[derive(Clone,Copy,Debug)]
pub struct Primitive{pub rho:f64,pub v:[f64;3],pub p:f64,pub temp:f64,pub c:f64}
impl Primitive{
    pub fn decode(q:State)->Result<Self>{
        if q.iter().any(|x|!x.is_finite())||q[0]<=0.{return Err("invalid fluid density or state".into())}
        let rho=q[0];let v=[q[1]/rho,q[2]/rho,q[3]/rho];
        let p=(GAMMA-1.)*(q[4]-0.5*rho*v.iter().map(|x|x*x).sum::<f64>());
        if !p.is_finite()||p<=0.{return Err("invalid fluid pressure".into())}
        Ok(Self{rho,v,p,temp:p/(rho*GAS_R),c:(GAMMA*p/rho).sqrt()})
    }
}
pub fn state(rho:f64,v:[f64;3],p:f64)->State{
    [rho,rho*v[0],rho*v[1],rho*v[2],p/(GAMMA-1.)+0.5*rho*v.iter().map(|x|x*x).sum::<f64>()]
}
fn euler(q:State,a:Primitive,k:usize)->State{
    let un=a.v[k];let mut f=q.map(|x|x*un);
    f[k+1]+=a.p;f[4]+=a.p*un;f
}
// Positive-direction normal; momentum and energy flux include all three velocities.
pub(super) fn rusanov(l:State,r:State,a:Primitive,b:Primitive,k:usize)->State{
    let fl=euler(l,a,k);let fr=euler(r,b,k);
    let s=(a.v[k].abs()+a.c).max(b.v[k].abs()+b.c);
    std::array::from_fn(|i|0.5*(fl[i]+fr[i])-0.5*s*(r[i]-l[i]))
}
// Experimental characteristic dissipation: Roe linearization, with a
// transonic entropy fix and Rusanov fallback for nonphysical averages.
// Acoustic eigenvalues are NOT reduced: preserve physical sound speed.
pub(super) fn roe(l:State,r:State,a:Primitive,b:Primitive,k:usize)->State{
    let x=a.rho.sqrt();let y=b.rho.sqrt();let inv=1./(x+y);
    let v:[f64;3]=std::array::from_fn(|j|(x*a.v[j]+y*b.v[j])*inv);
    let h=(x*(l[4]+a.p)/a.rho+y*(r[4]+b.p)/b.rho)*inv;
    let vv=v.iter().map(|z|z*z).sum::<f64>();
    let c2=(GAMMA-1.)*(h-0.5*vv);
    if !c2.is_finite()||c2<=0.{return rusanov(l,r,a,b,k)}
    let c=c2.sqrt();let un=v[k];let rho=x*y;
    let dp=b.p-a.p;let du=b.v[k]-a.v[k];
    let am=(dp-rho*c*du)/(2.*c2);let ap=(dp+rho*c*du)/(2.*c2);
    let ac=b.rho-a.rho-dp/c2;
    let entropy=|lambda:f64,la:f64,lb:f64|{
        let d=(lb-la).max(0.);
        if d>0.&&lambda.abs()<d{0.5*(lambda*lambda/d+d)}else{lambda.abs()}
    };
    let lm=entropy(un-c,a.v[k]-a.c,b.v[k]-b.c);
    let lp=entropy(un+c,a.v[k]+a.c,b.v[k]+b.c);
    let lc=un.abs();
    let mut diss=[0.;5];diss[0]=lm*am+lp*ap+lc*ac;
    for j in 0..3{
        let n=if j==k{1.}else{0.};
        diss[j+1]=lm*am*(v[j]-c*n)+lp*ap*(v[j]+c*n)+lc*ac*v[j]
            +if j!=k{lc*rho*(b.v[j]-a.v[j])}else{0.};
    }
    diss[4]=lm*am*(h-c*un)+lp*ap*(h+c*un)+lc*ac*0.5*vv+
        lc*rho*(0..3).filter(|&j|j!=k).map(|j|v[j]*(b.v[j]-a.v[j])).sum::<f64>();
    let fl=euler(l,a,k);let fr=euler(r,b,k);
    std::array::from_fn(|j|0.5*(fl[j]+fr[j]-diss[j]))
}
#[cfg(test)]
#[test]
fn roe_stationary_contact_and_shear(){
    for k in 0..3{
        let mut v=[2.,3.,4.];v[k]=0.;
        let mut w=v;w[(k+1)%3]+=5.;
        let l=state(1.2,v,101325.);let r=state(0.9,w,101325.);
        let f=roe(l,r,Primitive::decode(l).unwrap(),Primitive::decode(r).unwrap(),k);
        for j in 0..5{let expected=if j==k+1{101325.}else{0.};assert!((f[j]-expected).abs()<1e-9);}
        let q=state(1.2,[2.,3.,4.],101325.);let a=Primitive::decode(q).unwrap();
        assert_eq!(roe(q,q,a,a,k),euler(q,a,k));
    }
}
// grad[velocity component][spatial direction], plus full temperature gradient.
// Stokes hypothesis, constant dynamic viscosity and Fourier heat conduction.
// Return the viscous contribution to the *total outward conservative flux*.
pub(super) fn viscous_flux(v:[f64;3],grad:[[f64;3];3],temp_grad:[f64;3],k:usize,gas:Gas)->State{
    let div=grad[0][0]+grad[1][1]+grad[2][2];
    let tau:[f64;3]=std::array::from_fn(|j|gas.mu*(grad[j][k]+grad[k][j]-
        if j==k{2.*div/3.}else{0.}));
    let conductivity=gas.mu*(GAMMA*GAS_R/(GAMMA-1.))/gas.pr;
    [0.,-tau[0],-tau[1],-tau[2],-v.iter().zip(tau).map(|(x,y)|x*y).sum::<f64>()-conductivity*temp_grad[k]]
}
pub struct Grid{
    shape:[usize;3],h:[f64;3],gas:Gas,pub q:Vec<State>,
    neighbors:Vec<[[usize;2];3]>,
}
impl Grid{
    pub fn new(shape:[usize;3],h:[f64;3],gas:Gas,q:Vec<State>)->Result<Self>{
        if shape.iter().any(|&n|!(3..=512).contains(&n))||h.iter().any(|x|!x.is_finite()||*x<=0.)||
            !gas.mu.is_finite()||gas.mu<0.||!gas.pr.is_finite()||gas.pr<=0.{return Err("invalid 3D fluid grid".into())}
        let n=shape.iter().product::<usize>();
        if q.len()!=n{return Err("3D fluid state size mismatch".into())}
        for &x in &q{Primitive::decode(x)?;}
        let idx=|p:[usize;3]|(p[0]*shape[1]+p[1])*shape[2]+p[2];
        let mut neighbors=Vec::with_capacity(n);
        for i in 0..shape[0]{for j in 0..shape[1]{for k in 0..shape[2]{
            let p=[i,j,k];
            neighbors.push(std::array::from_fn(|a|{
                let mut l=p;let mut r=p;l[a]=(p[a]+shape[a]-1)%shape[a];r[a]=(p[a]+1)%shape[a];[idx(l),idx(r)]
            }));
        }}}
        Ok(Self{shape,h,gas,q,neighbors})
    }
    pub fn stable_dt(&self)->Result<f64>{
        let mut rate=0.0_f64;
        for &x in &self.q{
            let a=Primitive::decode(x)?;
            let wave=(0..3).map(|k|(a.v[k].abs()+a.c)/self.h[k]).sum::<f64>();
            let diffusivity=(4./3_f64).max(GAMMA/self.gas.pr)*self.gas.mu/a.rho;
            let diffusion=2.*diffusivity*self.h.iter().map(|x|1./(x*x)).sum::<f64>();
            rate=rate.max(wave+diffusion);
        }
        // Conservative explicit stability screening, not a positivity proof.
        Ok(0.3/rate)
    }
    pub fn totals(&self)->State{
        let volume=self.h.iter().product::<f64>();
        std::array::from_fn(|k|self.q.iter().map(|x|x[k]).sum::<f64>()*volume)
    }
    pub fn step(&mut self,dt:f64)->Result<()>{
        if !dt.is_finite()||dt<=0.||dt>self.stable_dt()?*(1.+1e-12){return Err("3D fluid CFL bound exceeded".into())}
        let n=self.q.len();
        let p=self.q.iter().copied().map(Primitive::decode).collect::<Result<Vec<_>>>()?;
        // A face-normal difference plus centered transverse gradients.
        // All three momentum equations receive transverse stress terms.
        let gradients=if self.gas.mu>0.{
            (0..n).map(|i|std::array::from_fn::<_,4,_>(|m|std::array::from_fn::<_,3,_>(|a|{
                let [l,r]=self.neighbors[i][a];let value=|j:usize|if m==3{p[j].temp}else{p[j].v[m]};
                (value(r)-value(l))/(2.*self.h[a])
            }))).collect::<Vec<_>>()
        }else{Vec::new()};
        let mut change=vec![[0.;5];n];
        for i in 0..n{for k in 0..3{
            let j=self.neighbors[i][k][1];let a=p[i];let b=p[j];
            let mut f=rusanov(self.q[i],self.q[j],a,b,k);
            if self.gas.mu>0.{
                let g:[[f64;3];3]=std::array::from_fn(|m|std::array::from_fn(|d|
                    if d==k{(b.v[m]-a.v[m])/self.h[d]}else{0.5*(gradients[i][m][d]+gradients[j][m][d])}));
                let tg:[f64;3]=std::array::from_fn(|d|if d==k{(b.temp-a.temp)/self.h[d]}
                    else{0.5*(gradients[i][3][d]+gradients[j][3][d])});
                let v=std::array::from_fn(|m|0.5*(a.v[m]+b.v[m]));
                let vf=viscous_flux(v,g,tg,k,self.gas);
                for m in 0..5{f[m]+=vf[m];}
            }
            // Each face computed once, equal/opposite conservative contributions.
            for m in 0..5{let d=dt/self.h[k]*f[m];change[i][m]-=d;change[j][m]+=d;}
        }}
        let next=self.q.iter().zip(change).map(|(q,d)|std::array::from_fn(|k|q[k]+d[k])).collect::<Vec<State>>();
        // No clamping of density/pressure; fail without committing an invalid step.
        for &q in &next{Primitive::decode(q)?;}
        self.q=next;Ok(())
    }
    pub fn shape(&self)->[usize;3]{self.shape}
}
#[cfg(test)]
mod tests{
    use super::*;
    #[test]fn uniform_3d_flow_and_cfl(){
        let q=state(1.2,[13.,-4.,7.],101325.);
        let mut g=Grid::new([4,5,6],[0.0001,0.00012,0.00015],Gas::default(),vec![q;120]).unwrap();
        assert_eq!(g.shape(),[4,5,6]);
        let dt=g.stable_dt().unwrap();assert!(g.step(dt*2.).is_err());
        for _ in 0..10{g.step(dt*0.5).unwrap();}
        for v in &g.q{for k in 0..5{assert!((v[k]-q[k]).abs()<1e-10*(1.+q[k].abs()));}}
    }
    #[test]fn transverse_stress_and_heat_flux(){
        let gas=Gas::default();
        let grad=[[0.,20.,0.],[30.,0.,0.],[0.,0.,0.]];
        let f=viscous_flux([0.,2.,0.],grad,[1000.,0.,0.],0,gas);
        assert_eq!(f[0],0.);assert!((f[2]+50.*gas.mu).abs()<1e-14);
        let conductivity=gas.mu*GAMMA*GAS_R/(GAMMA-1.)/gas.pr;
        assert!((f[4]+100.*gas.mu+1000.*conductivity).abs()<1e-12);
        let f2=viscous_flux([0.;3],grad,[0.;3],1,gas);
        assert!((f2[1]+50.*gas.mu).abs()<1e-14);
    }
    #[test]fn conservative_nonseparable_3d_perturbation(){
        let mut q=Vec::new();
        for i in 0..6{for j in 0..5{for k in 0..4{
            let x=i as f64*std::f64::consts::TAU/6.;
            let y=j as f64*std::f64::consts::TAU/5.;
            let z=k as f64*std::f64::consts::TAU/4.;
            q.push(state(1.2+0.01*(x+y+z).sin(),[4.+2.*(y+z).sin(),-3.+(z+x).cos(),2.+(x+y).sin()],
                101325.+200.*(x+y-z).cos()));
        }}}
        let mut g=Grid::new([6,5,4],[0.0001;3],Gas::default(),q.clone()).unwrap();
        let initial=g.totals();
        for _ in 0..40{let dt=g.stable_dt().unwrap()*0.75;g.step(dt).unwrap();}
        let end=g.totals();
        for k in 0..5{assert!((initial[k]-end[k]).abs()<1e-11*initial[k].abs().max(1e-12),"{k}: {} {}",initial[k],end[k]);}
        assert!(g.q.iter().zip(q).any(|(a,b)|(a[2]-b[2]).abs()>0.01));
    }
    #[test]fn rejects_invalid_density_pressure(){
        assert!(Primitive::decode([0.;5]).is_err());
        assert!(Primitive::decode([1.,10.,0.,0.,1.]).is_err());
    }
}
