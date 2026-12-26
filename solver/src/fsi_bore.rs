//! Passive input impedance as in HarmonicLab 8.5 (positive-real resonator bank).
//! No radiation model. Port variables: Pa and m^3/s.
use super::Result;
use std::f64::consts::PI;
#[derive(Clone,Copy)]
pub struct ModeSpec{pub f:f64,pub d:f64,pub k:f64}
struct Mode{w:f64,d:f64,k:f64,p:f64,q:f64,inv:f64}
pub struct Bore{dt:f64,resistance:f64,modes:Vec<Mode>,work:f64,loss:f64}
impl Bore{
    pub fn new(dt:f64,resistance:f64,spec:&[ModeSpec])->Result<Self>{
        if !dt.is_finite()||dt<=0.||!resistance.is_finite()||resistance<0.{return Err("invalid passive bore".into())}
        let mut modes=Vec::with_capacity(spec.len());let h=dt/2.;
        for a in spec{
            if [a.f,a.d,a.k].iter().any(|x|!x.is_finite()||*x<=0.){return Err("nonpassive mode".into())}
            let w=2.*PI*a.f;
            modes.push(Mode{w,d:a.d,k:a.k,p:0.,q:0.,inv:1./(1.+h*a.d+(h*w).powi(2))});
        }
        Ok(Self{dt,resistance,modes,work:0.,loss:0.})
    }
    // Midpoint pressure affine in the same-step flow. Non-mutating for a future
    // coupled interface solve, so repeated residual evaluations do not advance state.
    pub fn affine_port(&self)->(f64,f64){
        let h=self.dt/2.;let mut p=0.;let mut z=self.resistance;
        for a in &self.modes{p+=(a.p-h*a.w*a.q)*a.inv;z+=h*a.k*a.inv;}
        (p,z)
    }
    pub fn step(&mut self,u:f64)->Result<f64>{
        if !u.is_finite(){return Err("nonfinite bore flow".into())}
        let h=self.dt/2.;let mut p=self.resistance*u;let mut diss=self.resistance*u*u;
        for a in &mut self.modes{
            let v=(a.p-h*a.w*a.q+h*a.k*u)*a.inv;
            a.p=2.*v-a.p;a.q+=self.dt*a.w*v;p+=v;diss+=a.d*v*v/a.k;
        }
        self.work+=self.dt*p*u;self.loss+=self.dt*diss;
        if !p.is_finite()||!self.work.is_finite()||!self.loss.is_finite(){return Err("nonfinite bore state".into())}
        Ok(p)
    }
    pub fn energy(&self)->(f64,f64,f64,f64){
        let stored=self.modes.iter().map(|a|(a.p*a.p+a.q*a.q)/(2.*a.k)).sum::<f64>();
        (stored,self.work,self.loss,self.work-self.loss-stored)
    }
}
#[cfg(test)]
mod tests{
    use super::*;
    fn specs()->Vec<(String,f64,Vec<ModeSpec>)>{
        let mut rows=include_str!("../fixtures/harmoniclab85_bore.csv").lines();let mut result=Vec::new();
        while let Some(header)=rows.next(){
            let fields=header.split(',').collect::<Vec<_>>();
            let name=fields[0].to_string();let r=fields[1].parse().unwrap();let n:usize=fields[2].parse().unwrap();
            let spec=(0..n).map(|_|{let a=rows.next().unwrap().split(',').map(|x|x.parse::<f64>().unwrap()).collect::<Vec<_>>();
                ModeSpec{f:a[0],d:a[1],k:a[2]}}).collect();
            result.push((name,r,spec));
        }
        result
    }
    #[test]fn harmoniclab_passive_load_energy(){
        for (name,r,spec) in specs(){
            assert_eq!(spec.len(),if name=="full"{96}else{9});
            for rate in [96000.,192000.]{
                let mut b=Bore::new(1./rate,r,&spec).unwrap();
                for i in 0..12000{
                    let t=i as f64/rate;
                    let u=1e-4*((2.*PI*233.08188*t).sin()+0.2*(2.*PI*2330.8188*t).sin());
                    let (p,z)=b.affine_port();assert!(z>=0.);
                    let actual=b.step(u).unwrap();
                    assert!((actual-(p+z*u)).abs()<1e-9*(1.+actual.abs()));
                }
                let (stored,work,loss,residual)=b.energy();
                assert!(stored>=0.&&loss>=0.);
                assert!(residual.abs()<1e-10*(work.abs()+loss+stored).max(1e-20),"{name} {rate} {residual}");
            }
        }
    }
    #[test]fn rejects_nonpassive_parameters(){
        assert!(Bore::new(1e-5,-1.,&[]).is_err());
        assert!(Bore::new(1e-5,0.,&[ModeSpec{f:100.,d:1.,k:-1.}]).is_err());
    }
}
