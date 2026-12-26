//! Experimental SI pressure/volume-flow acoustic model on the existing 3D cut-cell graph.
//! Separate from the legacy nonlinear pressure recurrence; not calibrated to a real trumpet.
#[path="acoustic_fast.rs"]
mod acoustic_fast;
#[path="modal.rs"]
pub mod modal;
use super::{geometry::{self,Kind,AcousticMeta},Mesh,Result,C};
use std::{f64::consts::PI,fs,io::{Write,BufWriter}};
const RHO:f64=1.177;
const NU:f64=1.57e-5;
const PR:f64=0.708;
const GAMMA:f64=1.403;
const POLES:usize=12;
const BETA:f64=(GAMMA+1.)/2.;
const NL:f64=BETA/(RHO*C*C);
// Westervelt lossless pressure variable q=p-beta*p^2/(rho*c^2).
// Limit local inverse derivative to 1.5, inside the nominal 0.8 CFL margin.
fn pressure(q:f64,nonlinear:bool)->Result<f64>{
    if !nonlinear{return Ok(q)}
    let rad=1.-4.*NL*q;
    if !rad.is_finite()||rad<4./9.{return Err("weak nonlinear CFL/amplitude guard exceeded".into())}
    Ok(2.*q/(1.+rad.sqrt()))
}
fn nonlinear_flow(lip:&Lip,mouth:f64,old:f64,q:&[f64],gain:&[f64],source:&[(usize,f64)])->Result<f64>{
    nonlinear_flow_impl(lip,mouth,old,q,gain,source,false)
}
fn nonlinear_flow_impl(lip:&Lip,mouth:f64,old:f64,q:&[f64],gain:&[f64],source:&[(usize,f64)],newton:bool)->Result<f64>{
    let free=source.iter().map(|&(i,w)|pressure(q[i],true).map(|p|w*p)).sum::<Result<f64>>()?;
    let delta=mouth-0.5*(old+free);
    let k=lip.width*lip.opening().max(0.)*(2./RHO).sqrt();
    if k==0.||delta==0.{return Ok(0.)}
    // Monotone implicit midpoint pressure/flow equation; bracket in flow magnitude.
    // Restrict positive injection to the valid low-pressure branch, not a clipped solution.
    let sign=delta.signum();let mut lo=0.;let mut hi=k*delta.abs().sqrt();
    if sign>0.{
        let maxq=(1.-4./9.)/(4.*NL);
        for &(i,w) in source{hi=hi.min((maxq-q[i])/(gain[i]*w)*0.999999);}
    }
    if hi<=0.||!hi.is_finite(){return Err("nonlinear source outside amplitude guard".into())}
    let residual=|u:f64|->Result<f64>{
        let after=source.iter().map(|&(i,w)|pressure(q[i]+gain[i]*w*sign*u,true).map(|p|w*p)).sum::<Result<f64>>()?;
        Ok(u*u/(k*k)-sign*(mouth-0.5*(old+after)))
    };
    if residual(hi)?<0.{return Err("nonlinear source root outside amplitude guard".into())}
    if newton{
        // Same monotone Bernoulli equation and physical domain as bisection.
        // Analytic derivative of the inverse pressure map: dp/dq=1/sqrt(1-4NLq).
        // Scale the convergence tolerance by pressure, not an arbitrary flow cutoff.
        let bound=hi;let kk=k*k;
        let mut u=hi;
        for _ in 0..12{
            let mut after=0.;let mut slope=0.;
            for &(i,w) in source{
                let qi=q[i]+gain[i]*w*sign*u;
                let rad=1.-4.*NL*qi;
                if !rad.is_finite()||rad<4./9.{return Err("nonlinear Newton amplitude guard exceeded".into())}
                let root=rad.sqrt();
                after+=w*(2.*qi/(1.+root));
                slope+=gain[i]*w*w/root;
            }
            let value=u*u/kk-sign*(mouth-0.5*(old+after));
            let derivative=2.*u/kk+0.5*slope;
            // Smaller than the original 40-step bisection's nominal flow error.
            if value.abs()/derivative<=bound*2e-14{return Ok(sign*u)}
            if value>0.{hi=u}else{lo=u}
            let proposal=u-value/derivative;
            u=if proposal.is_finite()&&proposal>lo&&proposal<hi{proposal}else{0.5*(lo+hi)};
        }
        // A difficult case remains bracketed; do not accept a nonconverged iterate.
    }
    for _ in 0..40{let mid=0.5*(lo+hi);if residual(mid)?>0.{hi=mid}else{lo=mid}}
    Ok(sign*0.5*(lo+hi))
}

#[derive(Clone,Copy)]
struct Pole{theta:f64,w:f64}
fn poles()->[Pole;POLES]{
    // sqrt(s) = (1/pi) integral s/(s+theta) theta^(-1/2) dtheta.
    // Positive log-bin quadrature, broad band. Accuracy measured separately.
    let lo=2.*PI*1.;let hi=2.*PI*200_000.;
    std::array::from_fn(|i|{
        let a=lo*(hi/lo).powf(i as f64/POLES as f64);
        let b=lo*(hi/lo).powf((i+1) as f64/POLES as f64);
        Pole{theta:(a*b).sqrt(),w:2./PI*(b.sqrt()-a.sqrt())}
    })
}
#[derive(Clone)]
struct Relax{r:[f64;POLES],c:[f64;POLES],dk:f64,coef:[f64;POLES],den:f64,active:bool}
impl Relax{
    fn new(k:f64,dt:f64,p:&[Pole;POLES])->Self{
        let r=p.map(|p|dt*p.theta/(1.+dt*p.theta));
        // coef_i = (dt*k)*c_i with c_i shared by all cells and edges, so the SIMD kernel can
        // rebuild coef bit-for-bit from one value per lane instead of loading twelve.
        let c=p.map(|p|p.w/(1.+dt*p.theta));let dk=dt*k;
        let coef=std::array::from_fn(|i|dk*c[i]);
        Self{r,c,dk,coef,den:1./(1.+coef.iter().sum::<f64>()),active:k>0.}
    }
    // Backward Euler of x'=-k sum w(x-z), z'=theta(x-z).
    // Positive coefficients imply passive dissipative relaxation.
    fn apply(&self,x:f64,z:&mut[f64;POLES])->f64{
        if !self.active{return x}
        let y=(x+self.coef.iter().zip(z.iter()).map(|(a,b)|a*b).sum::<f64>())*self.den;
        for i in 0..POLES{z[i]+=self.r[i]*(y-z[i]);}
        y
    }
}
/// Lip opening width in m: 7 mm (trumpet) unless TRUMPETFORGE_LIP_WIDTH_M says otherwise (trombone 12 mm, Velut et al. 2016). Read once.
fn lip_width()->f64{static W:std::sync::OnceLock<f64>=std::sync::OnceLock::new();
    *W.get_or_init(||std::env::var("TRUMPETFORGE_LIP_WIDTH_M").ok().and_then(|v|v.parse::<f64>().ok()).filter(|v|(0.002..=0.03).contains(v)).unwrap_or(0.007))}
#[derive(Clone,Copy,Debug)]
struct LipProfile{q:f64,mass:f64,gap:f64,axial_ratio:f64,cross:f64,sweep:f64,zopen:f64}
impl LipProfile{
    fn legacy()->Self{Self{q:5.,mass:1.5,gap:0.0001,axial_ratio:1.6,cross:0.,sweep:0.,zopen:0.}}
    fn from_env()->Result<Self>{
        let Some(raw)=std::env::var_os("TRUMPETFORGE_LIP_PROFILE")else{return Ok(Self::legacy())};
        let raw=raw.to_str().ok_or("invalid lip profile")?;
        let p=raw.split(',').map(str::parse::<f64>).collect::<std::result::Result<Vec<_>,_>>()?;
        if !(p.len()==6||p.len()==7)||p.iter().any(|x|!x.is_finite())||!(0.3..=30.).contains(&p[0])||
            !(0.05..=10.).contains(&p[1])||!(0.000025..=0.0006).contains(&p[2])||
            !(0.7..=2.5).contains(&p[3])||p[4].abs()>0.5||!(0.0..=0.00003).contains(&p[5]){
            return Err("invalid lip profile q,mass_area,gap_m,axial_ratio,cross,sweep_area_m2[,z_open]".into())
        }
        let zopen=p.get(6).copied().unwrap_or(0.);
        if !(0.0..=3.).contains(&zopen){return Err("z_open must be 0..3".into())}
        Ok(Self{q:p[0],mass:p[1],gap:p[2],axial_ratio:p[3],cross:p[4],sweep:p[5],zopen})
    }
}
#[derive(Clone,Copy)]
struct Lip{y:f64,v:f64,h0:f64,w:f64,q:f64,mass_area:f64,width:f64,axial:f64,axial_v:f64,profile:LipProfile}
impl Lip{
    fn new(hz:f64)->Self{Self::with_profile(hz,LipProfile::legacy())}
    fn with_profile(hz:f64,profile:LipProfile)->Self{
        Self{y:profile.gap,v:0.,h0:profile.gap,w:2.*PI*hz,q:profile.q,mass_area:profile.mass,width:lip_width(),
            axial:0.,axial_v:0.,profile}
    }
    // Trapezoidal damped oscillator with explicit pressure force and contact penalty.
    // One outward-striking DOF, not a model of all trumpet registers.
    fn step(&mut self,dp:f64,dt:f64){
        let k=self.w*self.w;let r=self.w/self.q;
        let coupling=self.profile.cross*k*self.profile.axial_ratio;
        let f=dp/self.mass_area-10.*k*self.y.min(0.)-coupling*self.axial;
        // Exploratory two-mode symmetric elastic coupling. Axial displacement
        // is a reduced mechanical coordinate, not resolved lip tissue.
        if self.profile.cross!=0.||self.profile.sweep!=0.||self.profile.zopen!=0.{
            let ka=k*self.profile.axial_ratio.powi(2);let ra=ka.sqrt()/self.q;
            let fa=0.35*dp/self.mass_area-coupling*(self.y-self.h0);
            let vn=((1.-dt*ra/2.-dt*dt*ka/4.)*self.axial_v+dt*(fa-ka*self.axial))/(1.+dt*ra/2.+dt*dt*ka/4.);
            self.axial+=dt*(self.axial_v+vn)/2.;self.axial_v=vn;
        }
        let vn=((1.-dt*r/2.-dt*dt*k/4.)*self.v+dt*(f-k*(self.y-self.h0)))/(1.+dt*r/2.+dt*dt*k/4.);
        self.y+=dt*(self.v+vn)/2.;self.v=vn;
    }
    /// Aperture height. With z_open>0 the second (axial, compressive) mode, driven
    /// by the same pressure difference, narrows the aperture: an inward-striking
    /// component above the outward-swinging mode (Boutin et al. 2015, 2020 phase data).
    #[inline]fn opening(&self)->f64{if self.profile.zopen==0.{self.y}else{self.y-self.profile.zopen*self.axial}}
    fn flow(&self,delta:f64,b:f64)->f64{
        // U = width*max(y,0)*sign(dp)*sqrt(2|dp|/rho).
        // dp=delta-b*U; stable quadratic root for midpoint pressure coupling.
        let k=self.width*self.opening().max(0.)*(2./RHO).sqrt();
        if k==0.||delta==0.{return 0.}
        let d=delta.abs();let bk=b*k;
        delta.signum()*k*2.*d/(bk+(bk*bk+4.*d).sqrt())
    }
}
struct Edge{a:usize,b:usize,gain:f64,damp:f64,relax:Relax,z:[f64;POLES],u:f64,bell:bool}
struct Config{loss:bool,radiation:bool,lip:bool,frozen:bool,pressure:f64,hz:f64,nonlinear:bool,ramp:bool,matched:bool,profile:LipProfile}
/// Trace rows are formatted on a separate thread: `{:.12}` float formatting was a serial cost
/// of every step while the solver threads waited. Same format string, same file content.
fn solve(mesh:&Mesh,meta:&AcousticMeta,h:f64,cfg:Config,out:impl Write,mut trace:impl Write+Send)->Result<()>{
    writeln!(trace,"time_s,mouth_pa,mouthpiece_pa,lip_gap_m,flow_m3_s,bell_flow_m3_s,mic_pa,source_mid_pa,source_power_w,jet_power_w,coupling_mid_power_w,axial_displacement_m,swept_flow_m3_s,jet_flow_m3_s")?;
    const BATCH:usize=1024;
    std::thread::scope(|scope|->Result<()>{
        let (tx,rx)=std::sync::mpsc::sync_channel::<Vec<[f64;14]>>(16);
        let writer=scope.spawn(move||->std::io::Result<()>{
            for rows in rx{for r in rows{
                writeln!(trace,"{:.12},{:.8},{:.8},{:.10},{:.12},{:.12},{:.8},{:.8},{:.12},{:.12},{:.12},{:.12},{:.12},{:.12}",
                    r[0],r[1],r[2],r[3],r[4],r[5],r[6],r[7],r[8],r[9],r[10],r[11],r[12],r[13])?;
            }}
            trace.flush()
        });
        let mut buf=Vec::with_capacity(BATCH);
        let result=solve_inner(mesh,meta,h,cfg,out,&mut |row|{
            buf.push(row);
            if buf.len()==BATCH{tx.send(std::mem::replace(&mut buf,Vec::with_capacity(BATCH))).map_err(|_|"trace writer stopped")?;}
            Ok(())
        });
        let flushed=if buf.is_empty(){Ok(())}else{tx.send(buf).map_err(|_|"trace writer stopped")};
        drop(tx);
        let written=writer.join().map_err(|_|"trace writer panicked")?;
        // A solver error takes precedence; otherwise report any trace I/O failure.
        result?;written?;flushed?;Ok(())
    })
}
fn solve_inner(mesh:&Mesh,meta:&AcousticMeta,h:f64,cfg:Config,mut out:impl Write,emit:&mut dyn FnMut([f64;14])->Result<()>)->Result<()>{
    let n=mesh.v.len();let dt=mesh.dt;let poles=poles();
    let wall_scale=(1.+(GAMMA-1.)/PR.sqrt())*NU.sqrt();
    // Pressure in Pa, edge U in m^3/s, control volume V in m^3.
    let volume:Vec<_>=mesh.v.iter().map(|v|*v as f64*h.powi(3)).collect();
    let p_gain:Vec<_>=volume.iter().map(|v|RHO*C*C*dt/v).collect();
    let source_volume: f64=mesh.s.iter().zip(&volume).map(|(&s,v)|s as f64*v).sum();
    if source_volume<=0.{return Err("no mouthpiece source cells".into())}
    let source:Vec<_>=mesh.s.iter().zip(&volume).enumerate().filter(|(_,(&s,_))|s>0.)
        .map(|(i,(&s,v))|(i,s as f64*v/source_volume)).collect();
    let coupling: f64=source.iter().map(|&(i,w)|p_gain[i]*w*w).sum::<f64>()/2.;
    // Passive local characteristic boundary U_out=A*p/(rho*c).
    // Implicit midpoint equivalent for a pressure-only boundary substep.
    let terminal:Vec<_>=meta.boundary.iter().zip(&p_gain).map(|(&area,&g)|if cfg.matched&&cfg.radiation{(-g*area/(RHO*C)).exp()}else{1.}).collect();
    let pdamp:Vec<_>=meta.sponge.iter().map(|&a|if cfg.radiation{(-a*dt).exp()}else{1.}).collect();
    let prelx:Vec<_>=meta.wall.iter().map(|&a|Relax::new(if cfg.loss{a*wall_scale}else{0.},dt,&poles)).collect();
    let mut pz=vec![[0.;POLES];n];
    let mut edges=Vec::with_capacity(mesh.idx.len()/2);
    for i in 0..n{for k in mesh.ptr[i]..mesh.ptr[i+1]{
        let j=mesh.idx[k];if j<=i{continue}
        let a=mesh.w[k] as f64*h*h;
        edges.push(Edge{a:i,b:j,gain:dt*a/(RHO*h),
            damp:if cfg.radiation{(-0.5*dt*(meta.sponge[i]+meta.sponge[j])).exp()}else{1.},
            relax:Relax::new(if cfg.loss{0.5*(meta.wall[i]+meta.wall[j])*wall_scale}else{0.},dt,&poles),
            z:[0.;POLES],u:0.,bell:meta.x[i]<1.4&&meta.x[j]>=1.4});
    }}
    let requested=std::env::var_os("TRUMPETFORGE_ACOUSTIC_AVX2").is_some();
    let newton=std::env::var_os("TRUMPETFORGE_ACOUSTIC_NEWTON").is_some();
    let workers=std::env::var("TRUMPETFORGE_ACOUSTIC_THREADS").ok().and_then(|s|s.parse::<usize>().ok()).unwrap_or(1).clamp(1,16);
    eprintln!("acoustic_newton={newton} acoustic_requested_threads={workers}");
    let mut fast=if requested&&acoustic_fast::available(){Some(acoustic_fast::Kernel::new(&edges,&prelx,&p_gain,&pdamp,&terminal,std::env::var_os("TRUMPETFORGE_ACOUSTIC_LOSS_F32").is_some()))}else{None};
    let mut prelx=prelx;
    if fast.is_some(){edges=Vec::new();prelx=Vec::new();pz=Vec::new();}
    // Persistent pool created once, not thread creation at every time step.
    // Only source cells and the microphone are read or changed between steps.
    let sync:Vec<usize>={let mut v:Vec<usize>=source.iter().map(|&(i,_)|i).collect();v.push(mesh.mic);v.sort_unstable();v.dedup();v};
    let mut pool=if workers>1{fast.take().map(|k|acoustic_fast::Pool::new(k,workers,n,sync))}else{None};
    let mut p=vec![0.;n];let mut q=p.clone();let mut div=p.clone();let mut lip=Lip::with_profile(cfg.hz,cfg.profile);
    // TRUMPETFORGE_PULSE_WIDTH_S: Gaussian-derivative pulse width (default 0.4 ms, energy up to
    // about 1.5 kHz). A narrower pulse (e.g. 0.06 ms) excites the band needed for modal fits.
    let pulse_width=match std::env::var("TRUMPETFORGE_PULSE_WIDTH_S"){
        Ok(v)=>{let w:f64=v.parse()?;if !(0.00002..=0.001).contains(&w){return Err("pulse width must be 2e-5..1e-3 s".into())}w}
        Err(_)=>0.0004,
    };
    for step in 0..mesh.steps{
        let time=step as f64*dt;
        let mouth=if !cfg.lip{0.}else if cfg.ramp{
            let initial=cfg.pressure.min(1500.);
            initial*(time/0.03).clamp(0.,1.)+(cfg.pressure-initial)*((time-0.15)/0.10).clamp(0.,1.)
        }else{cfg.pressure*(time/0.03).clamp(0.,1.)};
        let old_mouth: f64=source.iter().map(|&(i,w)|p[i]*w).sum();
        let old_axial=lip.axial;
        if cfg.lip&&!cfg.frozen{lip.step(mouth-old_mouth,dt);}
        let swept=cfg.profile.sweep*(lip.axial-old_axial)/dt;
        let bell=if let Some(k)=&mut pool{k.step(&mut p,&mut q,cfg.nonlinear)?}else if let Some(k)=&mut fast{k.step(&mut p,&mut q,&mut div,cfg.nonlinear)?}else{
        div.fill(0.);let mut bell=0.;
        for e in &mut edges{
            e.u=e.relax.apply((e.u+e.gain*(p[e.a]-p[e.b]))*e.damp,&mut e.z);
            div[e.a]-=e.u;div[e.b]+=e.u;
            if e.bell{bell+=e.u;}
        }
        for i in 0..n{
            q[i]=prelx[i].apply((q[i]+p_gain[i]*div[i])*pdamp[i],&mut pz[i]);
            if terminal[i]!=1.{
                // Exterior remains linear in this local impedance substep. Exact decay for q;
                // weak nonlinear discrepancy is small only at low exterior amplitudes.
                q[i]*=terminal[i];
            }
            p[i]=pressure(q[i],cfg.nonlinear)?;
        }
        bell};
        // Swept volume displaces air independently of the through-aperture jet.
        // Split update: solve jet midpoint equation after swept injection.
        // Not a fully energy-conserving moving-boundary model.
        if swept!=0.{for &(i,w) in &source{q[i]+=p_gain[i]*w*swept;p[i]=pressure(q[i],cfg.nonlinear)?;}}
        let free: f64=source.iter().map(|&(i,w)|p[i]*w).sum();
        let jet=if cfg.lip{
            if cfg.nonlinear{nonlinear_flow_impl(&lip,mouth,old_mouth,&q,&p_gain,&source,newton)?}
            else{lip.flow(mouth-0.5*(old_mouth+free),coupling)}
        }else{
            // Broadband finite pulse, no periodic forcing. Test radiation independently.
            let x=(time-0.003)/pulse_width;1e-5*x*(-x*x/2.).exp()
        };
        for &(i,w) in &source{q[i]+=p_gain[i]*w*jet;p[i]=pressure(q[i],cfg.nonlinear)?;}
        let flow=jet+swept;
        let pm: f64=source.iter().map(|&(i,w)|p[i]*w).sum();
        let mic=p[mesh.mic];
        if !mic.is_finite()||!pm.is_finite()||!lip.y.is_finite()||pm.abs()>1e6||mic.abs()>1e6{
            return Err(format!("unstable experimental state step {step}").into())
        }
        out.write_all(&(mic as f32).to_le_bytes())?;
        let source_mid=0.5*(free+pm);
        let source_power=source_mid*flow;
        let midpoint_power=0.5*(old_mouth+pm)*flow;
        let jet_power=(mouth-0.5*(old_mouth+pm))*jet;
        emit([time+dt,mouth,pm,lip.y,flow,bell,mic,source_mid,source_power,jet_power,midpoint_power,lip.axial,swept,jet])?;
    }
    if let Some(k)=&pool{k.read_all(&mut p,&mut q);}
    if p.iter().any(|x|!x.is_finite())||edges.iter().any(|e|!e.u.is_finite())||fast.as_ref().is_some_and(|k|!k.finite())||pool.as_mut().is_some_and(|k|!k.finite()){return Err("nonfinite final state".into())}
    out.flush()?;Ok(())
}
pub fn run(args:&[String])->Result<()>{
    if !(args.len()==10||args.len()==11){return Err("usage: acoustic KIND H DURATION PREFIX lip|frozen|pulse MOUTH_PA LIP_HZ loss|noloss:radiation|closed:PAD_M[:nonlinear][:ramp][:matched] [FINE_SPACING_M]".into())}
    let kind=Kind::parse(&args[2])?;let h:f64=args[3].parse()?;let duration:f64=args[4].parse()?;
    let prefix=&args[5];let lip=match args[6].as_str(){"lip"|"frozen"=>true,"pulse"=>false,_=>return Err("invalid source".into())};
    let pressure:f64=args[7].parse()?;let hz:f64=args[8].parse()?;
    let modes:Vec<_>=args[9].split(':').collect();
    if modes.len()<3||modes.len()>6||modes[3..].iter().any(|x|!matches!(*x,"nonlinear"|"ramp"|"matched"))||modes[3..].iter().enumerate().any(|(i,x)|modes[3..3+i].contains(x))||!matches!(modes[0],"loss"|"noloss")||!matches!(modes[1],"radiation"|"closed")||
        !pressure.is_finite()||!(0.0..=20_000.).contains(&pressure)||!hz.is_finite()||!(50.0..=2000.).contains(&hz){
        return Err("invalid acoustic configuration".into())
    }
    let pad:f64=modes[2].parse()?;let workers=std::thread::available_parallelism().map_or(1,|v|v.get());
    let (mesh,meta)=if args.len()==11{
        match std::env::var("TRUMPETFORGE_EXTERIOR_SPLIT"){
            Ok(x)=>geometry::build_exterior(kind,h,args[10].parse()?,x.parse()?,duration,workers,pad)?,
            Err(_)=>geometry::build_adaptive(kind,h,args[10].parse()?,duration,workers,pad)?,
        }
    }else{geometry::build_acoustic(kind,h,duration,workers,pad)?};
    let cfg=Config{loss:modes[0]=="loss",radiation:modes[1]=="radiation",lip,frozen:args[6]=="frozen",pressure,hz,nonlinear:modes[3..].contains(&"nonlinear"),ramp:modes[3..].contains(&"ramp"),matched:modes[3..].contains(&"matched"),profile:LipProfile::from_env()?};
    eprintln!("lip_profile={:?}",cfg.profile);
    let ext=if args.len()==11{"adaptive.bin"}else{"bin"};
    geometry::write_mesh(&mesh,BufWriter::new(fs::File::create(format!("{prefix}.{ext}"))?))?;
    let start=std::time::Instant::now();
    solve(&mesh,&meta,h,cfg,BufWriter::new(fs::File::create(format!("{prefix}.raw"))?),BufWriter::new(fs::File::create(format!("{prefix}.csv"))?))?;
    eprintln!("acoustic_solve_seconds={:.9}",start.elapsed().as_secs_f64());
    eprintln!("acoustic_cells={} steps={} dt={:.12e}",mesh.v.len(),mesh.steps,mesh.dt);
    Ok(())
}
#[cfg(test)]mod tests{
    use super::*;
    #[test]fn closed_tube_modal_reference(){
        let n=32usize;let h=0.008;let dt=0.4*h/C;let steps=3000;let mic=11;
        let mut ptr=vec![0];let mut idx=Vec::new();
        for i in 0..n{if i>0{idx.push(i-1);}if i+1<n{idx.push(i+1);}ptr.push(idx.len());}
        let mut s=vec![0.;n];s[0]=1.;
        let mesh=Mesh{steps,mic,dt,ptr,w:vec![1.;idx.len()],idx,v:vec![1.;n],d:vec![0.;n],s};
        let meta=AcousticMeta::test_empty(n);
        let mut raw=Vec::new();
        solve(&mesh,&meta,h,Config{loss:false,radiation:false,lip:false,frozen:false,pressure:0.,hz:250.,nonlinear:false,ramp:false,matched:false,profile:LipProfile::legacy()},&mut raw,Vec::new()).unwrap();
        let eigen:Vec<_>=(0..n).map(|k|{
            let angle=PI*k as f64/n as f64;
            let scale=if k==0{1./n as f64}else{2./n as f64};
            let lambda=4.*(C*dt/h).powi(2)*(angle/2.).sin().powi(2);
            let force=RHO*C*C*dt/h.powi(3)*scale*(angle/2.).cos();
            (lambda,force,(angle*(mic as f64+0.5)).cos())
        }).collect();
        let mut old=vec![0.;n];let mut cur=old.clone();let mut previous_flow=0.;
        let mut err=0.;let mut norm=0.;
        for (t,bytes) in raw.chunks_exact(4).enumerate(){
            let x=(t as f64*dt-0.003)/0.0004;let flow=1e-5*x*(-x*x/2.).exp();
            let mut expected=0.;
            for k in 0..n{
                let (lambda,force,mic_mode)=eigen[k];
                let next=(2.-lambda)*cur[k]-old[k]+force*(flow-previous_flow);
                expected+=next*mic_mode;old[k]=cur[k];cur[k]=next;
            }
            previous_flow=flow;
            let actual=f32::from_le_bytes(bytes.try_into().unwrap()) as f64;
            err+=(actual-expected).powi(2);norm+=expected*expected;
        }
        assert!(norm>0.);
        let relative=(err/norm).sqrt();
        eprintln!("closed tube discrete modal relative L2={relative:.9e}");
        assert!(relative<2e-6);
    }
    #[test]fn nonlinear_pressure_inverse_and_source(){
        for p in [-10000.,-100.,0.,100.,10000.]{
            let q=p-NL*p*p;assert!((pressure(q,true).unwrap()-p).abs()<1e-9);
        }
        assert!(pressure(1e8,true).is_err());
        let mut l=Lip::new(250.);l.y=0.0007;
        let q=[50.,-20.];let g=[1e7,2e7];let src=[(0,0.4),(1,0.6)];
        for mouth in [-3000.,3000.]{
            let u=nonlinear_flow(&l,mouth,15.,&q,&g,&src).unwrap();
            let pm=src.iter().map(|&(i,w)|w*pressure(q[i]+g[i]*w*u,true).unwrap()).sum::<f64>();
            let dp=mouth-0.5*(15.+pm);
            let expected=l.width*l.y*dp.signum()*(2.*dp.abs()/RHO).sqrt();
            assert!((u-expected).abs()<1e-12);
        }
    }
    #[test]fn safeguarded_newton_matches_bisection(){
        let mut l=Lip::new(250.);
        let q=[50.,-20.,100.,-300.];let g=[1e7,2e7,8e7,3e7];let src=[(0,0.1),(1,0.2),(2,0.3),(3,0.4)];
        for gap in [0.,1e-8,0.00005,0.0007,0.003]{
            l.y=gap;
            for mouth in [-6000.,-3000.,-1.,0.,1.,1500.,6000.]{
                let ar=nonlinear_flow_impl(&l,mouth,15.,&q,&g,&src,false);
                let br=nonlinear_flow_impl(&l,mouth,15.,&q,&g,&src,true);
                // This fixture has no root inside the allowed pressure branch:
                // gap=3 mm, mouth=6000 Pa, residual at the capped upper
                // bound is about -571 Pa. Both algorithms must reject it.
                if gap==0.003&&mouth==6000.{
                    assert_eq!(ar.unwrap_err().to_string(),"nonlinear source root outside amplitude guard");
                    assert_eq!(br.unwrap_err().to_string(),"nonlinear source root outside amplitude guard");
                    continue
                }
                let a=ar.unwrap_or_else(|e|panic!("bisection gap={gap} mouth={mouth}: {e}"));
                let b=br.unwrap_or_else(|e|panic!("Newton gap={gap} mouth={mouth}: {e}"));
                let k=l.width*gap*(2./RHO).sqrt();
                let free=src.iter().map(|&(i,w)|w*pressure(q[i],true).unwrap()).sum::<f64>();
                let delta=mouth-0.5*(15.+free);
                if k==0.||delta==0.{assert_eq!(a,0.);assert_eq!(b,0.);continue}
                let bound=k*delta.abs().sqrt();
                // Bisection guarantees absolute error relative to its initial
                // bracket, not relative to the (possibly much smaller) root.
                let tolerance=bound*(2f64.powi(-41)+2e-14+32.*f64::EPSILON);
                assert!((a-b).abs()<=tolerance,"gap={gap} mouth={mouth} a={a} b={b} tolerance={tolerance}");
                // Independently test the physical Bernoulli equation.
                let pm=src.iter().map(|&(i,w)|w*pressure(q[i]+g[i]*w*b,true).unwrap()).sum::<f64>();
                let dp=mouth-0.5*(15.+pm);
                let expected=k*dp.signum()*dp.abs().sqrt();
                assert!((b-expected).abs()<=bound*1e-10,"Bernoulli residual: gap={gap} mouth={mouth} u={b} expected={expected}");
            }
        }
    }
    #[test]fn coupled_lip_static_response(){
        let profile=LipProfile{cross:0.25,sweep:0.000012,..LipProfile::legacy()};
        let mut l=Lip::with_profile(230.,profile);
        let dp=500.;
        for _ in 0..150000{l.step(dp,1e-6);}
        let k=l.w*l.w;let ka=k*profile.axial_ratio.powi(2);let kc=profile.cross*k*profile.axial_ratio;
        assert!((k*(l.y-l.h0)+kc*l.axial-dp/l.mass_area).abs()<1.);
        assert!((ka*l.axial+kc*(l.y-l.h0)-0.35*dp/l.mass_area).abs()<1.);
    }
    // Second mode narrows the aperture: static opening = y - z_open*axial, axial = 0.35 dp/(m ka).
    #[test]fn z_open_static_aperture(){
        let profile=LipProfile{q:3.8,mass:0.46,gap:0.00019,axial_ratio:2.04,cross:0.,sweep:0.,zopen:2.3};
        let mut l=Lip::with_profile(400.,profile);let dp=800.;
        for _ in 0..200000{l.step(dp,1e-6);}
        let k=l.w*l.w;let ka=k*profile.axial_ratio.powi(2);
        let y=l.h0+dp/(l.mass_area*k);let z=0.35*dp/(l.mass_area*ka);
        assert!((l.opening()-(y-profile.zopen*z)).abs()<1e-9,"{} {}",l.opening(),y-profile.zopen*z);
        let flow=l.flow(dp,0.);assert!((flow-l.width*l.opening()*(2.*dp/RHO).sqrt()).abs()<1e-12);
    }
    #[test]fn lip_flow_residual(){
        let mut l=Lip::new(250.);l.y=0.0007;
        for d in [-3000.,0.,3000.]{let b=1e7;let q=l.flow(d,b);let dp=d-b*q;
            let expected=l.width*l.y*dp.signum()*(2.*dp.abs()/RHO).sqrt();assert!((q-expected).abs()<1e-12);}
        l.y=-0.001;assert_eq!(l.flow(1000.,1e7),0.);
    }
    #[test]fn lip_static_equilibrium(){
        let mut l=Lip::new(250.);let dp=1500.;
        for _ in 0..10000{l.step(dp,1e-5);}
        assert!((l.y-l.h0-dp/(l.mass_area*l.w*l.w)).abs()<1e-8);
    }
    #[test]fn relaxation_passivity(){
        let p=poles();let k=1.2;let r=Relax::new(k,1e-5,&p);
        let mut z=[0.;POLES];let mut x=1.;
        let energy=|x:f64,z:&[f64;POLES]|x*x+z.iter().enumerate().map(|(i,v)|k*p[i].w/p[i].theta*v*v).sum::<f64>();
        for _ in 0..1000{let before=energy(x,&z);x=r.apply(x,&mut z);assert!(energy(x,&z)<=before+1e-12);}
    }
    #[test]fn positive_quadrature(){
        for p in poles(){assert!(p.w>0.&&p.theta>0.);}
        for hz in [100.,250.,1000.,4000.]{
            let w=2.*PI*hz;let mut re=0.;let mut im=0.;
            for p in poles(){let den=p.theta*p.theta+w*w;re+=p.w*w*w/den;im+=p.w*w*p.theta/den;}
            let target=(w/2.).sqrt();assert!((re/target-1.).abs()<0.25);assert!((im/target-1.).abs()<0.25);
        }
    }
}
