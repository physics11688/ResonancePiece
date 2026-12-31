//! Modal (reduced) lip player.
//!
//! The input impedance Z(s)=P/U and the transfer H(s)=P_mic/U of one 3D pulse run are fitted
//! by `modal_fit.py` as d + sum_n [r_n/(s-a_n) + conj]. Each pole pair is integrated exactly
//! for a flow held constant over a step (zero-order hold), and the lip uses the same `Lip`
//! model, midpoint jet coupling and mouth ramp as the 3D solver. The air column is linear:
//! the Westervelt term of the 3D `nonlinear` mode is not represented.
//!
//! `modal MODES PREFIX play MOUTH_PA LIP_HZ DURATION [DT]` writes PREFIX.raw (f32 mic) and PREFIX.csv.
//! `modal MODES PREFIX map P0 P1 NP HZ0 HZ1 NHZ DURATION [DT]` writes PREFIX.csv with one row of
//! playability metrics per (pressure, lip frequency), computed in parallel.
use super::{Lip,LipProfile,Result};
use std::{fs,io::{BufWriter,Write}};

#[derive(Clone,Copy)]
struct C64{re:f64,im:f64}
impl C64{
    fn mul(self,o:C64)->C64{C64{re:self.re*o.re-self.im*o.im,im:self.re*o.im+self.im*o.re}}
    fn div(self,o:C64)->C64{let d=o.re*o.re+o.im*o.im;C64{re:(self.re*o.re+self.im*o.im)/d,im:(self.im*o.re-self.re*o.im)/d}}
}

pub struct Modes{dz:f64,dh:f64,a:Vec<C64>,rz:Vec<C64>,rh:Vec<C64>}
impl Modes{
    pub fn load(path:&str)->Result<Self>{
        let text=fs::read_to_string(path)?;let mut lines=text.lines();
        let head:Vec<f64>=lines.next().ok_or("empty modes file")?.split_whitespace().map(str::parse).collect::<std::result::Result<_,_>>()?;
        if head.len()!=2{return Err("modes header must be: d_z d_h".into())}
        let mut m=Modes{dz:head[0],dh:head[1],a:vec![],rz:vec![],rh:vec![]};
        for l in lines{
            if l.trim().is_empty(){continue}
            let v:Vec<f64>=l.split_whitespace().map(str::parse).collect::<std::result::Result<_,_>>()?;
            if v.len()!=6||v.iter().any(|x|!x.is_finite())||v[0]>=0.{return Err("mode line: re<0 im rz_re rz_im rh_re rh_im".into())}
            m.a.push(C64{re:v[0],im:v[1]});m.rz.push(C64{re:v[2],im:v[3]});m.rh.push(C64{re:v[4],im:v[5]});
        }
        if m.a.is_empty(){return Err("no modes".into())}
        Ok(m)
    }
}

/// Discretised modes for one time step, stored as structure of arrays.
struct Disc{er:Vec<f64>,ei:Vec<f64>,gzr:Vec<f64>,gzi:Vec<f64>,ghr:Vec<f64>,ghi:Vec<f64>,zinst:f64,hinst:f64}
impl Disc{
    fn new(m:&Modes,dt:f64)->Result<Self>{
        let n=m.a.len();let mut d=Disc{er:vec![0.;n],ei:vec![0.;n],gzr:vec![0.;n],gzi:vec![0.;n],ghr:vec![0.;n],ghi:vec![0.;n],zinst:m.dz,hinst:m.dh};
        for k in 0..n{
            let a=m.a[k];let mag=(a.re*dt).exp();
            let e=C64{re:mag*(a.im*dt).cos(),im:mag*(a.im*dt).sin()};
            let f=C64{re:e.re-1.,im:e.im}.div(a);
            let gz=m.rz[k].mul(f);let gh=m.rh[k].mul(f);
            d.er[k]=e.re;d.ei[k]=e.im;d.gzr[k]=gz.re;d.gzi[k]=gz.im;d.ghr[k]=gh.re;d.ghi[k]=gh.im;
            d.zinst+=2.*gz.re;d.hinst+=2.*gh.re;
        }
        if !(d.zinst>0.){return Err(format!("instantaneous impedance {} not positive at dt {dt}",d.zinst).into())}
        Ok(d)
    }
}

/// One played note. `row` receives (time, mouth, mouthpiece, gap, flow, mic) every step.
fn play(d:&Disc,profile:LipProfile,pressure:f64,hz:f64,dt:f64,steps:usize,mut row:impl FnMut(f64,f64,f64,f64,f64,f64))->Result<()>{
    let n=d.er.len();
    let (mut xr,mut xi,mut yr,mut yi)=(vec![0.;n],vec![0.;n],vec![0.;n],vec![0.;n]);
    let mut lip=Lip::with_profile(hz,profile);let mut p=0.;
    // Mouth-pressure rise time (default 30 ms, as the 3D solver). TRUMPETFORGE_MOUTH_RAMP_S overrides it
    // for attack studies (research/new-trumpet-20261220/attack_model.py).
    let ramp=std::env::var("TRUMPETFORGE_MOUTH_RAMP_S").ok().and_then(|v|v.parse::<f64>().ok()).filter(|v|*v>0.).unwrap_or(0.03);
    for step in 0..steps{
        let time=step as f64*dt;
        let mouth=pressure*(time/ramp).clamp(0.,1.);
        let old=p;let sweep=profile.sweep;
        if sweep==0.{lip.step(mouth-old,dt);}
        // Free response: state advanced one step with zero flow.
        let (mut free,mut micfree)=(0.,0.);
        for k in 0..n{
            let (er,ei)=(d.er[k],d.ei[k]);
            let (a,b)=(er*xr[k]-ei*xi[k],er*xi[k]+ei*xr[k]);xr[k]=a;xi[k]=b;free+=a;
            let (a,b)=(er*yr[k]-ei*yi[k],er*yi[k]+ei*yr[k]);yr[k]=a;yi[k]=b;micfree+=a;
        }
        free*=2.;micfree*=2.;
        let (u,swept)=if sweep==0.{(lip.flow(mouth-0.5*(old+free),0.5*d.zinst),0.)}else{
            // Lip surface moving into the cup, reciprocal to its pressure drive: the outward mode gets dp/m, so it
            // displaces sweep*v; the axial mode gets 0.35 dp/m, so it displaces 0.35*sweep*v. Lip and cup pressure are
            // solved together at the midpoint (fixed point, contraction about dt*sweep*zinst/m ~ 1e-3), so the coupling
            // exchanges energy without creating it.
            let start=lip;let mut pn=old;let (mut u,mut sw)=(0.,0.);
            for _ in 0..4{
                lip=start;lip.step(mouth-0.5*(old+pn),dt);
                sw=sweep*0.5*(start.v+lip.v+0.35*(start.axial_v+lip.axial_v));
                let base=free+d.zinst*sw;u=lip.flow(mouth-0.5*(old+base),0.5*d.zinst);pn=base+d.zinst*u;
            }
            (u,sw)
        };
        let q=u+swept;
        for k in 0..n{xr[k]+=d.gzr[k]*q;xi[k]+=d.gzi[k]*q;yr[k]+=d.ghr[k]*q;yi[k]+=d.ghi[k]*q;}
        p=free+d.zinst*q;let mic=micfree+d.hinst*q;
        if !p.is_finite()||!lip.y.is_finite()||p.abs()>1e6{return Err(format!("unstable modal state step {step}").into())}
        row(time+dt,mouth,p,lip.y,u,mic);
    }
    Ok(())
}

/// Metrics of the steady part of a mouthpiece-pressure trace.
struct Metrics{rms:f64,f0:f64,clarity:f64,mean:f64}
fn analyse(x:&[f64],dt:f64)->Metrics{
    // Box-filter decimation to about 24 kHz keeps the autocorrelation cheap.
    let k=((1./24000.)/dt).round().max(1.) as usize;
    let x:Vec<f64>=x.chunks_exact(k).map(|c|c.iter().sum::<f64>()/k as f64).collect();let dt=dt*k as f64;
    let n=x.len();let mean=x.iter().sum::<f64>()/n as f64;
    let v:Vec<f64>=x.iter().map(|a|a-mean).collect();
    let e0=v.iter().map(|a|a*a).sum::<f64>();let rms=(e0/n as f64).sqrt();
    // Normalised autocorrelation over 50..1500 Hz; first peak above 0.9*max avoids octave errors.
    let lo=((1./1500.)/dt).floor().max(1.) as usize;let hi=(((1./50.)/dt).ceil() as usize).min(n/2);
    if e0<=0.||hi<=lo+2{return Metrics{rms,f0:0.,clarity:0.,mean}}
    let r:Vec<f64>=(lo..=hi).map(|l|{
        let (mut s,mut a,mut b)=(0.,0.,0.);
        for i in 0..n-l{s+=v[i]*v[i+l];a+=v[i]*v[i];b+=v[i+l]*v[i+l];}
        if a>0.&&b>0.{s/(a*b).sqrt()}else{0.}
    }).collect();
    let best=r.iter().cloned().fold(f64::MIN,f64::max);
    let mut k=None;
    for i in 1..r.len()-1{if r[i]>=r[i-1]&&r[i]>=r[i+1]&&r[i]>=0.9*best{k=Some(i);break}}
    let Some(i)=k else{return Metrics{rms,f0:0.,clarity:best,mean}};
    // Parabolic interpolation of the lag.
    let (a,b,c)=(r[i-1],r[i],r[i+1]);let den=a-2.*b+c;let off=if den!=0.{0.5*(a-c)/den}else{0.};
    let lag=(i+lo) as f64+off;
    Metrics{rms,f0:1./(lag*dt),clarity:b,mean}
}

/// Attack without the 2 ms steps: first time the oscillating part (mean removed) over ONE period of the note reaches
/// 90 % of its steady rms, interpolated between samples. Counted from the start of the mouth ramp, like `attack_s`.
fn fine_attack(x:&[f64],a:&Metrics,dt:f64)->f64{
    if !(a.f0>0.){return f64::NAN}
    let w=((1./a.f0)/dt).round() as usize;if w<2||x.len()<=w{return f64::NAN}
    let target=0.9*a.rms;let (mut s,mut q,mut last)=(0.,0.,0.);
    for i in 0..x.len(){
        s+=x[i];q+=x[i]*x[i];if i>=w{s-=x[i-w];q-=x[i-w]*x[i-w];}
        if i+1<w{continue}
        let m=s/w as f64;let e=(q/w as f64-m*m).max(0.).sqrt();
        if e>=target{let f=if e>last{(target-last)/(e-last)}else{1.};return (i as f64+f.clamp(0.,1.))*dt}
        last=e;
    }
    f64::NAN
}

pub fn run(args:&[String])->Result<()>{
    let usage="usage: modal MODES PREFIX play MOUTH_PA LIP_HZ DURATION [DT] | modal MODES PREFIX map P0 P1 NP HZ0 HZ1 NHZ DURATION [DT]";
    if args.len()<5{return Err(usage.into())}
    let modes=Modes::load(&args[2])?;let prefix=&args[3];let profile=LipProfile::from_env()?;
    match args[4].as_str(){
        "play"=>{
            if !(args.len()==8||args.len()==9){return Err(usage.into())}
            let pressure:f64=args[5].parse()?;let hz:f64=args[6].parse()?;let duration:f64=args[7].parse()?;
            let dt:f64=if args.len()==9{args[8].parse()?}else{1./192000.};
            check(pressure,hz,duration,dt)?;
            let d=Disc::new(&modes,dt)?;let steps=(duration/dt).round() as usize;
            let mut raw=BufWriter::new(fs::File::create(format!("{prefix}.raw"))?);
            let mut csv=BufWriter::new(fs::File::create(format!("{prefix}.csv"))?);
            writeln!(csv,"time_s,mouth_pa,mouthpiece_pa,lip_gap_m,flow_m3_s,mic_pa")?;
            let mut err=Ok(());
            let t=std::time::Instant::now();
            play(&d,profile,pressure,hz,dt,steps,|t,m,p,y,u,mic|{
                if err.is_ok(){err=raw.write_all(&(mic as f32).to_le_bytes()).and_then(|_|writeln!(csv,"{t:.12},{m:.8},{p:.8},{y:.10},{u:.12},{mic:.8}"));}
            })?;
            err?;raw.flush()?;csv.flush()?;
            eprintln!("modal_play modes={} steps={steps} zinst={:.6e} seconds={:.4}",modes.a.len(),d.zinst,t.elapsed().as_secs_f64());
            Ok(())
        }
        "map"=>{
            if !(args.len()==12||args.len()==13){return Err(usage.into())}
            let f=|i:usize|->Result<f64>{Ok(args[i].parse()?)};
            let (p0,p1,np,h0,h1,nh,duration)=(f(5)?,f(6)?,args[7].parse::<usize>()?,f(8)?,f(9)?,args[10].parse::<usize>()?,f(11)?);
            let dt=if args.len()==13{f(12)?}else{1./192000.};
            if np==0||nh==0||np*nh>1_000_000{return Err("grid size".into())}
            check(p0,h0,duration,dt)?;check(p1,h1,duration,dt)?;
            let d=Disc::new(&modes,dt)?;let steps=(duration/dt).round() as usize;
            // Steady window: the last 40 % of the run (at least 0.1 s after the 30 ms ramp).
            let start=((steps as f64)*0.6) as usize;
            let lin=|a:f64,b:f64,n:usize,i:usize|if n==1{a}else{a+(b-a)*i as f64/(n-1) as f64};
            let jobs:Vec<(f64,f64)>=(0..nh).flat_map(|j|(0..np).map(move|i|(i,j))).map(|(i,j)|(lin(p0,p1,np,i),lin(h0,h1,nh,j))).collect();
            let workers=std::thread::available_parallelism().map_or(1,|v|v.get());
            let next=std::sync::atomic::AtomicUsize::new(0);
            let t=std::time::Instant::now();
            let mut rows:Vec<(usize,String)>=std::thread::scope(|s|{
                let hs:Vec<_>=(0..workers).map(|_|s.spawn(||{
                    let mut out=vec![];let mut p=Vec::with_capacity(steps-start);let mut m=Vec::with_capacity(steps-start);
                    loop{
                        let k=next.fetch_add(1,std::sync::atomic::Ordering::Relaxed);if k>=jobs.len(){break}
                        let (pr,hz)=jobs[k];p.clear();m.clear();let mut i=0usize;let mut gapmin=f64::MAX;
                        // Running 2 ms mean square of the mouthpiece pressure (after removing nothing:
                        // the 30 ms ramp's DC rise is small against oscillation) for the attack time.
                        let win=((0.002/dt).round() as usize).max(1);let mut ring=vec![0.;win];let mut acc=0.;
                        let mut env=Vec::with_capacity(steps/win+1);let mut flow=0.;let mut all=Vec::with_capacity(steps);
                        let r=play(&d,profile,pr,hz,dt,steps,|_,_,pp,y,u,mic|{
                            all.push(pp);let x=pp*pp;acc+=x-ring[i%win];ring[i%win]=x;
                            if (i+1)%win==0{env.push((acc/win as f64).max(0.).sqrt());}
                            if i>=start{p.push(pp);m.push(mic);gapmin=gapmin.min(y);flow+=u;}i+=1;});
                        let line=match r{
                            Ok(())=>{let a=analyse(&p,dt);let b=analyse(&m,dt);let flow=flow/p.len() as f64;
                                // Attack: first 2 ms block whose rms reaches 90 % of the steady rms.
                                let target=0.9*(a.rms*a.rms+a.mean*a.mean).sqrt();
                                let attack=env.iter().position(|&e|e>=target).map_or(f64::NAN,|k|(k+1) as f64*win as f64*dt);
                                format!("{pr:.3},{hz:.4},ok,{:.6},{:.6},{:.5},{:.6},{:.6},{:.4e},{:.6e},{:.5},{:.6}",a.rms,a.f0,a.clarity,a.mean,b.rms,gapmin,flow,attack,fine_attack(&all,&a,dt))}
                            Err(_)=>format!("{pr:.3},{hz:.4},unstable,0,0,0,0,0,0,0,nan,nan"),
                        };
                        out.push((k,line));
                    }
                    out
                })).collect();
                hs.into_iter().flat_map(|h|h.join().unwrap()).collect()
            });
            rows.sort_by_key(|r|r.0);
            let mut csv=BufWriter::new(fs::File::create(format!("{prefix}.csv"))?);
            writeln!(csv,"mouth_pa,lip_hz,status,mouthpiece_rms_pa,f0_hz,clarity,mouthpiece_mean_pa,mic_rms_pa,min_gap_m,mean_flow_m3_s,attack_s,attack_fine_s")?;
            for (_,l) in rows{writeln!(csv,"{l}")?;}
            csv.flush()?;
            eprintln!("modal_map points={} steps={steps} workers={workers} seconds={:.3}",jobs.len(),t.elapsed().as_secs_f64());
            Ok(())
        }
        _=>Err(usage.into()),
    }
}
fn check(pressure:f64,hz:f64,duration:f64,dt:f64)->Result<()>{
    if !pressure.is_finite()||!(0.0..=20_000.).contains(&pressure)||!hz.is_finite()||!(50.0..=2000.).contains(&hz)||
        !(0.001..=20.).contains(&duration)||!(1e-7..=1e-4).contains(&dt){return Err("invalid modal configuration".into())}
    Ok(())
}

#[cfg(test)]
mod tests{
    use super::*;
    // A sine growing as 1-exp(-t/tau) reaches 90 % at tau*ln 10, delayed by about half the one-period window.
    #[test]fn fine_attack_resolves_below_two_ms(){
        let dt=1./96000.;let f=233.;let go=|tau:f64|{let x:Vec<f64>=(0..28800).map(|i|{let t=i as f64*dt;50.+(1.-(-t/tau).exp())*(2.*std::f64::consts::PI*f*t).sin()}).collect();
            fine_attack(&x,&Metrics{rms:0.5f64.sqrt(),f0:f,clarity:1.,mean:50.},dt)};
        let (a,b)=(go(0.010),go(0.0102));assert!((a-0.010*10f64.ln()-0.5/f).abs()<4e-4,"{a}");assert!(b>a+2e-4&&b<a+8e-4,"{a} {b}");
    }
    // Without mouth pressure and with undamped lip and nearly undamped cup the coupled pair must neither gain nor lose energy visibly:
    // two frequencies split by the coupling, amplitude kept over 0.2 s (jet flow is zero because the gap is far negative).
    #[test]fn swept_flow_makes_no_energy(){
        let c=1e-11;let w=2.*std::f64::consts::PI*700.;let m=Modes{dz:0.,dh:0.,a:vec![C64{re:-0.01,im:w}],rz:vec![C64{re:0.5/c,im:0.}],rh:vec![C64{re:0.,im:0.}]};
        let dt=1./96000.;let d=Disc::new(&m,dt).unwrap();let pr=LipProfile{q:1e9,mass:0.46,gap:0.,axial_ratio:1.85,cross:0.,sweep:4e-5,zopen:1e6,width:0.007};
        let (mut early,mut late)=(0.0f64,0.0f64);
        // a short mouth pulse is not available, so drive with the ramp and look at the oscillating part only
        play(&d,pr,200.,466.,dt,19200,|t,_,p,_,_,_|{let a=p.abs();if t>0.04&&t<0.08{early=early.max(a)}else if t>0.16{late=late.max(a)}}).unwrap();
        assert!(early>0.&&late<early*1.02&&late>early*0.9,"{early} {late}");
    }
    // Constant flow: the exact zero-order-hold recursion must settle at Z(0)=d+2Re(-r/a).
    #[test]fn zoh_step_reaches_dc_impedance(){
        let m=Modes{dz:1e5,dh:0.,a:vec![C64{re:-300.,im:2.*std::f64::consts::PI*230.}],rz:vec![C64{re:2e9,im:-5e8}],rh:vec![C64{re:0.,im:0.}]};
        let d=Disc::new(&m,1e-5).unwrap();
        let (mut xr,mut xi)=(0.,0.);let mut p=0.;
        for _ in 0..200_000{
            let (a,b)=(d.er[0]*xr-d.ei[0]*xi,d.er[0]*xi+d.ei[0]*xr);
            p=2.*a+d.zinst;xr=a+d.gzr[0];xi=b+d.gzi[0];
        }
        let dc=m.dz+2.*m.rz[0].div(C64{re:-m.a[0].re,im:-m.a[0].im}).re;
        assert!(((p-dc)/dc).abs()<1e-9,"{p} {dc}");
    }
}
