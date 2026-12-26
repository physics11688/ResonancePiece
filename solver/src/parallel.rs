//! Persistent CPU workers, no external crates. Each worker owns its local state.
use super::{Mesh,Result,C,source,simd};
use std::{io::Write,sync::{Barrier,atomic::{AtomicBool,AtomicU32,Ordering}},thread};
pub fn solve(mut mesh:Mesh,h:f64,workers:usize,mut out:impl Write)->Result<()>{
    if !h.is_finite()||h<=0.{return Err("invalid spacing".into())}
    let n=mesh.v.len();let workers=workers.clamp(1,n);
    let k=(C*mesh.dt/h).powi(2);
    let mut u=vec![0.0_f32;n];let mut z=u.clone();
    for i in 0..n{
        let denom=1.+mesh.d[i];u[i]=2./denom;z[i]=(1.-mesh.d[i])/denom;
        for j in mesh.ptr[i]..mesh.ptr[i+1]{
            mesh.w[j]=(mesh.w[j] as f64*k/mesh.v[i] as f64/denom as f64) as f32;
            if !mesh.w[j].is_finite(){return Err("nonfinite weight".into())}
        }
    }
    let p:Vec<_>=(0..n).map(|_|AtomicU32::new(0)).collect();
    let barrier=Barrier::new(workers);let bad=AtomicBool::new(false);
    let drive:Vec<_>=(0..mesh.steps).map(|t|source(t,mesh.steps,mesh.dt)).collect();
    let avx2=simd::available() && std::env::var_os("TRUMPETFORGE_SCALAR").is_none();
    eprintln!("parallel_workers={workers} pressure_avx2={avx2}");
    let samples=thread::scope(|scope|{
        let mut jobs=Vec::new();
        for worker in 0..workers{
            let begin=worker*n/workers;let end=(worker+1)*n/workers;
            let (mesh,u,z,p,barrier,bad,drive)=(&mesh,&u,&z,&p,&barrier,&bad,&drive);
            jobs.push(scope.spawn(move||{
                let len=end-begin;let mut a=vec![0.0_f32;len];let mut b=a.clone();let mut c=a.clone();let mut local_p=a.clone();
                let owns=(begin..end).contains(&mesh.mic);
                let mut samples=if owns{Vec::with_capacity(mesh.steps)}else{Vec::new()};
                for &d in drive{
                    if simd::pressure(&b,&mut local_p,avx2).is_err(){bad.store(true,Ordering::Relaxed);}
                    for (i,&pressure) in local_p.iter().enumerate(){
                        p[begin+i].store(pressure.to_bits(),Ordering::Relaxed);
                    }
                    barrier.wait();
                    if bad.load(Ordering::Relaxed){break}
                    if owns{samples.push(p[mesh.mic].load(Ordering::Relaxed));}
                    for i in begin..end{
                        let pi=local_p[i-begin];let mut q=0.0_f32;
                        for j in mesh.ptr[i]..mesh.ptr[i+1]{
                            q+=mesh.w[j]*(f32::from_bits(p[mesh.idx[j]].load(Ordering::Relaxed))-pi);
                        }
                        c[i-begin]=u[i]*b[i-begin]-z[i]*a[i-begin]+q+d*mesh.s[i];
                    }
                    // All neighbor reads complete before any worker publishes the next pressure.
                    barrier.wait();
                    std::mem::swap(&mut a,&mut b);std::mem::swap(&mut b,&mut c);
                }
                if b.iter().any(|x|!x.is_finite()){bad.store(true,Ordering::Relaxed);}
                samples
            }));
        }
        jobs.into_iter().flat_map(|j|j.join().expect("solver worker panicked")).collect::<Vec<_>>()
    });
    if bad.load(Ordering::Relaxed)||samples.len()!=mesh.steps{return Err("parallel solver diverged or incomplete".into())}
    for v in samples{out.write_all(&v.to_le_bytes())?;}out.flush()?;Ok(())
}
