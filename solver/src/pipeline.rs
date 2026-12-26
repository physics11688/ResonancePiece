//! Double-buffered pressure publication: one barrier per time step.
//! No unsafe shared memory; every worker owns its state and publishes atomically.
//! Original two-barrier implementation remains available for A/B testing.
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
    // Mesh indices fit signed 32-bit by construction of the legacy binary reader.
    let indices:Vec<u32>=mesh.idx.iter().map(|&i|i as u32).collect();
    let p:[Vec<AtomicU32>;2]=std::array::from_fn(|_|(0..n).map(|_|AtomicU32::new(0)).collect());
    let bad:[AtomicBool;2]=std::array::from_fn(|_|AtomicBool::new(false));
    let barrier=Barrier::new(workers);
    let drive:Vec<_>=(0..mesh.steps).map(|t|source(t,mesh.steps,mesh.dt)).collect();
    let avx2=simd::available() && std::env::var_os("TRUMPETFORGE_SCALAR").is_none();
    let local_reads=std::env::var_os("TRUMPETFORGE_SHARED_READS").is_none();
    eprintln!("pipeline_workers={workers} pressure_avx2={avx2} local_reads={local_reads}");
    let samples=thread::scope(|scope|{
        let mut jobs=Vec::new();
        for worker in 0..workers{
            let begin=worker*n/workers;let end=(worker+1)*n/workers;
            let (mesh,u,z,p,bad,barrier,drive,indices)=(&mesh,&u,&z,&p,&bad,&barrier,&drive,&indices);
            jobs.push(scope.spawn(move||{
                let len=end-begin;let mut a=vec![0.0_f32;len];let mut b=a.clone();let mut c=a.clone();
                let mut local_p=a.clone();let mut next_p=a.clone();
                let owns=(begin..end).contains(&mesh.mic);
                let mut samples=if owns{Vec::with_capacity(mesh.steps)}else{Vec::new()};
                for (t,&d) in drive.iter().enumerate(){
                    let curr=t&1;let next=curr^1;
                    if owns{samples.push(local_p[mesh.mic-begin]);}
                    for i in begin..end{
                        let li=i-begin;let pi=local_p[li];let mut q=0.0_f32;
                        let r=mesh.ptr[i]..mesh.ptr[i+1];
                        for (&j,&w) in indices[r.clone()].iter().zip(&mesh.w[r]){
                            let j=j as usize;
                            let v=if local_reads && (begin..end).contains(&j){local_p[j-begin]}
                                else{f32::from_bits(p[curr][j].load(Ordering::Relaxed))};
                            q+=w*(v-pi);
                        }
                        c[li]=u[i]*b[li]-z[i]*a[li]+q+d*mesh.s[i];
                    }
                    if simd::pressure(&c,&mut next_p,avx2).is_err(){bad[next].store(true,Ordering::Relaxed);}
                    for (i,&v) in next_p.iter().enumerate(){p[next][begin+i].store(v.to_bits(),Ordering::Relaxed);}
                    // All reads of curr and all writes of next precede the barrier.
                    // Two distinct sticky flags prevent a fast worker reporting a
                    // later failure from causing a slow worker to exit early.
                    barrier.wait();
                    if bad[next].load(Ordering::Relaxed){break}
                    std::mem::swap(&mut a,&mut b);std::mem::swap(&mut b,&mut c);
                    std::mem::swap(&mut local_p,&mut next_p);
                }
                samples
            }));
        }
        jobs.into_iter().flat_map(|j|j.join().expect("pipeline worker panicked")).collect::<Vec<_>>()
    });
    if bad.iter().any(|b|b.load(Ordering::Relaxed))||samples.len()!=mesh.steps{return Err("pipeline diverged or incomplete".into())}
    for v in samples{out.write_all(&v.to_le_bytes())?;}out.flush()?;Ok(())
}
#[cfg(test)]mod tests{
    use super::*;
    fn fixture()->Mesh{Mesh{steps:200,mic:2,dt:4e-6,ptr:vec![0,1,3,4],idx:vec![1,0,2,1],w:vec![1.;4],v:vec![1.;3],d:vec![0.001;3],s:vec![1.,0.,0.]}}
    #[test]fn bitwise_parity(){
        let mut a=Vec::new();let mut b=Vec::new();
        super::super::solve(fixture(),0.004,&mut a).unwrap();
        solve(fixture(),0.004,2,&mut b).unwrap();
        assert_eq!(a,b);
    }
    #[test]fn divergent_workers_exit(){
        let mut m=fixture();m.s[0]=f32::MAX;
        assert!(solve(m,0.004,2,Vec::new()).is_err());
    }
}
