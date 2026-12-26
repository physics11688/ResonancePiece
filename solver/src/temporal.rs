//! Exact multi-step overlapping partitions. Exchange two state levels once per block.
//! Extra halo layers trade redundant work for fewer global barriers.
use super::{Mesh,Result,C,source,simd};
use std::{io::Write,sync::{atomic::{AtomicBool,AtomicU32,Ordering}},thread};
struct Tile{begin:usize,owned:usize,ids:Vec<usize>,ends:Vec<usize>,ptr:Vec<usize>,idx:Vec<usize>,w:Vec<f32>}
fn tiles(m:&Mesh,workers:usize,depth:usize)->Vec<Tile>{
    let n=m.v.len();let mut result=Vec::new();
    for worker in 0..workers{
        let begin=worker*n/workers;let end=(worker+1)*n/workers;
        let mut ids:Vec<_>=(begin..end).collect();
        let mut map=vec![usize::MAX;n];
        for (i,&j) in ids.iter().enumerate(){map[j]=i;}
        let owned=ids.len();let mut ends=vec![owned];let mut first=0;
        for _ in 0..depth{
            let stop=ids.len();
            for i in first..stop{
                let j=ids[i];
                for &k in &m.idx[m.ptr[j]..m.ptr[j+1]]{
                    if map[k]==usize::MAX{map[k]=ids.len();ids.push(k);}
                }
            }
            first=stop;ends.push(ids.len());
        }
        let mut ptr=vec![0];let mut idx=Vec::new();let mut w=Vec::new();
        for &j in &ids[..ends[depth-1]]{
            let r=m.ptr[j]..m.ptr[j+1];
            idx.extend(m.idx[r.clone()].iter().map(|&k|map[k]));w.extend_from_slice(&m.w[r]);ptr.push(idx.len());
        }
        result.push(Tile{begin,owned,ids,ends,ptr,idx,w});
    }
    result
}
pub fn solve(mut m:Mesh,h:f64,workers:usize,depth:usize,mut out:impl Write)->Result<()>{
    if !h.is_finite()||h<=0.||!(1..=4).contains(&depth){return Err("invalid temporal configuration".into())}
    let n=m.v.len();let workers=workers.clamp(1,n);
    let k=(C*m.dt/h).powi(2);let mut u=vec![0.;n];let mut z=u.clone();
    for i in 0..n{
        let den=1.+m.d[i];u[i]=2./den;z[i]=(1.-m.d[i])/den;
        for j in m.ptr[i]..m.ptr[i+1]{
            m.w[j]=(m.w[j] as f64*k/m.v[i] as f64/den as f64) as f32;
            if !m.w[j].is_finite(){return Err("nonfinite weight".into())}
        }
    }
    let tiles=tiles(&m,workers,depth);
    let mut needed=vec![false;n];
    for tile in &tiles{for &j in &tile.ids[tile.owned..]{needed[j]=true;}}
    let mut slots=vec![usize::MAX;n];let mut count=0;
    for (i,&yes) in needed.iter().enumerate(){if yes{slots[i]=count;count+=1;}}
    let shared:[Vec<(AtomicU32,AtomicU32)>;2]=std::array::from_fn(|_|(0..count).map(|_|(AtomicU32::new(0),AtomicU32::new(0))).collect());
    let bad:[AtomicBool;2]=std::array::from_fn(|_|AtomicBool::new(false));let barrier=super::runtime::Sync::new(workers);
    let drive:Vec<_>=(0..m.steps).map(|t|source(t,m.steps,m.dt)).collect();
    let avx2=simd::available()&&std::env::var_os("TRUMPETFORGE_SCALAR").is_none();
    let vector=avx2&&std::env::var_os("TRUMPETFORGE_TEMPORAL_SIMD").is_some();
    let tile_size=if std::env::var_os("TRUMPETFORGE_L2_TILE").is_some(){super::runtime::cache_cells(workers)}else{usize::MAX};
    let kernels:Vec<Vec<_>>=tiles.iter().map(|t|if vector{(0..depth).map(|i|super::halo::TemporalKernel::new(&t.ptr,&t.idx,&t.w,t.ends[i],tile_size)).collect()}else{Vec::new()}).collect();
    let vector_cells:usize=kernels.iter().map(|k|k.first().map_or(0,|v|v.cells())).sum();
    eprintln!("temporal_vector={vector} vector_owned_cells={vector_cells}/{n}");
    eprintln!("temporal_workers={workers} block_steps={depth} shared_cells={count} expanded_cells={}",tiles.iter().map(|t|t.ids.len()).sum::<usize>());
    let samples=thread::scope(|scope|{
        let mut jobs=Vec::new();
        for (worker,(tile,kernels)) in tiles.iter().zip(&kernels).enumerate(){
            let (m,u,z,slots,shared,bad,barrier,drive)=(&m,&u,&z,&slots,&shared,&bad,&barrier,&drive);
            jobs.push(scope.spawn(move||{
                super::runtime::pin(worker);
                let n=tile.ids.len();let mut a=vec![0.;n];let mut b=a.clone();let mut c=a.clone();let mut p=a.clone();
                let u:Vec<_>=tile.ids.iter().map(|&j|u[j]).collect();
                let z:Vec<_>=tile.ids.iter().map(|&j|z[j]).collect();
                let s:Vec<_>=tile.ids.iter().map(|&j|m.s[j]).collect();
                let owns=(tile.begin..tile.begin+tile.owned).contains(&m.mic);
                let mut samples=if owns{Vec::with_capacity(m.steps)}else{Vec::new()};
                let publish:Vec<_>=tile.ids[..tile.owned].iter().enumerate().filter_map(|(i,&j)|(slots[j]!=usize::MAX).then_some((i,slots[j]))).collect();
                for (block,ds) in drive.chunks(depth).enumerate(){
                    let curr=block&1;let next=curr^1;let k=ds.len();
                    for i in tile.owned..tile.ends[k]{
                        let (x,y)=&shared[curr][slots[tile.ids[i]]];
                        a[i]=f32::from_bits(x.load(Ordering::Relaxed));b[i]=f32::from_bits(y.load(Ordering::Relaxed));
                    }
                    for (t,&d) in ds.iter().enumerate(){
                        let extent=tile.ends[k-t];let active=tile.ends[k-t-1];
                        if simd::pressure(&b[..extent],&mut p[..extent],avx2).is_err(){bad[next].store(true,Ordering::Relaxed);}
                        if owns{samples.push(p[m.mic-tile.begin]);}
                        if vector{kernels[k-t-1].advance(&p[..extent],&a,&b,&mut c,&u,&z,&s,d);}else{for i in 0..active{
                            let pi=p[i];let mut q=0.;
                            for j in tile.ptr[i]..tile.ptr[i+1]{q+=tile.w[j]*(p[tile.idx[j]]-pi);}
                            c[i]=u[i]*b[i]-z[i]*a[i]+q+d*s[i];
                        }}
                        std::mem::swap(&mut a,&mut b);std::mem::swap(&mut b,&mut c);
                    }
                    // Check the final owned state too, including the last block.
                    if simd::pressure(&b[..tile.owned],&mut p[..tile.owned],avx2).is_err(){bad[next].store(true,Ordering::Relaxed);}
                    for &(i,j) in &publish{
                        shared[next][j].0.store(a[i].to_bits(),Ordering::Relaxed);
                        shared[next][j].1.store(b[i].to_bits(),Ordering::Relaxed);
                    }
                    barrier.wait();
                    if bad[next].load(Ordering::Relaxed){break}
                }
                samples
            }));
        }
        jobs.into_iter().flat_map(|j|j.join().expect("temporal worker panicked")).collect::<Vec<_>>()
    });
    if bad.iter().any(|b|b.load(Ordering::Relaxed))||samples.len()!=m.steps{return Err("temporal solver diverged or incomplete".into())}
    for x in samples{out.write_all(&x.to_le_bytes())?;}out.flush()?;Ok(())
}
#[cfg(test)]mod tests{
    use super::*;
    fn mesh()->Mesh{
        let n=33usize;let mut ptr=vec![0];let mut idx=Vec::new();let mut w=Vec::new();
        for i in 0..n{
            for j in 0..n{if i!=j&&i.abs_diff(j)<=3{idx.push(j);w.push(0.125);}}
            ptr.push(idx.len());
        }
        let mut s=vec![0.;n];s[10]=1.;
        Mesh{steps:257,mic:23,dt:4e-6,ptr,idx,w,v:vec![1.;n],d:vec![0.001;n],s}
    }
    #[test]fn overlap_and_partial_final_block(){
        let mut a=Vec::new();super::super::solve(mesh(),0.004,&mut a).unwrap();
        for workers in [2,3,4]{for depth in [1,2,3,4]{let mut b=Vec::new();solve(mesh(),0.004,workers,depth,&mut b).unwrap();assert_eq!(a,b);}}
    }
}
