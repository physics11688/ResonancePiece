//! Halo exchange: compact local graph, shared publication only for cross-partition cells.
//! One barrier per step, no atomics or partition branches in the stencil inner loop.
use super::{Mesh,Result,C,source,simd};
use std::{io::Write,sync::{atomic::{AtomicBool,AtomicU32,Ordering}},thread};

mod vector;
mod contiguous;
mod layout;
mod packed;

struct Part {
    begin:usize,end:usize,halo:Vec<usize>,publish:Vec<(usize,usize)>,
    ptr:Vec<usize>,idx:Vec<u32>,w:Vec<f32>,
}
fn partition(mesh:&Mesh,cuts:&[usize])->Vec<Part>{
    let workers=cuts.len()-1;
    let n=mesh.v.len();
    let mut needed=vec![false;n];
    let mut parts=Vec::with_capacity(workers);
    for worker in 0..workers{
        let begin=cuts[worker];let end=cuts[worker+1];
        let offset=mesh.ptr[begin];let stop=mesh.ptr[end];
        let mut halo:Vec<_>=mesh.idx[offset..stop].iter().copied()
            .filter(|j|!(begin..end).contains(j)).collect();
        halo.sort_unstable();halo.dedup();
        for &j in &halo{needed[j]=true;}
        let len=end-begin;
        let idx=mesh.idx[offset..stop].iter().map(|&j|{
            if (begin..end).contains(&j){(j-begin) as u32}
            else{(len+halo.binary_search(&j).unwrap()) as u32}
        }).collect();
        parts.push(Part{begin,end,halo,publish:Vec::new(),
            ptr:mesh.ptr[begin..=end].iter().map(|&p|p-offset).collect(),
            idx,w:mesh.w[offset..stop].to_vec()});
    }
    // Compress the publication space to only cells read by another partition.
    let mut slot=vec![usize::MAX;n];let mut count=0;
    for (i,&yes) in needed.iter().enumerate(){if yes{slot[i]=count;count+=1;}}
    for part in &mut parts{
        for (i,&s) in slot[part.begin..part.end].iter().enumerate(){
            if s!=usize::MAX{part.publish.push((i,s));}
        }
        for j in &mut part.halo{*j=slot[*j];}
    }
    parts
}
fn stencil(part:&Part,p:&[f32],i:usize)->f32{
    let pi=p[i];let r=part.ptr[i]..part.ptr[i+1];
    let idx=&part.idx[r.clone()];let w=&part.w[r];
    let mut q=0.0_f32;
    // Keep the original CSR accumulation order; do not use fused or reassociated arithmetic.
    if idx.len()==6{
        q+=w[0]*(p[idx[0] as usize]-pi);
        q+=w[1]*(p[idx[1] as usize]-pi);
        q+=w[2]*(p[idx[2] as usize]-pi);
        q+=w[3]*(p[idx[3] as usize]-pi);
        q+=w[4]*(p[idx[4] as usize]-pi);
        q+=w[5]*(p[idx[5] as usize]-pi);
    }else{
        for (&j,&w) in idx.iter().zip(w){q+=w*(p[j as usize]-pi);}
    }
    q
}
pub fn solve(mut mesh:Mesh,h:f64,workers:usize,mut out:impl Write)->Result<()>{
    if !h.is_finite()||h<=0.{return Err("invalid spacing".into())}
    let n=mesh.v.len();let workers=workers.clamp(1,n);
    let reorder=std::env::var_os("TRUMPETFORGE_REORDER").is_some();
    let aware=std::env::var_os("TRUMPETFORGE_CACHE_CUTS").is_some();
    let degree_layout=std::env::var_os("TRUMPETFORGE_DEGREE_LAYOUT").is_some();
    if degree_layout{layout::reorder_by(&mut mesh,workers,true);}else if reorder{layout::reorder(&mut mesh,workers);}
    let cuts=layout::cuts(&mesh,workers,aware);
    let k=(C*mesh.dt/h).powi(2);
    let mut u=vec![0.0_f32;n];let mut z=u.clone();
    for i in 0..n{
        let denom=1.+mesh.d[i];u[i]=2./denom;z[i]=(1.-mesh.d[i])/denom;
        for j in mesh.ptr[i]..mesh.ptr[i+1]{
            mesh.w[j]=(mesh.w[j] as f64*k/mesh.v[i] as f64/denom as f64) as f32;
            if !mesh.w[j].is_finite(){return Err("nonfinite weight".into())}
        }
    }
    let mut parts=partition(&mesh,&cuts);
    let slots:usize=parts.iter().map(|p|p.publish.len()).sum();
    let reads:usize=parts.iter().map(|p|p.halo.len()).sum();
    let p:[Vec<AtomicU32>;2]=std::array::from_fn(|_|(0..slots).map(|_|AtomicU32::new(0)).collect());
    let bad:[AtomicBool;2]=std::array::from_fn(|_|AtomicBool::new(false));
    let barrier=super::runtime::Sync::new(workers);
    let drive:Vec<_>=(0..mesh.steps).map(|t|source(t,mesh.steps,mesh.dt)).collect();
    let avx2=simd::available() && std::env::var_os("TRUMPETFORGE_SCALAR").is_none();
    let vector_enabled=avx2 && std::env::var_os("TRUMPETFORGE_VECTOR_STENCIL").is_some();
    let contiguous_enabled=avx2 && std::env::var_os("TRUMPETFORGE_CONTIGUOUS").is_some();
    let tile=if std::env::var_os("TRUMPETFORGE_L2_TILE").is_some(){super::runtime::cache_cells(workers)}else{usize::MAX};
    let irregular=std::env::var_os("TRUMPETFORGE_IRREGULAR").is_some();
    let gather=std::env::var_os("TRUMPETFORGE_HYBRID_GATHER").is_some();
    let packed_mixed=avx2&&std::env::var_os("TRUMPETFORGE_PACKED_MIXED").is_some();
    let manual=std::env::var_os("TRUMPETFORGE_MANUAL_GATHER").is_some();
    let mixed:Vec<_>=parts.iter().map(|p|packed_mixed.then(||packed::Packed::build(p))).collect();
    let runs:Vec<_>=parts.iter().map(|p|if contiguous_enabled&&!packed_mixed{
        if irregular{contiguous::irregular_runs(p,tile,gather)}else{contiguous::runs_tiled(p,tile)}
    }else{Vec::new()}).collect();
    let gather_cells:usize=runs.iter().map(|r|contiguous::gather_cells(r)).sum();
    let contiguous_cells:usize=runs.iter().map(|r|contiguous::coverage(r).0).sum();
    let compressed_cells:usize=runs.iter().map(|r|contiguous::coverage(r).1).sum();
    let packed:Vec<_>=parts.iter().map(|p|if vector_enabled&&!contiguous_enabled&&!packed_mixed{vector::blocks(p)}else{Vec::new()}).collect();
    let vector_cells:usize=packed.iter().map(|v|v.len()*8).sum();
    let fused=contiguous_enabled && std::env::var_os("TRUMPETFORGE_FUSED").is_some();
    let compact=contiguous_enabled && std::env::var_os("TRUMPETFORGE_COMPACT").is_some();
    let saved:usize=if packed_mixed{parts.iter_mut().zip(&mixed).map(|(p,k)|k.as_ref().unwrap().compact(p)).sum()}else if compact{parts.iter_mut().zip(&runs).map(|(p,r)|contiguous::compact(p,r)).sum()}else{0};
    if packed_mixed{eprintln!("mixed_cells={}/{} packed_bytes={} linear_edges={} narrow_edges={} manual={manual} degree_layout={degree_layout}",mixed.iter().flatten().map(|x|x.cells).sum::<usize>(),n,mixed.iter().flatten().map(|x|x.bytes).sum::<usize>(),mixed.iter().flatten().map(|x|x.linear).sum::<usize>(),mixed.iter().flatten().map(|x|x.narrow).sum::<usize>());}
    // Original graph and volume/damping arrays are no longer needed after packing.
    let Mesh{steps,mic,s,ptr,idx,w,v,d,dt:_}=mesh;
    drop((ptr,idx,w,v,d));
    eprintln!("halo_workers={workers} pressure_avx2={avx2} shared_cells={slots} halo_reads_per_step={reads} vector_cells={vector_cells}/{n} contiguous_cells={contiguous_cells}/{n} compressed_cells={compressed_cells}/{n} hybrid_gather_cells={gather_cells}/{n} compact_saved_bytes={saved} fused={fused} reordered={reorder} cache_cuts={cuts:?}");
    let samples=thread::scope(|scope|{
        let mut jobs=Vec::new();
        for (worker,(((part,blocks),runs),mixed)) in parts.iter().zip(&packed).zip(&runs).zip(&mixed).enumerate(){
            let (s,u,z,p,bad,barrier,drive)=(&s,&u,&z,&p,&bad,&barrier,&drive);
            jobs.push(scope.spawn(move||{
                super::runtime::pin(worker);
                let len=part.end-part.begin;
                let mut a=vec![0.0_f32;len];let mut b=a.clone();let mut c=a.clone();
                let mut local_p=vec![0.0_f32;len+part.halo.len()];let mut next_p=local_p.clone();
                let owns=(part.begin..part.end).contains(&mic);
                let mut samples=if owns{Vec::with_capacity(steps)}else{Vec::new()};
                let u=&u[part.begin..part.end];let z=&z[part.begin..part.end];let s=&s[part.begin..part.end];
                for (t,&d) in drive.iter().enumerate(){
                    let curr=t&1;let next=curr^1;
                    for (dest,&j) in local_p[len..].iter_mut().zip(&part.halo){
                        *dest=f32::from_bits(p[curr][j].load(Ordering::Relaxed));
                    }
                    if owns{samples.push(local_p[mic-part.begin]);}
                    if let Some(mixed)=mixed{
                        if !mixed.step(part,&local_p,&a,&b,&mut c,u,z,s,d,&mut next_p[..len],manual){bad[next].store(true,Ordering::Relaxed);}
                    }else if fused{
                        if !contiguous::fused(part,runs,&local_p,&a,&b,&mut c,u,z,s,d,&mut next_p[..len]){bad[next].store(true,Ordering::Relaxed);}
                    }else if contiguous_enabled{
                        contiguous::advance(part,runs,&local_p,&a,&b,&mut c,u,z,s,d,true);
                    }else if vector_enabled{
                        vector::advance(part,blocks,&local_p,&a,&b,&mut c,u,z,s,d,true);
                    }else{
                        for i in 0..len{
                            let q=stencil(part,&local_p,i);
                            c[i]=u[i]*b[i]-z[i]*a[i]+q+d*s[i];
                        }
                    }
                    if !packed_mixed && !fused && simd::pressure(&c,&mut next_p[..len],avx2).is_err(){bad[next].store(true,Ordering::Relaxed);}
                    for &(i,j) in &part.publish{p[next][j].store(next_p[i].to_bits(),Ordering::Relaxed);}
                    // Both halo reads and next-halo writes finish before swapping buffers.
                    barrier.wait();
                    if bad[next].load(Ordering::Relaxed){break}
                    std::mem::swap(&mut a,&mut b);std::mem::swap(&mut b,&mut c);
                    std::mem::swap(&mut local_p,&mut next_p);
                }
                samples
            }));
        }
        jobs.into_iter().flat_map(|j|j.join().expect("halo worker panicked")).collect::<Vec<_>>()
    });
    if bad.iter().any(|b|b.load(Ordering::Relaxed))||samples.len()!=steps{return Err("halo solver diverged or incomplete".into())}
    for v in samples{out.write_all(&v.to_le_bytes())?;}out.flush()?;Ok(())
}
#[cfg(test)]mod tests{
    use super::*;
    fn fixture()->Mesh{
        // Nine-node complete graph: variable-length fallback (>6 links), nonuniform coefficients,
        // remote reads from every partition, and a nonzero source.
        let n=9;let mut ptr=vec![0];let mut idx=Vec::new();let mut w=Vec::new();
        for i in 0..n{
            for j in 0..n{if i!=j{idx.push(j);w.push(0.125+(i+j) as f32/64.);}}
            ptr.push(idx.len());
        }
        let mut s=vec![0.;n];s[0]=1.;
        Mesh{steps:257,mic:8,dt:4e-6,ptr,idx,w,v:vec![1.;n],d:vec![0.001;n],s}
    }
    #[test]fn irregular_graph_parity(){
        let mut a=Vec::new();super::super::solve(fixture(),0.004,&mut a).unwrap();
        assert!(a.iter().any(|&v|v!=0));
        for workers in [1,2,3,4,9]{
            let mut b=Vec::new();solve(fixture(),0.004,workers,&mut b).unwrap();assert_eq!(a,b);
        }
    }
    #[test]fn divergent_workers_exit(){
        let mut m=fixture();m.s[0]=f32::MAX;
        assert!(solve(m,0.004,4,Vec::new()).is_err());
    }
}

pub(super) struct TemporalKernel{part:Part,runs:Vec<contiguous::Run>}
impl TemporalKernel{
    pub(super) fn new(ptr:&[usize],idx:&[usize],w:&[f32],active:usize,tile:usize)->Self{
        let stop=ptr[active];
        let part=Part{begin:0,end:active,halo:vec![],publish:vec![],ptr:ptr[..=active].to_vec(),
            idx:idx[..stop].iter().map(|&j|u32::try_from(j).expect("local index")).collect(),w:w[..stop].to_vec()};
        let runs=contiguous::runs_tiled(&part,tile);
        Self{part,runs}
    }
    pub(super) fn cells(&self)->usize{contiguous::coverage(&self.runs).0}
    pub(super) fn advance(&self,p:&[f32],a:&[f32],b:&[f32],c:&mut[f32],u:&[f32],z:&[f32],s:&[f32],d:f32){
        let n=self.part.end;
        contiguous::advance(&self.part,&self.runs,p,&a[..n],&b[..n],&mut c[..n],&u[..n],&z[..n],&s[..n],d,true);
    }
}
