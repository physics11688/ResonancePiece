//! Compact regular-row runs: six contiguous vector loads, no gather.
use super::{Part,stencil};

pub(super) struct Run {
    start:usize,
    end:usize,
    offsets:Vec<i64>,
    gather:Option<Vec<i32>>,
    // Edge-major layout; for equal edge coefficients store a single value per cell.
    weights:Vec<f32>,
    uniform_edges:bool,
}
fn offsets(part:&Part,i:usize,irregular:bool)->Option<Vec<i64>>{
    let r=part.ptr[i]..part.ptr[i+1];
    if r.is_empty()||r.len()>16||(!irregular&&r.len()!=6){return None}
    Some(part.idx[r].iter().map(|&j|j as i64-i as i64).collect())
}
pub(super) fn runs(part:&Part)->Vec<Run>{runs_tiled(part,usize::MAX)}
pub(super) fn runs_tiled(part:&Part,tile:usize)->Vec<Run>{build_runs(part,tile,false)}
fn build_runs(part:&Part,tile:usize,irregular:bool)->Vec<Run>{
    let len=part.end-part.begin;
    let mut result=Vec::new();
    let mut i=0;
    while i+8<=len{
        let Some(o)=offsets(part,i,irregular) else{i+=1;continue};
        let mut end=i+1;
        let limit=if tile==usize::MAX{len}else{((i/tile+1).saturating_mul(tile)).min(len)};
        while end<limit && offsets(part,end,irregular).as_ref()==Some(&o){end+=1;}
        let end=i+(end-i)/8*8;
        if end==i{i+=1;continue}
        let uniform_edges=(i..end).all(|j|{
            let w=&part.w[part.ptr[j]..part.ptr[j+1]];
            w.iter().all(|x|x.to_bits()==w[0].to_bits())
        });
        let mut weights=Vec::with_capacity((end-i)*if uniform_edges{1}else{o.len()});
        for block in (i..end).step_by(8){
            for e in 0..if uniform_edges{1}else{o.len()}{
                for lane in 0..8{weights.push(part.w[part.ptr[block+lane]+e]);}
            }
        }
        result.push(Run{start:i,end,offsets:o,gather:None,weights,uniform_edges});
        i=end;
    }
    result
}
/// First cover all regular-offset runs (including non-six degree rows).
/// Optionally pack the remaining equal-degree groups into gather blocks.
pub(super) fn irregular_runs(part:&Part,tile:usize,gather:bool)->Vec<Run>{
    let runs=build_runs(part,tile,true);
    if !gather{return runs}
    let mut result=Vec::new();let mut cursor=0;
    let n=part.end-part.begin;
    let append_gap=|start:usize,end:usize,result:&mut Vec<Run>|{
        let mut i=start;
        while i+8<=end{
            let degree=part.ptr[i+1]-part.ptr[i];
            if degree==0||degree>16||(i..i+8).any(|j|part.ptr[j+1]-part.ptr[j]!=degree){
                i+=1;continue
            }
            let mut ids=Vec::with_capacity(degree*8);let mut weights=Vec::with_capacity(degree*8);
            for e in 0..degree{for lane in 0..8{
                let j=part.ptr[i+lane]+e;
                ids.push(part.idx[j]);weights.push(part.w[j]);
            }}
            if ids.iter().any(|&j|j>i32::MAX as u32){i+=1;continue}
            result.push(Run{start:i,end:i+8,offsets:vec![0;degree],
                gather:Some(ids.into_iter().map(|j|j as i32).collect()),weights,uniform_edges:false});
            i+=8;
        }
    };
    for r in runs{append_gap(cursor,r.start,&mut result);cursor=r.end;result.push(r);}
    append_gap(cursor,n,&mut result);result
}
pub(super) fn gather_cells(runs:&[Run])->usize{
    runs.iter().filter(|r|r.gather.is_some()).map(|r|r.end-r.start).sum()
}
pub(super) fn coverage(runs:&[Run])->(usize,usize){
    (runs.iter().map(|r|r.end-r.start).sum(),
     runs.iter().filter(|r|r.uniform_edges).map(|r|r.end-r.start).sum())
}
pub(super) fn advance(part:&Part,runs:&[Run],p:&[f32],a:&[f32],b:&[f32],
    c:&mut[f32],u:&[f32],z:&[f32],s:&[f32],d:f32,enabled:bool){
    let mut cursor=0;
    #[cfg(target_arch="x86_64")]
    if enabled && std::arch::is_x86_feature_detected!("avx2"){
        for run in runs{
            for i in cursor..run.start{c[i]=u[i]*b[i]-z[i]*a[i]+stencil(part,p,i)+d*s[i];}
            // Every row in this run has six validated local/halo indices
            // at the exact same offsets. Each eight-lane load is in bounds.
            unsafe{advance_run(run,p,a,b,c,u,z,s,d,None);}
            cursor=run.end;
        }
    }
    let _=(runs,enabled);
    for i in cursor..c.len(){c[i]=u[i]*b[i]-z[i]*a[i]+stencil(part,p,i)+d*s[i];}
}
#[cfg(target_arch="x86_64")]
#[target_feature(enable="avx2")]
unsafe fn advance_run(run:&Run,p:&[f32],a:&[f32],b:&[f32],c:&mut[f32],
    u:&[f32],z:&[f32],s:&[f32],d:f32,mut next_p:Option<&mut[f32]>)->bool{
    use std::arch::x86_64::*;
    let mut valid=true;
    let degree=run.offsets.len();
    let stride=if run.uniform_edges{8}else{8*degree};
    let drive=_mm256_set1_ps(d);
    for i in (run.start..run.end).step_by(8){
        let pi=_mm256_loadu_ps(p.as_ptr().add(i));
        let wbase=run.weights.as_ptr().add((i-run.start)/8*stride);
        let mut q=_mm256_setzero_ps();
        for e in 0..degree{
            let w=_mm256_loadu_ps(wbase.add(if run.uniform_edges{0}else{e*8}));
            let v=if let Some(ref indices)=run.gather{
                let idx=_mm256_loadu_si256(indices.as_ptr().add(e*8).cast());
                _mm256_i32gather_ps::<4>(p.as_ptr(),idx)
            }else{_mm256_loadu_ps(p.as_ptr().add((i as i64+run.offsets[e]) as usize))};
            q=_mm256_add_ps(q,_mm256_mul_ps(w,_mm256_sub_ps(v,pi)));
        }
        let ub=_mm256_mul_ps(_mm256_loadu_ps(u.as_ptr().add(i)),_mm256_loadu_ps(b.as_ptr().add(i)));
        let za=_mm256_mul_ps(_mm256_loadu_ps(z.as_ptr().add(i)),_mm256_loadu_ps(a.as_ptr().add(i)));
        let ds=_mm256_mul_ps(drive,_mm256_loadu_ps(s.as_ptr().add(i)));
        let v=_mm256_add_ps(_mm256_add_ps(_mm256_sub_ps(ub,za),q),ds);
        _mm256_storeu_ps(c.as_mut_ptr().add(i),v);
        if let Some(ref mut p)=next_p{
            let one=_mm256_set1_ps(1.);
            let rad=_mm256_sub_ps(one,_mm256_div_ps(_mm256_mul_ps(_mm256_set1_ps(4.),v),_mm256_set1_ps(super::super::C2)));
            let ok=_mm256_and_ps(_mm256_cmp_ps::<_CMP_GE_OQ>(rad,_mm256_setzero_ps()),_mm256_cmp_ps::<_CMP_LE_OQ>(rad,_mm256_set1_ps(f32::MAX)));
            valid &= _mm256_movemask_ps(ok)==255;
            let pressure=_mm256_div_ps(_mm256_mul_ps(_mm256_set1_ps(2.),v),_mm256_add_ps(one,_mm256_sqrt_ps(rad)));
            _mm256_storeu_ps(p.as_mut_ptr().add(i),pressure);
        }
    }
    valid
}
/// Remove duplicate CSR edges for rows handled by the contiguous vector kernel.
/// Only call when AVX2 is enabled and the contiguous runs are guaranteed to execute.
pub(super) fn compact(part:&mut Part,runs:&[Run])->usize{
    let n=part.end-part.begin;
    let mut ptr=vec![0];let mut idx=Vec::new();let mut w=Vec::new();
    let mut ri=0;
    for i in 0..n{
        while ri<runs.len()&&runs[ri].end<=i{ri+=1;}
        if ri==runs.len()||i<runs[ri].start{
            let r=part.ptr[i]..part.ptr[i+1];
            idx.extend_from_slice(&part.idx[r.clone()]);w.extend_from_slice(&part.w[r]);
        }
        ptr.push(idx.len());
    }
    let saved=(part.idx.len()-idx.len())*8;
    part.ptr=ptr;part.idx=idx;part.w=w;saved
}
pub(super) fn fused(part:&Part,runs:&[Run],p:&[f32],a:&[f32],b:&[f32],
    c:&mut[f32],u:&[f32],z:&[f32],s:&[f32],d:f32,next_p:&mut[f32])->bool{
    let mut cursor=0;let mut valid=true;
    #[cfg(target_arch="x86_64")]
    if std::arch::is_x86_feature_detected!("avx2"){
        for run in runs{
            for i in cursor..run.start{c[i]=u[i]*b[i]-z[i]*a[i]+stencil(part,p,i)+d*s[i];}
            valid &= super::simd::pressure(&c[cursor..run.start],&mut next_p[cursor..run.start],true).is_ok();
            valid &= unsafe{advance_run(run,p,a,b,c,u,z,s,d,Some(next_p))};
            cursor=run.end;
        }
    }
    for i in cursor..c.len(){c[i]=u[i]*b[i]-z[i]*a[i]+stencil(part,p,i)+d*s[i];}
    valid & super::simd::pressure(&c[cursor..],&mut next_p[cursor..],true).is_ok()
}
#[cfg(test)]mod tests{
    #[test]fn varying_degree_gather_and_contiguous(){
        use super::*;
        let n=64usize;
        let mut p=Part{begin:0,end:n,halo:vec![],publish:vec![],ptr:vec![0],idx:vec![],w:vec![]};
        for i in 0..n{
            let degree=if i<32{3}else{7};
            for e in 0..degree{
                let j=if i<32{i+e}else{(i*3+e*7)%n};
                p.idx.push(j as u32);p.w.push(0.001*(i+e+1) as f32);
            }
            p.ptr.push(p.idx.len());
        }
        let runs=irregular_runs(&p,usize::MAX,true);
        assert_eq!(coverage(&runs).0,n);assert_eq!(gather_cells(&runs),32);
        let v:Vec<_>=(0..n).map(|i|i as f32*0.0001).collect();
        let a=vec![0.001;n];let b=vec![0.002;n];let u=vec![1.98;n];let z=vec![0.98;n];let s=vec![0.03;n];
        let mut x=vec![0.;n];let mut y=x.clone();let mut pressure=x.clone();
        advance(&p,&runs,&v,&a,&b,&mut x,&u,&z,&s,0.0003,false);
        assert!(fused(&p,&runs,&v,&a,&b,&mut y,&u,&z,&s,0.0003,&mut pressure));
        assert_eq!(x,y);
        if super::super::simd::available(){compact(&mut p,&runs);assert!(fused(&p,&runs,&v,&a,&b,&mut y,&u,&z,&s,0.0003,&mut pressure));assert_eq!(x,y);}
    }
    use super::*;
    #[test]fn ordered_contiguous_and_fallback(){
        let n=49;
        for equal in [true,false]{
            let mut part=Part{begin:0,end:n,halo:vec![],publish:vec![],ptr:vec![0],idx:vec![],w:vec![]};
            for i in 0..n{
                for delta in [-3i64,-2,-1,1,2,3]{
                    let j=i as i64+delta;
                    if j>=0&&j<n as i64{
                        part.idx.push(j as u32);
                        part.w.push(if equal{0.02+i as f32*0.001}else{0.02+(i as i64+delta+3) as f32*0.001});
                    }
                }
                part.ptr.push(part.idx.len());
            }
            let p:Vec<_>=(0..n).map(|i|((i*13%19) as f32-9.)*0.0001).collect();
            let a:Vec<_>=p.iter().map(|x|x*0.7).collect();
            let b:Vec<_>=p.iter().map(|x|x*1.1).collect();
            let u=vec![1.98;n];let z=vec![0.98;n];let s=vec![0.03;n];
            let mut c=vec![0.;n];let mut v=c.clone();
            let runs=runs(&part);let (cells,compressed)=coverage(&runs);
            assert_eq!(cells,40);assert_eq!(compressed,if equal{40}else{0});
            advance(&part,&runs,&p,&a,&b,&mut c,&u,&z,&s,0.0003,false);
            advance(&part,&runs,&p,&a,&b,&mut v,&u,&z,&s,0.0003,true);
            assert_eq!(c.iter().map(|x|x.to_bits()).collect::<Vec<_>>(),v.iter().map(|x|x.to_bits()).collect::<Vec<_>>());
            let mut q=vec![0.;n];let mut expected=q.clone();
            super::super::simd::pressure(&c,&mut expected,false).unwrap();
            assert!(fused(&part,&runs,&p,&a,&b,&mut v,&u,&z,&s,0.0003,&mut q));
            assert_eq!(c,v);assert_eq!(q,expected);
            if super::super::simd::available(){assert!(compact(&mut part,&runs)>0);assert!(fused(&part,&runs,&p,&a,&b,&mut v,&u,&z,&s,0.0003,&mut q));assert_eq!(c,v);assert_eq!(q,expected);}
        }
    }
}
