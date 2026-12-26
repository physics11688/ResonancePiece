//! Ordered AVX2 stencil for consecutive groups of eight six-edge rows.
//! Same per-cell FP operations as the scalar recurrence; no FMA or fast-math.
use super::{stencil,Part};
#[derive(Debug)]
pub(super) struct Block {
    pub(super) start:usize,
    pub(super) idx:[[i32;8];6],
    pub(super) w:[[f32;8];6],
}
pub(super) fn blocks(part:&Part)->Vec<Block>{
    let mut result=Vec::new();
    let len=part.end-part.begin;
    let mut i=0;
    while i+8<=len{
        if (i..i+8).all(|j|part.ptr[j+1]-part.ptr[j]==6)
            && (i..i+8).all(|j|part.idx[part.ptr[j]..part.ptr[j+1]].iter().all(|&x|x<=i32::MAX as u32)){
            let mut b=Block{start:i,idx:[[0;8];6],w:[[0.;8];6]};
            for lane in 0..8{
                for edge in 0..6{
                    let k=part.ptr[i+lane]+edge;
                    b.idx[edge][lane]=part.idx[k] as i32;
                    b.w[edge][lane]=part.w[k];
                }
            }
            result.push(b);i+=8;
        }else{i+=1;}
    }
    result
}
pub(super) fn advance(part:&Part,blocks:&[Block],p:&[f32],a:&[f32],b:&[f32],
    c:&mut[f32],u:&[f32],z:&[f32],s:&[f32],d:f32,enabled:bool){
    let mut cursor=0;
    #[cfg(target_arch="x86_64")]
    if enabled && std::arch::is_x86_feature_detected!("avx2"){
        for block in blocks{
            for i in cursor..block.start{
                c[i]=u[i]*b[i]-z[i]*a[i]+stencil(part,p,i)+d*s[i];
            }
            // SAFETY: blocks are built from validated CSR indices, each covers
            // eight consecutive in-range cells and all referenced local/halo
            // indices are nonnegative and in p. CPU feature checked above.
            unsafe{advance8(block,p,a,b,c,u,z,s,d);}
            cursor=block.start+8;
        }
    }
    let _=(blocks,enabled);
    for i in cursor..c.len(){
        c[i]=u[i]*b[i]-z[i]*a[i]+stencil(part,p,i)+d*s[i];
    }
}
#[cfg(target_arch="x86_64")]
#[target_feature(enable="avx2")]
unsafe fn advance8(block:&Block,p:&[f32],a:&[f32],b:&[f32],c:&mut[f32],
    u:&[f32],z:&[f32],s:&[f32],d:f32){
    use std::arch::x86_64::*;
    let i=block.start;
    let pi=_mm256_loadu_ps(p.as_ptr().add(i));
    let mut q=_mm256_setzero_ps();
    for edge in 0..6{
        let idx=_mm256_loadu_si256(block.idx[edge].as_ptr().cast());
        let w=_mm256_loadu_ps(block.w[edge].as_ptr());
        let v=_mm256_i32gather_ps::<4>(p.as_ptr(),idx);
        q=_mm256_add_ps(q,_mm256_mul_ps(w,_mm256_sub_ps(v,pi)));
    }
    let ub=_mm256_mul_ps(_mm256_loadu_ps(u.as_ptr().add(i)),_mm256_loadu_ps(b.as_ptr().add(i)));
    let za=_mm256_mul_ps(_mm256_loadu_ps(z.as_ptr().add(i)),_mm256_loadu_ps(a.as_ptr().add(i)));
    let ds=_mm256_mul_ps(_mm256_set1_ps(d),_mm256_loadu_ps(s.as_ptr().add(i)));
    let next=_mm256_add_ps(_mm256_add_ps(_mm256_sub_ps(ub,za),q),ds);
    _mm256_storeu_ps(c.as_mut_ptr().add(i),next);
}
#[cfg(test)]mod tests{
    use super::*;
    #[test]fn mixed_row_exact(){
        let len=35usize;
        let mut part=Part{begin:0,end:len,halo:vec![],publish:vec![],ptr:vec![0],idx:vec![],w:vec![]};
        for i in 0..len{
            let degree=if i==0||i==17||i==34{5}else{6};
            for j in 1..=degree{
                part.idx.push(((i+j)%len) as u32);
                part.w.push(0.01*(i+j) as f32);
            }
            part.ptr.push(part.idx.len());
        }
        let p:Vec<_>=(0..len).map(|i|((i*11%17) as f32-8.)*0.0001).collect();
        let a:Vec<_>=p.iter().map(|x|x*0.8).collect();
        let b:Vec<_>=p.iter().map(|x|x*1.2).collect();
        let u=vec![1.98;len];let z=vec![0.98;len];let s=vec![0.03;len];
        let mut c=vec![0.;len];let mut v=c.clone();
        let blocks=blocks(&part);
        assert!(blocks.len()>=2);
        advance(&part,&blocks,&p,&a,&b,&mut c,&u,&z,&s,0.0003,false);
        advance(&part,&blocks,&p,&a,&b,&mut v,&u,&z,&s,0.0003,true);
        assert_eq!(c.iter().map(|x|x.to_bits()).collect::<Vec<_>>(),v.iter().map(|x|x.to_bits()).collect::<Vec<_>>());
    }
}
