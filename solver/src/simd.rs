//! Runtime-dispatched AVX2 pressure transform; no fast-math or approximate division.
use super::{Result,C2};
pub fn available()->bool{
    #[cfg(target_arch="x86_64")] {std::arch::is_x86_feature_detected!("avx2")}
    #[cfg(not(target_arch="x86_64"))] {false}
}
fn scalar(b:&[f32],p:&mut[f32])->Result<()>{
    for (i,(&v,out)) in b.iter().zip(p).enumerate(){
        let rad=1.-4.*v/C2;
        if !rad.is_finite()||rad<0.{return Err(format!("invalid pressure cell {i}").into())}
        *out=2.*v/(1.+rad.sqrt());
    }
    Ok(())
}
pub fn pressure(b:&[f32],p:&mut[f32],enabled:bool)->Result<()>{
    assert_eq!(b.len(),p.len());
    #[cfg(target_arch="x86_64")] if enabled {
        // Caller caches the runtime feature detection; check again for safe public entry.
        if available(){return unsafe{avx2(b,p)}}
    }
    let _=enabled;scalar(b,p)
}
#[cfg(target_arch="x86_64")]
#[target_feature(enable="avx2")]
unsafe fn avx2(b:&[f32],p:&mut[f32])->Result<()>{
    use std::arch::x86_64::*;
    let one=_mm256_set1_ps(1.);let zero=_mm256_setzero_ps();
    let four=_mm256_set1_ps(4.);let two=_mm256_set1_ps(2.);
    let c2=_mm256_set1_ps(C2);let max=_mm256_set1_ps(f32::MAX);
    let end=b.len()/8*8;
    for i in (0..end).step_by(8){
        let v=_mm256_loadu_ps(b.as_ptr().add(i));
        let rad=_mm256_sub_ps(one,_mm256_div_ps(_mm256_mul_ps(four,v),c2));
        let valid=_mm256_and_ps(_mm256_cmp_ps::<_CMP_GE_OQ>(rad,zero),_mm256_cmp_ps::<_CMP_LE_OQ>(rad,max));
        if _mm256_movemask_ps(valid)!=255{return Err(format!("invalid pressure near cell {i}").into())}
        let out=_mm256_div_ps(_mm256_mul_ps(two,v),_mm256_add_ps(one,_mm256_sqrt_ps(rad)));
        _mm256_storeu_ps(p.as_mut_ptr().add(i),out);
    }
    scalar(&b[end..],&mut p[end..])
}
#[cfg(test)]mod tests{
    use super::*;
    #[test]fn vector_tail_and_invalid(){
        let b:Vec<_>=(0..19).map(|i|i as f32/7.-1.).collect();
        let mut p=vec![0.;b.len()];let mut q=p.clone();
        pressure(&b,&mut p,false).unwrap();pressure(&b,&mut q,available()).unwrap();
        assert_eq!(p,q);
        let b=vec![f32::NAN;16];let mut p=vec![0.;16];
        assert!(pressure(&b,&mut p,available()).is_err());
    }
}
