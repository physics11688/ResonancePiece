//! Mixed-degree eight-cell blocks, ordered arithmetic and compact edge storage.
use super::{Part,stencil,simd};
#[derive(Clone,Copy)]enum Address{Linear(usize),Broadcast(usize),Small(usize),Wide(usize)}
struct Edge{address:Address,mask:u8,weight:usize}
struct Block{start:usize,first:usize,end:usize}
pub(super) struct Packed{blocks:Vec<Block>,edges:Vec<Edge>,small:Vec<u16>,wide:Vec<i32>,weights:Vec<f32>,pub cells:usize,pub linear:usize,pub narrow:usize,pub bytes:usize}
impl Packed{
    pub(super) fn build(part:&Part)->Self{
        let n=part.end-part.begin;
        let mut p=Self{blocks:vec![],edges:vec![],small:vec![],wide:vec![],weights:vec![],cells:0,linear:0,narrow:0,bytes:0};
        for i in (0..n/8*8).step_by(8){
            let degrees:[usize;8]=std::array::from_fn(|j|part.ptr[i+j+1]-part.ptr[i+j]);
            let degree=*degrees.iter().max().unwrap();
            if degree>16{continue}
            let first=p.edges.len();
            let uniform=(0..8).all(|lane|{
                let r=part.ptr[i+lane]..part.ptr[i+lane+1];
                let w=&part.w[r];w.first().is_none_or(|f|w.iter().all(|x|x.to_bits()==f.to_bits()))
            });
            let shared=p.weights.len();
            if uniform{for lane in 0..8{p.weights.push(if degrees[lane]>0{part.w[part.ptr[i+lane]]}else{0.});}}
            for e in 0..degree{
                let mut mask=0u8;
                let ids:[u32;8]=std::array::from_fn(|lane|{
                    if e<degrees[lane]{mask|=1<<lane;part.idx[part.ptr[i+lane]+e]}else{(i+lane) as u32}
                });
                let address=if ids.iter().enumerate().all(|(lane,&x)|x as usize==ids[0] as usize+lane){
                    p.linear+=1;Address::Linear(ids[0] as usize)
                }else if ids.iter().all(|&x|x==ids[0]){
                    p.linear+=1;Address::Broadcast(ids[0] as usize)
                }else if ids.iter().all(|&x|x<=u16::MAX as u32){
                    let start=p.small.len();p.small.extend(ids.map(|x|x as u16));p.narrow+=1;Address::Small(start)
                }else{
                    let start=p.wide.len();p.wide.extend(ids.map(|x|x as i32));Address::Wide(start)
                };
                let weight=if uniform{shared}else{
                    let start=p.weights.len();
                    for lane in 0..8{p.weights.push(if e<degrees[lane]{part.w[part.ptr[i+lane]+e]}else{0.});}
                    start
                };
                p.edges.push(Edge{address,mask,weight});
            }
            p.blocks.push(Block{start:i,first,end:p.edges.len()});p.cells+=8;
        }
        p.bytes=p.blocks.len()*std::mem::size_of::<Block>()+p.edges.len()*std::mem::size_of::<Edge>()+p.small.len()*2+p.wide.len()*4+p.weights.len()*4;
        p
    }
    pub(super) fn compact(&self,part:&mut Part)->usize{
        let n=part.end-part.begin;let mut ptr=vec![0];let mut idx=Vec::new();let mut w=Vec::new();let mut b=0;
        for i in 0..n{
            while b<self.blocks.len()&&self.blocks[b].start+8<=i{b+=1;}
            if b==self.blocks.len()||i<self.blocks[b].start{
                let r=part.ptr[i]..part.ptr[i+1];idx.extend_from_slice(&part.idx[r.clone()]);w.extend_from_slice(&part.w[r]);
            }
            ptr.push(idx.len());
        }
        let saved=(part.idx.len()-idx.len())*8;
        part.ptr=ptr;part.idx=idx;part.w=w;saved
    }
    pub(super) fn step(&self,part:&Part,p:&[f32],a:&[f32],b:&[f32],c:&mut[f32],u:&[f32],z:&[f32],s:&[f32],d:f32,next:&mut[f32],manual:bool)->bool{
        let mut cursor=0;let mut ok=true;
        #[cfg(target_arch="x86_64")]
        if simd::available(){
            for block in &self.blocks{
                if cursor<block.start{
                    for i in cursor..block.start{c[i]=u[i]*b[i]-z[i]*a[i]+stencil(part,p,i)+d*s[i];}
                    ok &= simd::pressure(&c[cursor..block.start],&mut next[cursor..block.start],true).is_ok();
                }
                ok &= unsafe{self.advance(block,p,a,b,c,u,z,s,d,next,manual)};
                cursor=block.start+8;
            }
        }
        for i in cursor..c.len(){c[i]=u[i]*b[i]-z[i]*a[i]+stencil(part,p,i)+d*s[i];}
        ok & simd::pressure(&c[cursor..],&mut next[cursor..],true).is_ok()
    }
    #[cfg(target_arch="x86_64")]
    #[target_feature(enable="avx2")]
    unsafe fn advance(&self,block:&Block,p:&[f32],a:&[f32],b:&[f32],c:&mut[f32],u:&[f32],z:&[f32],s:&[f32],d:f32,next:&mut[f32],manual:bool)->bool{
        use std::arch::x86_64::*;
        let i=block.start;let pi=_mm256_loadu_ps(p.as_ptr().add(i));let mut q=_mm256_setzero_ps();
        for edge in &self.edges[block.first..block.end]{
            let v=match edge.address{
                Address::Linear(j)=>_mm256_loadu_ps(p.as_ptr().add(j)),
                Address::Broadcast(j)=>_mm256_set1_ps(*p.get_unchecked(j)),
                Address::Small(j)=>{
                    let ids=self.small.as_ptr().add(j);
                    if manual{
                        _mm256_setr_ps(*p.get_unchecked(*ids as usize),*p.get_unchecked(*ids.add(1) as usize),*p.get_unchecked(*ids.add(2) as usize),*p.get_unchecked(*ids.add(3) as usize),*p.get_unchecked(*ids.add(4) as usize),*p.get_unchecked(*ids.add(5) as usize),*p.get_unchecked(*ids.add(6) as usize),*p.get_unchecked(*ids.add(7) as usize))
                    }else{_mm256_i32gather_ps::<4>(p.as_ptr(),_mm256_cvtepu16_epi32(_mm_loadu_si128(ids.cast())))}
                },
                Address::Wide(j)=>_mm256_i32gather_ps::<4>(p.as_ptr(),_mm256_loadu_si256(self.wide.as_ptr().add(j).cast())),
            };
            let w=_mm256_loadu_ps(self.weights.as_ptr().add(edge.weight));
            let sum=_mm256_add_ps(q,_mm256_mul_ps(w,_mm256_sub_ps(v,pi)));
            // Missing edges do NOT add zero: preserve exact ordered sum including signed zero.
            q=if edge.mask==255{sum}else{
                let mask:[i32;8]=std::array::from_fn(|lane|if edge.mask&(1<<lane)!=0{-1}else{0});
                _mm256_blendv_ps(q,sum,_mm256_castsi256_ps(_mm256_loadu_si256(mask.as_ptr().cast())))
            };
        }
        let ub=_mm256_mul_ps(_mm256_loadu_ps(u.as_ptr().add(i)),_mm256_loadu_ps(b.as_ptr().add(i)));
        let za=_mm256_mul_ps(_mm256_loadu_ps(z.as_ptr().add(i)),_mm256_loadu_ps(a.as_ptr().add(i)));
        let ds=_mm256_mul_ps(_mm256_set1_ps(d),_mm256_loadu_ps(s.as_ptr().add(i)));
        let v=_mm256_add_ps(_mm256_add_ps(_mm256_sub_ps(ub,za),q),ds);
        _mm256_storeu_ps(c.as_mut_ptr().add(i),v);
        let one=_mm256_set1_ps(1.);
        let rad=_mm256_sub_ps(one,_mm256_div_ps(_mm256_mul_ps(_mm256_set1_ps(4.),v),_mm256_set1_ps(super::super::C2)));
        let valid=_mm256_and_ps(_mm256_cmp_ps::<_CMP_GE_OQ>(rad,_mm256_setzero_ps()),_mm256_cmp_ps::<_CMP_LE_OQ>(rad,_mm256_set1_ps(f32::MAX)));
        let pressure=_mm256_div_ps(_mm256_mul_ps(_mm256_set1_ps(2.),v),_mm256_add_ps(one,_mm256_sqrt_ps(rad)));
        _mm256_storeu_ps(next.as_mut_ptr().add(i),pressure);
        _mm256_movemask_ps(valid)==255
    }
}
#[cfg(test)]mod tests{
    use super::*;
    #[test]fn mixed_degree_exact_and_compact(){
        let n=67usize;
        let mut p=Part{begin:0,end:n,halo:vec![],publish:vec![],ptr:vec![0],idx:vec![],w:vec![]};
        for i in 0..n{for e in 0..i%10{
            p.idx.push(((i*3+e*5)%n) as u32);
            p.w.push(if i<32{0.002}else{0.001*(e+1) as f32});
        }p.ptr.push(p.idx.len());}
        let pressure:Vec<_>=(0..n).map(|i|(i as f32-30.)*0.001).collect();
        let a=vec![0.001;n];let b=vec![0.002;n];let u=vec![1.98;n];let z=vec![0.98;n];let s=vec![0.03;n];
        let c:Vec<_>=(0..n).map(|i|u[i]*b[i]-z[i]*a[i]+stencil(&p,&pressure,i)+0.0003*s[i]).collect();
        let mut target=vec![0.;n];simd::pressure(&c,&mut target,false).unwrap();
        let packed=Packed::build(&p);assert_eq!(packed.cells,64);
        if simd::available(){assert!(packed.compact(&mut p)>0);}
        for manual in [false,true]{
            let mut x=vec![0.;n];let mut q=x.clone();
            assert!(packed.step(&p,&pressure,&a,&b,&mut x,&u,&z,&s,0.0003,&mut q,manual));
            assert_eq!(x.iter().map(|x|x.to_bits()).collect::<Vec<_>>(),c.iter().map(|x|x.to_bits()).collect::<Vec<_>>());
            assert_eq!(q.iter().map(|x|x.to_bits()).collect::<Vec<_>>(),target.iter().map(|x|x.to_bits()).collect::<Vec<_>>());
        }
    }
}
