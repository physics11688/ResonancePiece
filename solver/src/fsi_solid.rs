//! Initial Rust port of HarmonicLab 8.5 compressible neo-Hookean tissue kernel.
//! Prescribed volume-preserving contraction; no muscle activation or fluid solver yet.
use super::Result;
type V3=[f64;3];
fn sub(a:V3,b:V3)->V3{std::array::from_fn(|j|a[j]-b[j])}
fn dot(a:V3,b:V3)->f64{a[0]*b[0]+a[1]*b[1]+a[2]*b[2]}
fn cross(a:V3,b:V3)->V3{[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]}
fn scale(a:V3,s:f64)->V3{a.map(|x|x*s)}
#[derive(Clone,Copy)]
pub struct Config{pub nx:usize,pub nz:usize,pub width:f64,pub length:f64,pub thickness:f64,pub contraction:f64,
    pub aperture_cells:usize,pub gap:f64,pub young:f64,pub bulk:f64,pub central:f64,pub peripheral:f64}
impl Default for Config{
    fn default()->Self{Self{nx:4,nz:13,width:0.018,length:0.004,thickness:0.003,contraction:0.22,
        aperture_cells:4,gap:0.00018,young:30000.,bulk:600000.,central:0.55,peripheral:4.}}
}
struct Tet{nodes:[usize;4],volume:f64,g:[V3;4],mu:f64,inv_det:f64}
pub struct Tissue{pub reference:Vec<V3>,pub prepared:Vec<V3>,tets:Vec<Tet>,span:f64,bulk:f64}
pub struct Diagnostics{pub energy:f64,pub min_j:f64,pub max_volume_error:f64,pub volume_rms:f64}
impl Tissue{
    pub fn new(c:Config)->Result<Self>{
        if c.nx<2||c.nx>32||c.nz<5||c.nz>129||c.nz%2!=1||c.aperture_cells<2||c.aperture_cells%2!=0||c.aperture_cells>=c.nz-1||
          [c.width,c.length,c.thickness,c.gap,c.young,c.central,c.peripheral].iter().any(|x|!x.is_finite()||*x<=0.)||
          !c.bulk.is_finite()||c.bulk<0.||!c.contraction.is_finite()||!(0.0..0.45).contains(&c.contraction){return Err("invalid tissue geometry".into())}
        let span=1.-c.contraction;let lo=(c.nz-1-c.aperture_cells)/2;let hi=lo+c.aperture_cells;
        let idx=|l:usize,i:usize,j:usize,k:usize|((l*c.nx+i)*c.nz+j)*2+k;
        let mut reference=vec![[0.;3];2*c.nx*c.nz*2];
        for l in 0..2{for i in 0..c.nx{for j in 0..c.nz{for k in 0..2{
            let t=i as f64/(c.nx-1) as f64;
            let z=(j as f64/(c.nz-1) as f64-0.5)*c.width;
            let lens=if j<=lo||j>=hi{0.}else{(1.-((j as f64-(c.nz-1) as f64/2.)/(c.aperture_cells as f64/2.)).powi(2)).max(0.).sqrt()};
            let gap=(c.gap+0.00025*(1.-t).powi(2))*lens;
            let sign=if l==0{1.}else{-1.};
            reference[idx(l,i,j,k)]=[t*c.length,sign*(gap/2.+k as f64*c.thickness),z];
        }}}}
        let prepared=reference.iter().map(|r|[r[0],r[1]/span,r[2]*span]).collect();
        let mut tets=Vec::new();
        for l in 0..2{for i in 0..c.nx-1{for j in 0..c.nz-1{
            let a=idx(l,i,j,0);let b=idx(l,i+1,j,0);let d=idx(l,i+1,j+1,0);let cc=idx(l,i,j+1,0);
            let e=idx(l,i,j,1);let f=idx(l,i+1,j,1);let g=idx(l,i,j+1,1);let h=idx(l,i+1,j+1,1);
            for nodes in [[a,b,d,h],[a,d,cc,h],[a,cc,g,h],[a,g,e,h],[a,e,f,h],[a,f,b,h]]{
                let x=sub(reference[nodes[1]],reference[nodes[0]]);
                let y=sub(reference[nodes[2]],reference[nodes[0]]);
                let z=sub(reference[nodes[3]],reference[nodes[0]]);
                let det=dot(x,cross(y,z));if det.abs()<6e-15{return Err("degenerate reference tetrahedron".into())}
                let gb=scale(cross(y,z),1./det);let gc=scale(cross(z,x),1./det);let gd=scale(cross(x,y),1./det);
                let ga=std::array::from_fn(|k|-(gb[k]+gc[k]+gd[k]));
                let zmid=(nodes.iter().map(|&i|reference[i][2]).sum::<f64>()*0.25).abs();
                let frac=(zmid/(c.width*c.aperture_cells as f64/(2.*(c.nz-1) as f64))).clamp(0.,1.);
                let mu=c.young/3.*(c.central+(c.peripheral-c.central)*frac*frac);
                tets.push(Tet{nodes,volume:det.abs()/6.,g:[ga,gb,gc,gd],mu,inv_det:1./det});
            }
        }}}
        Ok(Self{reference,prepared,tets,span,bulk:c.bulk})
    }
    pub fn tet_count(&self)->usize{self.tets.len()}
    pub fn min_j(&self,r:&[V3])->Result<f64>{
        if r.len()!=self.reference.len(){return Err("tissue state size mismatch".into())}
        let stretch=[1.,self.span,1./self.span];let mut min=f64::INFINITY;
        for t in &self.tets{
            let a=r[t.nodes[0]];let x=sub(r[t.nodes[1]],a);let y=sub(r[t.nodes[2]],a);let z=sub(r[t.nodes[3]],a);
            let fe:[[f64;3];3]=std::array::from_fn(|i|std::array::from_fn(|j|
                (x[i]*t.g[1][j]+y[i]*t.g[2][j]+z[i]*t.g[3][j])*stretch[j]));
            let j=dot(fe[0],cross(fe[1],fe[2]));
            if !j.is_finite()||j<=0.1||j>=5.{return Err("tetrahedron collapse or inversion".into())}min=min.min(j);
        }Ok(min)
    }
    // det(Fe)=det(Ds)/det(Dm) since active contraction has determinant one.
    // No reduction of degrees of freedom and no skipped inversion checks.
    pub fn min_j_fast(&self,r:&[V3],simd:bool)->Result<f64>{
        if r.len()!=self.reference.len(){return Err("tissue state size mismatch".into())}
        #[cfg(any(target_arch="x86",target_arch="x86_64"))]
        if simd&&std::is_x86_feature_detected!("avx2"){return unsafe{self.min_j_avx2(r)}}
        let mut min=f64::INFINITY;
        for t in &self.tets{
            let a=r[t.nodes[0]];
            let j=dot(sub(r[t.nodes[1]],a),cross(sub(r[t.nodes[2]],a),sub(r[t.nodes[3]],a)))*t.inv_det;
            if !j.is_finite()||j<=0.1||j>=5.{return Err("tetrahedron collapse or inversion".into())}
            min=min.min(j);
        }Ok(min)
    }
    #[cfg(any(target_arch="x86",target_arch="x86_64"))]
    #[target_feature(enable="avx2")]
    unsafe fn min_j_avx2(&self,r:&[V3])->Result<f64>{
        #[cfg(target_arch="x86_64")]use std::arch::x86_64::*;
        #[cfg(target_arch="x86")]use std::arch::x86::*;
        let mut min=f64::INFINITY;
        let mut chunks=self.tets.chunks_exact(4);
        for ts in &mut chunks{
            let load=|node:usize,k:usize|_mm256_setr_pd(r[ts[0].nodes[node]][k],r[ts[1].nodes[node]][k],r[ts[2].nodes[node]][k],r[ts[3].nodes[node]][k]);
            let edge=|node:usize,k:usize|_mm256_sub_pd(load(node,k),load(0,k));
            let x:[__m256d;3]=std::array::from_fn(|k|edge(1,k));
            let y:[__m256d;3]=std::array::from_fn(|k|edge(2,k));
            let z:[__m256d;3]=std::array::from_fn(|k|edge(3,k));
            let co:[__m256d;3]=std::array::from_fn(|k|_mm256_sub_pd(_mm256_mul_pd(y[(k+1)%3],z[(k+2)%3]),_mm256_mul_pd(y[(k+2)%3],z[(k+1)%3])));
            let det=_mm256_add_pd(_mm256_add_pd(_mm256_mul_pd(x[0],co[0]),_mm256_mul_pd(x[1],co[1])),_mm256_mul_pd(x[2],co[2]));
            let j=_mm256_mul_pd(det,_mm256_setr_pd(ts[0].inv_det,ts[1].inv_det,ts[2].inv_det,ts[3].inv_det));
            let mut v=[0.;4];_mm256_storeu_pd(v.as_mut_ptr(),j);
            for d in v{if !d.is_finite()||d<=0.1||d>=5.{return Err("tetrahedron collapse or inversion".into())}min=min.min(d);}
        }
        for t in chunks.remainder(){
            let a=r[t.nodes[0]];let j=dot(sub(r[t.nodes[1]],a),cross(sub(r[t.nodes[2]],a),sub(r[t.nodes[3]],a)))*t.inv_det;
            if !j.is_finite()||j<=0.1||j>=5.{return Err("tetrahedron collapse or inversion".into())}min=min.min(j);
        }Ok(min)
    }
    // F = current edge matrix * inverse reference edge matrix. Fe=F*Fa^-1.
    // Compute the same constitutive energy and first Piola stress as 8.5.
    pub fn forces(&self,r:&[V3],out:&mut[V3])->Result<Diagnostics>{
        if r.len()!=self.reference.len()||out.len()!=r.len(){return Err("tissue state size mismatch".into())}
        out.fill([0.;3]);
        let stretch=[1.,self.span,1./self.span];
        let mut d=Diagnostics{energy:0.,min_j:f64::INFINITY,max_volume_error:0.,volume_rms:0.};
        for t in &self.tets{
            let a=r[t.nodes[0]];let x=sub(r[t.nodes[1]],a);let y=sub(r[t.nodes[2]],a);let z=sub(r[t.nodes[3]],a);
            let fe:[[f64;3];3]=std::array::from_fn(|i|std::array::from_fn(|j|
                (x[i]*t.g[1][j]+y[i]*t.g[2][j]+z[i]*t.g[3][j])*stretch[j]));
            let cof=[cross(fe[1],fe[2]),cross(fe[2],fe[0]),cross(fe[0],fe[1])];
            let j=dot(fe[0],cof[0]);
            if !j.is_finite()||j<=0.1||j>=5.{return Err("tetrahedron collapse or inversion".into())}
            let err=j-1.;d.min_j=d.min_j.min(j);d.max_volume_error=d.max_volume_error.max(err.abs());d.volume_rms+=err*err;
            let log=j.ln();let f=(self.bulk*log-t.mu)/j;
            let p:[[f64;3];3]=std::array::from_fn(|i|std::array::from_fn(|k|(t.mu*fe[i][k]+f*cof[i][k])*stretch[k]));
            let mut norm=0.;for row in fe{for v in row{norm+=v*v}}
            d.energy+=t.volume*(t.mu/2.*(norm-3.)-t.mu*log+self.bulk/2.*log*log);
            for k in 1..4{for i in 0..3{
                let force=-t.volume*dot(p[i],t.g[k]);
                out[t.nodes[k]][i]+=force;out[t.nodes[0]][i]-=force;
            }}
        }
        d.volume_rms=(d.volume_rms/self.tets.len() as f64).sqrt();
        Ok(d)
    }
}
#[cfg(test)]
mod tests{
    use super::*;
    #[test]fn harmoniclab_default_geometry_and_prestrain(){
        let s=Tissue::new(Config::default()).unwrap();assert_eq!(s.reference.len(),208);assert_eq!(s.tet_count(),432);
        let mut f=vec![[0.;3];208];let d=s.forces(&s.prepared,&mut f).unwrap();
        assert!(d.max_volume_error<1e-12);assert!(d.energy.abs()<1e-14);
        assert!(f.iter().flatten().all(|x|x.abs()<1e-12));
    }
    #[test]fn tissue_force_is_negative_energy_gradient(){
        let s=Tissue::new(Config::default()).unwrap();let mut r=s.prepared.clone();
        for (i,v) in r.iter_mut().enumerate(){v[1]+=1e-5*(i as f64*0.17).sin();}
        let mut f=vec![[0.;3];r.len()];let d=s.forces(&r,&mut f).unwrap();
        assert!(d.energy>0.&&d.min_j>0.1);
        for k in 0..3{assert!(f.iter().map(|v|v[k]).sum::<f64>().abs()<1e-10);}
        for i in [15,71,133,190]{for k in 0..3{
            let delta=1e-8;r[i][k]+=delta;let e1=s.forces(&r,&mut vec![[0.;3];r.len()]).unwrap().energy;
            r[i][k]-=2.*delta;let e0=s.forces(&r,&mut vec![[0.;3];r.len()]).unwrap().energy;
            r[i][k]+=delta;let expected=-(e1-e0)/(2.*delta);
            assert!((f[i][k]-expected).abs()<1e-7+expected.abs()*1e-5,"{i} {k} {} {expected}",f[i][k]);
        }}
    }
    #[test]fn direct_jacobian_matches_reference_and_rejects_inversion(){
        let t=Tissue::new(Config::default()).unwrap();let mut r=t.prepared.clone();
        for scale in [0.,0.00001,0.00005]{
            for (i,v) in r.iter_mut().enumerate(){*v=t.prepared[i];for k in 0..3{v[k]+=scale*((i*3+k) as f64*0.37).sin();}}
            let j=t.min_j(&r).unwrap();
            for simd in [false,true]{assert!((j-t.min_j_fast(&r,simd).unwrap()).abs()<1e-12);}
        }
        for simd in [false,true]{assert!(t.min_j_fast(&vec![[0.;3];r.len()],simd).is_err());}
    }
    #[test]fn rejects_collapsed_tissue(){
        let s=Tissue::new(Config::default()).unwrap();let mut f=vec![[0.;3];s.reference.len()];
        assert!(s.forces(&vec![[0.;3];s.reference.len()],&mut f).is_err());
    }
}