//! Spatial port operator for existing 3D cut-cell graph.
//! Merged voxel centers approximate geometry; not exact face overlap.
//! No time integration or density/enthalpy conversion is implied.
use super::{Mesh,Result,geometry::AcousticMeta};
pub struct PortMap { rows: Vec<Vec<(usize,f64)>>, n:usize }
impl PortMap {
 pub fn new(mesh:&Mesh,meta:&AcousticMeta,patches:&[[f64;2]],radius:f64)->Result<Self>{
  let n=mesh.v.len();
  if meta.yz.len()!=n||mesh.s.len()!=n||!radius.is_finite()||radius<=0.||patches.is_empty(){return Err("invalid port geometry".into())}
  let candidates:Vec<_>=mesh.s.iter().enumerate().filter(|(_,s)|**s>0.).map(|(i,_)|i).collect();
  let mut rows=Vec::new();
  for p in patches {
   if p.iter().any(|x|!x.is_finite()){return Err("invalid patch position".into())}
   let mut row=Vec::new();
   for &i in &candidates{
    let c=meta.yz[i];let d=(p[0]-c[0]).hypot(p[1]-c[1]);
    if d<radius {let w=(1.-d/radius).powi(2);row.push((i,w));}
   }
   let sum:f64=row.iter().map(|x|x.1).sum();
   if !sum.is_finite()||sum<=0.{return Err("unresolved local inlet patch; refine grid or support".into())}
   for x in &mut row{x.1/=sum;}
   rows.push(row);
  }
  Ok(Self{rows,n})
 }
 pub fn pressure(&self,p:&[f64])->Result<Vec<f64>>{
  if p.len()!=self.n{return Err("pressure shape".into())}
  Ok(self.rows.iter().map(|r|r.iter().map(|&(i,w)|w*p[i]).sum()).collect())
 }
 pub fn flow(&self,q:&[f64])->Result<Vec<f64>>{
  if q.len()!=self.rows.len(){return Err("flow shape".into())}
  let mut f=vec![0.;self.n];
  for (r,&u) in self.rows.iter().zip(q){for &(i,w) in r{f[i]+=w*u;}}
  Ok(f)
 }
}
#[cfg(test)]
mod tests{
 use super::*;
 #[test]fn locality_and_adjoint_work(){
  let mesh=Mesh{steps:1,mic:0,dt:1e-6,ptr:vec![0;5],idx:vec![],w:vec![],v:vec![1.;4],d:vec![0.;4],s:vec![1.,1.,1.,0.]};
  let mut meta=AcousticMeta::test_empty(4);
  meta.yz=vec![[-0.001,0.],[0.001,0.],[0.,0.001],[0.,0.]];
  let map=PortMap::new(&mesh,&meta,&[[-0.001,0.],[0.001,0.]],0.0018).unwrap();
  let p=[100.,-200.,40.,999.];let q=[2e-6,-3e-6];
  let pp=map.pressure(&p).unwrap();let qq=map.flow(&q).unwrap();
  assert!(pp[0]>pp[1]);assert_eq!(qq[3],0.);
  assert!((qq.iter().sum::<f64>()-q.iter().sum::<f64>()).abs()<1e-18);
  let a:f64=pp.iter().zip(q).map(|(p,q)|p*q).sum();
  let b:f64=p.iter().zip(qq).map(|(p,q)|p*q).sum();
  assert!((a-b).abs()<1e-15);
  assert!(PortMap::new(&mesh,&meta,&[[0.1,0.]],0.0018).is_err());
 }
 #[test]fn real_cut_cell_coordinates(){
  let (mesh,meta)=crate::geometry::build_acoustic(crate::geometry::Kind::Circular,0.004,0.0001,2,0.).unwrap();
  assert_eq!(meta.yz.len(),mesh.v.len());
  let inlet:Vec<_>=mesh.s.iter().enumerate().filter(|(_,s)|**s>0.).map(|(i,_)|meta.yz[i]).collect();
  assert!(inlet.len()>1);
  let map=PortMap::new(&mesh,&meta,&inlet,0.003).unwrap();
  let p:Vec<_>=meta.yz.iter().map(|c|c[0]).collect();
  let pp=map.pressure(&p).unwrap();
  assert!(pp.iter().copied().fold(f64::NEG_INFINITY,f64::max)>pp.iter().copied().fold(f64::INFINITY,f64::min));
 }
}
 // A lossless linear acoustic source substep on the existing cut-cell graph.
 // Same SI pressure/edge-volume-flow discretization as acoustic.rs.
 // Source injection uses integrated volume, not instantaneous mass flow.
 pub struct LinearGraph {
  pub p:Vec<f64>, edges:Vec<(usize,usize,f64,f64)>, compliance:Vec<f64>, dt:f64
 }
 impl LinearGraph {
  pub fn new(mesh:&Mesh,h:f64)->Result<Self>{
   let rho=1.2;let c=343.;let dt=mesh.dt;
   if !h.is_finite()||h<=0.||!dt.is_finite()||dt<=0.{return Err("invalid acoustic spacing".into())}
   let compliance:Vec<_>=mesh.v.iter().map(|v|*v as f64*h.powi(3)/(rho*c*c)).collect();
   if compliance.iter().any(|v|!v.is_finite()||*v<=0.){return Err("invalid acoustic volume".into())}
   let mut edges=Vec::new();let mut diagonal=vec![0.;compliance.len()];
   for i in 0..compliance.len(){for k in mesh.ptr[i]..mesh.ptr[i+1]{
    let j=mesh.idx[k];if j<=i{continue}
    let g=mesh.w[k] as f64*h/rho;
    if !g.is_finite()||g<=0.{return Err("invalid acoustic edge".into())}
    edges.push((i,j,g,0.));diagonal[i]+=g;diagonal[j]+=g;
   }}
   // Gershgorin upper bound for the leapfrog eigenvalue.
   if diagonal.iter().zip(&compliance).any(|(g,v)|2.*dt*dt*g/v>=4.){return Err("acoustic CFL bound exceeded".into())}
   Ok(Self{p:vec![0.;compliance.len()],edges,compliance,dt})
  }
  pub fn propagate(&mut self){
   for (i,j,g,u) in &mut self.edges{
    *u+=self.dt* *g*(self.p[*i]-self.p[*j]);
   }
   for &(i,j,_,u) in &self.edges{
    self.p[i]-=self.dt*u/self.compliance[i];self.p[j]+=self.dt*u/self.compliance[j];
   }
  }
  pub fn inject(&mut self,map:&PortMap,volume:&[f64])->Result<(f64,f64)>{
   let distributed=map.flow(volume)?;
   if distributed.len()!=self.p.len()||distributed.iter().any(|x|!x.is_finite()){return Err("invalid source volume".into())}
   let old=map.pressure(&self.p)?;
   let mut delta=0.;
   for (i,&v) in distributed.iter().enumerate(){
    let dp=v/self.compliance[i];delta+=(self.p[i]+0.5*dp)*v;self.p[i]+=dp;
   }
   let new=map.pressure(&self.p)?;
   let work=old.iter().zip(new).zip(volume).map(|((a,b),v)|0.5*(a+b)*v).sum();
   Ok((delta,work))
  }
 }
 #[cfg(test)]
 mod dynamic_tests {
  use super::*;
  #[test]fn real_graph_source_work_and_propagation(){
   let h=0.004;
   let (mesh,meta)=crate::geometry::build_acoustic(crate::geometry::Kind::Circular,h,0.0001,2,0.).unwrap();
   let inlet:Vec<_>=mesh.s.iter().enumerate().filter(|(_,s)|**s>0.).map(|(i,_)|meta.yz[i]).collect();
   let map=PortMap::new(&mesh,&meta,&inlet,0.003).unwrap();
   let mut graph=LinearGraph::new(&mesh,h).unwrap();
   let volume:Vec<_>=inlet.iter().enumerate().map(|(i,_)|if i%2==0{1e-12}else{-0.5e-12}).collect();
   let (energy,work)=graph.inject(&map,&volume).unwrap();
   assert!(energy>0.);assert!((energy-work).abs()<1e-18);
   let before=graph.p.clone();
   for _ in 0..20{graph.propagate();}
   assert!(graph.p.iter().all(|x|x.is_finite()));
   assert!(graph.p.iter().zip(&before).any(|(a,b)|(a-b).abs()>1e-6));
   assert!(graph.p.iter().zip(&mesh.s).any(|(p,s)|*s==0.&&p.abs()>1e-9));
   eprintln!("source energy={energy:e} work={work:e}");
  }
 }
