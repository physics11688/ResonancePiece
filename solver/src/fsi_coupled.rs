//! 9.1: local bidirectional ALE fluid and 3D FEM tissue coupling.
//! The downstream patches are independently prescribed pressure reservoirs.
//! Not a full-bore coupled solver. Fixed fluid topology; reject closure.
use super::{Result,fsi_solid::{Tissue,Config},fsi_aperture::{Grid,V3}};
const P0:f64=101325.;
fn dot(a:V3,b:V3)->f64{a.iter().zip(b).map(|(x,y)|x*y).sum()}
fn idx(c:Config,l:usize,i:usize,j:usize,k:usize)->usize{((l*c.nx+i)*c.nz+j)*2+k}
struct Map{weights:Vec<[(usize,f64);4]>}
impl Map{
 fn new(c:Config,d:[usize;3])->Self{
  let lo=(c.nz-1-c.aperture_cells)/2;let hi=lo+c.aperture_cells;
  let mut weights=Vec::new();
  // The exact contact endpoints have zero height: exclude a quarter strip on
  // each side. The resulting artificial lateral surface is sealed.
  for i in 0..=d[0]{for j in 0..=d[1]{for k in 0..=d[2]{
   let x=i as f64*(c.nx-1) as f64/d[0] as f64;
   let ii=(x.floor() as usize).min(c.nx-2);let wx=x-ii as f64;
   assert!(wx==0.||wx==1.,"axial fluid stations must match FEM");
   let ii=ii+usize::from(wx==1.);
   let z=lo as f64+0.25+(hi as f64-lo as f64-0.5)*k as f64/d[2] as f64;
   let jj=z.floor() as usize;let w=z-jj as f64;let y=j as f64/d[1] as f64;
   weights.push([(idx(c,1,ii,jj,0),(1.-y)*(1.-w)),(idx(c,1,ii,jj+1,0),(1.-y)*w),
                 (idx(c,0,ii,jj,0),y*(1.-w)),(idx(c,0,ii,jj+1,0),y*w)]);
  }}}
  Self{weights}
 }
 fn positions(&self,r:&[V3])->Vec<V3>{self.weights.iter().map(|w|std::array::from_fn(|k|w.iter().map(|&(n,a)|a*r[n][k]).sum())).collect()}
 fn transpose(&self,forces:&[V3],n:usize)->Vec<V3>{
  let mut f=vec![[0.;3];n];for (w,g) in self.weights.iter().zip(forces){for &(i,a) in w{for k in 0..3{f[i][k]+=a*g[k]}}}f
 }
}
#[derive(Debug)]
pub struct Step{pub time:f64,pub dt:f64,pub min_pressure:f64,pub max_pressure:f64,pub flow_mass:f64,pub min_volume:f64,pub displacement:f64,pub wall_work_residual:f64,pub mass_residual:f64,pub energy_residual:f64,pub tissue_j:f64,pub port_volume:Vec<f64>,pub front_work:f64}
pub struct Coupled{c:Config,tissue:Tissue,map:Map,grid:Grid,r:Vec<V3>,v:Vec<V3>,mass:Vec<f64>,time:f64,elastic:Vec<V3>,stride:usize,step_index:usize,elastic_evals:usize,support:Vec<f64>,cfl_factor:f64,fast:bool}
impl Coupled{
 pub fn new(c:Config,ny:usize,nz:usize)->Result<Self>{
  let tissue=Tissue::new(c)?;let r=tissue.prepared.clone();let d=[c.nx-1,ny,nz];let map=Map::new(c,d);
  let grid=Grid::new(d,map.positions(&r))?;
  let v=vec![[0.;3];r.len()];let mut mass=vec![0.;r.len()];
  let dx=c.length/(c.nx-1) as f64;let dz=c.width/(c.nz-1) as f64;
  for l in 0..2{for i in 0..c.nx{for j in 0..c.nz{for k in 0..2{
   mass[idx(c,l,i,j,k)]=1050.*dx*dz*c.thickness*0.5*(if i==0||i+1==c.nx{0.5}else{1.})*(if j==0||j+1==c.nz{0.5}else{1.});
  }}}}
  let mut support=vec![0.;r.len()];
  for l in 0..2{for i in 0..c.nx{for j in 0..c.nz{support[idx(c,l,i,j,1)]=0.25+0.75*((j as f64-(c.nz-1) as f64/2.).abs()/((c.nz-1) as f64/2.)).powi(2);}}}
  let elastic=vec![[0.;3];r.len()];
  Ok(Self{c,tissue,map,grid,r,v,mass,time:0.,elastic,stride:1,step_index:0,elastic_evals:0,support,cfl_factor:1.,fast:std::env::var_os("TRUMPETFORGE_FSI_FAST").is_some()})
 }
 pub fn set_viscosity(&mut self,mu:f64)->Result<()>{self.grid.set_viscosity(mu)}
 pub fn step(&mut self,mouth:f64,out:&[f64],limit:f64)->Result<Step>{
  let bound=if self.fast{self.grid.cached_dt()?}else{self.grid.stable_dt()?};
  let dt=(0.5*self.cfl_factor*bound).min(limit);
  if !dt.is_finite()||dt<=0.{return Err("invalid coupled dt".into())}
  let c=self.c;let n=self.r.len();
  let next:Vec<V3>=self.r.iter().zip(&self.v).map(|(r,v)|std::array::from_fn(|k|r[k]+dt*v[k])).collect();
  let j=if self.step_index%self.stride==0{self.elastic_evals+=1;self.tissue.forces(&next,&mut self.elastic)?.min_j}else if self.fast{self.tissue.min_j_fast(&next,true)?}else{self.tissue.min_j(&next)?};
  let mut f=self.elastic.clone();
  let report=self.grid.advance(dt,self.map.positions(&next),P0+mouth,&out.iter().map(|x|P0+x).collect::<Vec<_>>(),false)?;
  let local=self.map.transpose(&report.wall_force,n);
  // Adjoint force transfer: F_s=B^T F_f, so F_s·v_s=F_f·Bv_s.
  let wall_work=local.iter().zip(&self.v).map(|(&a,&b)|dt*dot(a,b)).sum::<f64>();
  let residual=wall_work+report.gauge_wall_work;
  for i in 0..n{for k in 0..3{f[i][k]+=local[i][k];}}
  // Rear and front projected surface tractions: approximate patch load,
  // exterior ambient cancels the constant background pressure.
  let dz=c.width*(1.-c.contraction)/(c.nz-1) as f64;
  let area=dz*c.thickness/(1.-c.contraction)*0.5;
  let lo=(c.nz-1-c.aperture_cells)/2;let hi=lo+c.aperture_cells;
  // Linear acoustic port approximation: relative mass / reference density,
  // plus moving aperture plane and projected front tissue displacement.
  let mut port_volume:Vec<f64>=report.outlet_mass.iter().zip(&report.outlet_swept).map(|(m,s)|m/1.2+s).collect();
  let mut front_work=0.;
  for l in 0..2{for j in 0..c.nz{for k in 0..2{
    let a=idx(c,l,0,j,k);let b=idx(c,l,c.nx-1,j,k);
    let w=if j==0||j+1==c.nz{0.5}else{1.};
    // Outlet patches are prescribed, not acoustic cells yet. Map lateral
    // coordinate to nearest supplied local patch, without whole-port averaging.
    let z=((j as f64-lo as f64)/(hi-lo) as f64).clamp(0.,1.);
    let kk=((out.len()/self.grid.dims[1]-1) as f64*z).round() as usize;
    let row=if l==0{self.grid.dims[1]-1}else{0};
    let patch=row*self.grid.dims[2]+kk;
    let swept=dt*area*w*self.v[b][0];port_volume[patch]+=swept;front_work-=out[patch]*swept;
    f[a][0]+=mouth*area*w;f[b][0]-=out[patch]*area*w;
  }}}
  let omega=2.*std::f64::consts::PI*550.;
  for l in 0..2{for i in 0..c.nx{for j in 0..c.nz{for k in 0..2{
   let a=idx(c,l,i,j,k);
   if j==0||j+1==c.nz{self.v[a]=[0.;3];continue}
   for q in 0..3{
    let support=self.support[a];
    f[a][q]-=self.mass[a]*omega*omega*support*(next[a][q]-self.tissue.prepared[a][q]);
    self.v[a][q]=(self.v[a][q]+dt*f[a][q]/self.mass[a])/(1.+dt*(35.+0.1*omega*support));
   }
  }}}}
  // Tied sides: ideal lateral seal. This is not contact/remeshing.
  for i in 0..c.nx{for j in 0..c.nz{if j<=lo||j>=hi{
   let a=idx(c,0,i,j,0);let b=idx(c,1,i,j,0);
   for q in 0..3{let u=(self.mass[a]*self.v[a][q]+self.mass[b]*self.v[b][q])/(self.mass[a]+self.mass[b]);self.v[a][q]=u;self.v[b][q]=u;}
  }}}
  self.r=next;self.time+=dt;self.step_index+=1;
  let p=self.grid.pressure()?;
  let displacement=self.r.iter().zip(&self.tissue.prepared).map(|(a,b)|(0..3).map(|k|(a[k]-b[k]).powi(2)).sum::<f64>().sqrt()).fold(0.,f64::max);
  Ok(Step{time:self.time,dt,min_pressure:p.iter().copied().fold(f64::INFINITY,f64::min)-P0,max_pressure:p.iter().copied().fold(f64::NEG_INFINITY,f64::max)-P0,flow_mass:report.outlet_mass.iter().sum::<f64>()/dt,min_volume:report.min_volume,displacement,wall_work_residual:residual,mass_residual:report.mass_residual,energy_residual:report.energy_residual,tissue_j:j,port_volume,front_work})
 }
}
pub fn run(args:&[String])->Result<()>{
 use std::{fs::File,io::{Write,BufWriter}};
 if !(5..=8).contains(&args.len()){return Err("usage: fsi-local PRESSURE_PA DURATION_S TRACE.csv [ELASTIC_STRIDE] [DYNAMIC_VISCOSITY_PA_S] [CFL_FACTOR]".into())}
 let p:f64=args[2].parse()?;let duration:f64=args[3].parse()?;
 if !(0.0..=9000.).contains(&p)||!(0.0..=0.002).contains(&duration)||duration==0.{return Err("invalid local experiment".into())}
 let mut s=Coupled::new(Config{length:0.002,..Config::default()},2,4)?;
 s.stride=args.get(5).map(|v|v.parse()).transpose()?.unwrap_or(1);
 if ![1,8,32,64].contains(&s.stride){return Err("invalid elastic stride".into())}
 let mu:f64=args.get(6).map(|v|v.parse()).transpose()?.unwrap_or(0.);
 s.set_viscosity(mu)?;
 s.cfl_factor=args.get(7).map(|v|v.parse()).transpose()?.unwrap_or(1.);
 if ![1.,2.,3.,4.].contains(&s.cfl_factor){return Err("invalid experimental CFL factor".into())}
 let start=std::time::Instant::now();
 let mut w=BufWriter::new(File::create(&args[4])?);
 writeln!(w,"time_s,dt_s,min_gauge_pa,max_gauge_pa,outlet_mass_kg_s,min_cell_m3,max_tissue_displacement_m,interface_work_residual_J,mass_residual_kg,energy_residual_J,min_J")?;
 let mut steps=0;
 while s.time<duration{
  let mouth=p*(s.time/0.0002).min(1.);
  let out:Vec<_>=(0..8).map(|i|0.15*mouth*(i%4) as f64/3.).collect();
  let a=s.step(mouth,&out,duration-s.time)?;steps+=1;
  if steps%50==0||s.time>=duration{writeln!(w,"{},{},{},{},{},{},{},{},{},{},{}",a.time,a.dt,a.min_pressure,a.max_pressure,a.flow_mass,a.min_volume,a.displacement,a.wall_work_residual,a.mass_residual,a.energy_residual,a.tissue_j)?;}
 }
 w.flush()?;eprintln!("coupled local steps={steps} duration={duration} viscosity={mu:e} elastic_stride={} elastic_evals={} elapsed_s={:.9}",s.stride,s.elastic_evals,start.elapsed().as_secs_f64());
 let mut state=BufWriter::new(File::create(format!("{}.state",args[4]))?);
 for x in s.r.iter().chain(s.v.iter()).flat_map(|a|a.iter()).chain(s.grid.values.iter().flat_map(|a|a.iter())){state.write_all(&x.to_le_bytes())?;}state.flush()?;Ok(())
}
#[cfg(test)]
mod tests{
 use super::*;
 #[test]fn adjoint_mapping_preserves_virtual_work(){
  let c=Config::default();let m=Map::new(c,[c.nx-1,2,4]);
  let r=vec![[0.1,-0.2,0.3];2*c.nx*c.nz*2];
  let ff:Vec<_>=(0..m.weights.len()).map(|i|[i as f64*0.1,0.4,-0.7]).collect();
  let a=m.positions(&r).iter().zip(&ff).map(|(&a,&b)|dot(a,b)).sum::<f64>();
  let b=m.transpose(&ff,r.len()).iter().zip(&r).map(|(&a,&b)|dot(a,b)).sum::<f64>();
  assert!((a-b).abs()<1e-10);
 }
 #[test]fn zero_gauge_is_equilibrium(){
  let mut s=Coupled::new(Config::default(),2,4).unwrap();
  for _ in 0..100{let a=s.step(0.,&[0.;8],1e-7).unwrap();assert!(a.displacement<1e-12);assert!(a.max_pressure.abs()<1e-6);}
 }
 #[test]fn viscous_fluid_transfers_work_to_deforming_fem(){
  let mut s=Coupled::new(Config::default(),2,4).unwrap();s.set_viscosity(1.8e-5).unwrap();
  let mut last=None;
  for i in 0..1000{
   let a=s.step(1000.*(i as f64/100.).min(1.),&[0.,100.,200.,300.,0.,100.,200.,300.],1e-7).unwrap();
   assert!(a.wall_work_residual.abs()<1e-12);
   assert!(a.mass_residual.abs()<1e-17);assert!(a.energy_residual.abs()<1e-12);last=Some(a);
  }
  let a=last.unwrap();assert!(a.displacement>1e-10);assert!(a.max_pressure-a.min_pressure>1.);
 }
 #[test]fn nonuniform_pressure_deforms_tissue_and_conserves_interface_work(){
  let mut s=Coupled::new(Config::default(),2,4).unwrap();let mut last=None;
  for i in 0..1000{let p=1000.*(i as f64/100.).min(1.);
   let a=s.step(p,&[0.,100.,200.,300.,0.,100.,200.,300.],1e-7).unwrap();
   assert!(a.wall_work_residual.abs()<1e-12);
   assert!(a.mass_residual.abs()<1e-17);assert!(a.energy_residual.abs()<1e-12);last=Some(a);
  }
  let a=last.unwrap();eprintln!("{a:?}");assert!(a.displacement>1e-10);assert!(a.max_pressure-a.min_pressure>1.);
 }
}
 // Experimental spatial feedback using the existing linear 3D cut-cell bore.
 // No closed energy balance across compressible/linear models: volume and
 // enthalpy conversion, lag, exact surface overlap and radiation need validation.
 pub fn run_bore(args:&[String])->Result<()>{
  use super::{geometry, fsi_port::{PortMap,LinearGraph}};
  use std::{fs::File,io::{Write,BufWriter},time::Instant};
  if !(6..=8).contains(&args.len()){return Err("usage: fsi-bore PRESSURE_PA MACRO_STEPS TRACE.csv feedback|off [ELASTIC_STRIDE] [CFL_FACTOR]".into())}
  let mouth:f64=args[2].parse()?;let count:usize=args[3].parse()?;
  let feedback=match args[5].as_str(){"feedback"=>true,"off"=>false,_=>return Err("invalid feedback control".into())};
  if !mouth.is_finite()||!(0.0..=6000.).contains(&mouth)||!(1..=2000).contains(&count){return Err("invalid coupled experiment".into())}
  let h=0.008;
  let (mesh,meta)=geometry::build_adaptive(geometry::Kind::Circular,h,0.001,0.001,2,0.)?;
  let dt=mesh.dt;
  let mut s=Coupled::new(Config{length:0.002,..Config::default()},2,4)?;
  s.set_viscosity(1.8e-5)?;
  s.stride=args.get(6).map(|v|v.parse()).transpose()?.unwrap_or(1);
  s.cfl_factor=args.get(7).map(|v|v.parse()).transpose()?.unwrap_or(1.);
  if ![1,8,32,64].contains(&s.stride)||![1.,2.,3.,4.].contains(&s.cfl_factor){return Err("invalid experimental bore step options".into())}
  let [nx,ny,nz]=s.grid.dims;
  let mut patches=Vec::new();
  for j in 0..ny{for k in 0..nz{
   let ids=[Grid::index(s.grid.dims,nx,j,k),Grid::index(s.grid.dims,nx,j+1,k),Grid::index(s.grid.dims,nx,j,k+1),Grid::index(s.grid.dims,nx,j+1,k+1)];
   patches.push([ids.iter().map(|&i|s.grid.points[i][1]).sum::<f64>()/4.,ids.iter().map(|&i|s.grid.points[i][2]).sum::<f64>()/4.]);
  }}
  let map=PortMap::new(&mesh,&meta,&patches,0.0025)?;
  let mut graph=LinearGraph::new(&mesh,h)?;
  let start=Instant::now();let mut w=BufWriter::new(File::create(&args[4])?);
  writeln!(w,"time_s,feedback,min_port_pa,max_port_pa,applied_port_span_pa,probe_pa,displacement_m,outlet_mass_kg_s,source_volume_m3,source_energy_J,source_work_residual_J,lag_work_difference_J,front_work_J,max_local_interface_residual_J")?;
  let probe=meta.x.iter().enumerate().min_by(|(_,a),(_,b)|(*a-0.03).abs().total_cmp(&(*b-0.03).abs())).ok_or("missing probe")?.0;
  let mut steps=0usize;
  for n in 0..count{
   let pressure=map.pressure(&graph.p)?;
   let applied=if feedback{pressure.clone()}else{vec![0.;patches.len()]};
   let target=(n+1) as f64*dt;let mut volume=vec![0.;patches.len()];
   let mut max_res=0.0_f64;let mut front=0.;let mut last=None;
   while target-s.time>dt*1e-10{
    let p=mouth*(s.time/0.0002).min(1.);
    let a=s.step(p,&applied,target-s.time)?;
    for (v,q) in volume.iter_mut().zip(&a.port_volume){*v+=q;}
    max_res=max_res.max(a.wall_work_residual.abs());front+=a.front_work;steps+=1;last=Some(a);
   }
   let a=last.ok_or("missing local step")?;
   graph.propagate();let (energy,work)=graph.inject(&map,&volume)?;
   let lag=work-applied.iter().zip(&volume).map(|(p,v)|p*v).sum::<f64>();
   let p=map.pressure(&graph.p)?;
   let min=p.iter().copied().fold(f64::INFINITY,f64::min);let max=p.iter().copied().fold(f64::NEG_INFINITY,f64::max);
   let span=applied.iter().copied().fold(f64::NEG_INFINITY,f64::max)-applied.iter().copied().fold(f64::INFINITY,f64::min);
   if !graph.p.iter().all(|v|v.is_finite()&&v.abs()<0.1*P0){return Err("linear bore amplitude guard".into())}
   writeln!(w,"{},{},{},{},{},{},{},{},{},{},{},{},{},{}",s.time,usize::from(feedback),min,max,span,graph.p[probe],a.displacement,a.flow_mass,volume.iter().sum::<f64>(),energy,energy-work,lag,front,max_res)?;
  }
  w.flush()?;eprintln!("FSI_BORE feedback={feedback} cells={} macro_steps={count} fluid_steps={steps} dt={dt:e} elapsed_s={:.9}",graph.p.len(),start.elapsed().as_secs_f64());
  Ok(())
 }
