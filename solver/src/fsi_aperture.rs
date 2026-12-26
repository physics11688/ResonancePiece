//! 3-D compressible ALE aperture; optional full viscous stress and heat conduction.
 //! General moving hexahedra; three velocity components, six face fluxes.
 //! First-order Rusanov; no closure/contact remesh or coupled bore yet.
use super::Result;
pub type V3=[f64;3];
type U=[f64;5]; // mass density, three momentum densities, total energy density
const GAMMA:f64=1.4;
const P0:f64=101325.;
const RHO:f64=1.2;
const GAS_R:f64=287.05;
const PR:f64=0.71;
const CP:f64=GAMMA*GAS_R/(GAMMA-1.);
fn add(a:V3,b:V3)->V3{std::array::from_fn(|i|a[i]+b[i])}
fn sub(a:V3,b:V3)->V3{std::array::from_fn(|i|a[i]-b[i])}
fn mul(a:V3,k:f64)->V3{a.map(|x|x*k)}
fn dot(a:V3,b:V3)->f64{a.iter().zip(b).map(|(x,y)|x*y).sum()}
fn cross(a:V3,b:V3)->V3{[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]}
fn norm(a:V3)->f64{dot(a,a).sqrt()}
fn primitive(u:U)->Result<(f64,V3,f64,f64)>{
 let r=u[0];if !r.is_finite()||r<=0.{return Err("nonpositive density".into())}
 let v=[u[1]/r,u[2]/r,u[3]/r];let p=(GAMMA-1.)*(u[4]-0.5*r*dot(v,v));
 if !p.is_finite()||p<=0.||v.iter().any(|x|!x.is_finite()){return Err("nonphysical Euler state".into())}
 Ok((r,v,p,(GAMMA*p/r).sqrt()))
}
fn state(r:f64,v:V3,p:f64)->U{[r,r*v[0],r*v[1],r*v[2],p/(GAMMA-1.)+0.5*r*dot(v,v)]}
type Primitive=(f64,V3,f64,f64);
#[inline]fn flux(u:U,pr:Primitive,n:V3,w:f64)->(U,f64){
 let (_,v,p,c)=pr;let vn=dot(v,n);
 let mut f=u.map(|x|x*(vn-w));for j in 0..3{f[j+1]+=p*n[j]}f[4]+=p*vn;
 (f,(vn-w).abs()+c)
}
#[inline]fn rusanov(a:U,b:U,pa:Primitive,pb:Primitive,n:V3,w:f64)->U{
 let (fa,sa)=flux(a,pa,n,w);let (fb,sb)=flux(b,pb,n,w);
 std::array::from_fn(|i|0.5*(fa[i]+fb[i]-sa.max(sb)*(b[i]-a[i])))
}
#[derive(Clone,Copy,Debug)]
enum Boundary{Interior(usize),Inlet,Outlet(usize),Wall}
struct Face{a:usize,b:Boundary,tri:[usize;3]}
#[derive(Clone,Copy)]
struct FaceGeometry{area:V3,center:V3,velocity:V3}
#[derive(Debug)]
pub struct Report{pub mass_residual:f64,pub energy_residual:f64,pub boundary_mass:f64,pub boundary_energy:f64,pub wall_work:f64,pub gauge_wall_work:f64,pub min_volume:f64,pub cfl:f64,pub outlet_mass:Vec<f64>,pub outlet_swept:Vec<f64>,pub outlet_energy:Vec<f64>,pub wall_force:Vec<V3>}
pub struct Grid{pub dims:[usize;3],pub points:Vec<V3>,pub values:Vec<U>,faces:Vec<Face>,vol:Vec<f64>,mu:f64,scratch:Scratch,areas:Vec<V3>,old_centers:Vec<V3>}
// Four reconstructed primitive gradients: all three velocity components and T.
// A rank-complete least-squares system includes wall and open-boundary samples.
type Grad=[[f64;3];4];
#[derive(Default)]
struct Scratch{
 newvol:Vec<f64>,new_areas:Vec<V3>,prim:Vec<Primitive>,mid:Vec<V3>,displacement:Vec<V3>,
 centers:Vec<V3>,samples:Vec<[f64;4]>,geometry:Vec<FaceGeometry>,m:Vec<[[f64;3];3]>,
 rhs:Vec<Grad>,gradients:Vec<Grad>,q:Vec<U>,swept:Vec<f64>,spectral:Vec<f64>,next:Vec<U>,
 cfl_s:Vec<f64>,
}
fn sample(p:Primitive)->[f64;4]{[p.1[0],p.1[1],p.1[2],p.2/(p.0*GAS_R)]}
fn solve_gradient(m:[V3;3],rhs:Grad)->Result<Grad>{
 let cof=[cross(m[1],m[2]),cross(m[2],m[0]),cross(m[0],m[1])];
 let d=dot(m[0],cof[0]);
 if !d.is_finite()||d<=1e-15{return Err("singular ALE viscous gradient".into())}
 let inv=1./d;
 Ok(std::array::from_fn(|j|std::array::from_fn(|k|dot(cof[k],rhs[j])*inv)))
}
fn stress(g:Grad,n:V3,mu:f64)->V3{
 let div=g[0][0]+g[1][1]+g[2][2];
 std::array::from_fn(|i|mu*(0..3).map(|j|(g[i][j]+g[j][i]-if i==j{2.*div/3.}else{0.})*n[j]).sum::<f64>())
}
fn viscous(g:Grad,n:V3,v:V3,mu:f64,adiabatic:bool)->U{
 let t=stress(g,n,mu);let heat=if adiabatic{0.}else{mu*CP/PR*dot(g[3],n)};
 [0.,-t[0],-t[1],-t[2],-dot(t,v)-heat]
}
// Correct the averaged gradient along a nonorthogonal center-to-center/face vector.
fn correct(mut g:Grad,d:V3,delta:[f64;4],n:V3)->Result<Grad>{
 let dist=dot(d,n);
 if !dist.is_finite()||dist<=1e-12{return Err("nonpositive ALE viscous normal distance".into())}
 let inv=1./dist;
 for k in 0..4{let error=(delta[k]-dot(g[k],d))*inv;g[k]=add(g[k],mul(n,error));}
 Ok(g)
}
impl Grid{
 pub fn set_viscosity(&mut self,mu:f64)->Result<()>{
  if !mu.is_finite()||mu<0.||mu>0.001{return Err("invalid dynamic viscosity".into())}
  self.mu=mu;Ok(())
 }
 fn centers_into(&self,pts:&[V3],centers:&mut Vec<V3>){
  let [nx,ny,nz]=self.dims;centers.clear();centers.reserve(self.values.len());
  for i in 0..nx{for j in 0..ny{for k in 0..nz{
   let mut c=[0.;3];
   for x in 0..2{for y in 0..2{for z in 0..2{c=add(c,pts[Self::index(self.dims,i+x,j+y,k+z)]);}}}
   centers.push(mul(c,0.125));
  }}}
 }
 fn centers(&self,pts:&[V3])->Vec<V3>{let mut c=Vec::new();self.centers_into(pts,&mut c);c}
 fn gradients(&self,prim:&[[f64;4]],centers:&[V3],geometry:&[FaceGeometry],closed:bool,m:&mut Vec<[[f64;3];3]>,rhs:&mut Vec<Grad>,out:&mut Vec<Grad>)->Result<()>{
  m.resize(prim.len(),[[0.;3];3]);m.fill([[0.;3];3]);rhs.resize(prim.len(),[[0.;3];4]);rhs.fill([[0.;3];4]);
  let mut accumulate=|i:usize,d:V3,delta:[f64;4]|->Result<()>{
   let d2=dot(d,d);if !d2.is_finite()||d2<=1e-24{return Err("degenerate ALE gradient sample".into())}
   let inv=1./d2;
   for k in 0..3{for l in 0..3{m[i][k][l]+=d[k]*d[l]*inv;}}
   for k in 0..4{for l in 0..3{rhs[i][k][l]+=delta[k]*d[l]*inv;}}
   Ok(())
  };
  for (f,geom) in self.faces.iter().zip(geometry){
   let a=f.a;let sa=prim[a];
   match f.b{
    Boundary::Interior(b)=>{
     let d=sub(centers[b],centers[a]);let sb=prim[b];
     let delta=std::array::from_fn(|k|sb[k]-sa[k]);
     accumulate(a,d,delta)?;accumulate(b,mul(d,-1.),delta.map(|x|-x))?;
    }
    _=>{
     let d=sub(geom.center,centers[a]);
     let wall=closed||matches!(f.b,Boundary::Wall);
     let vel=geom.velocity;
     // Open faces: extrapolated velocity/T (no imposed diffusive traction).
     // Walls: no slip, temperature extrapolation in the gradient stencil;
     // actual wall heat flux is set to zero independently.
     let delta=if wall{[vel[0]-sa[0],vel[1]-sa[1],vel[2]-sa[2],0.]}else{[0.;4]};
     accumulate(a,d,delta)?;
    }
   }
  }
  out.clear();for i in 0..prim.len(){out.push(solve_gradient(m[i],rhs[i])?);}Ok(())
 }

 pub fn index(d:[usize;3],i:usize,j:usize,k:usize)->usize{(i*(d[1]+1)+j)*(d[2]+1)+k}
 pub fn rectangular(d:[usize;3],length:f64,gap:f64,width:f64)->Result<Self>{
  if d.iter().any(|&n|n==0||n>64)||[length,gap,width].iter().any(|x|!x.is_finite()||*x<=0.){return Err("invalid local grid".into())}
  let mut points=Vec::new();
  for i in 0..=d[0]{for j in 0..=d[1]{for k in 0..=d[2]{
   points.push([length*i as f64/d[0] as f64,gap*(j as f64/d[1] as f64-0.5),width*(k as f64/d[2] as f64-0.5)]);
  }}}
  Self::new(d,points)
 }
 pub fn new(d:[usize;3],points:Vec<V3>)->Result<Self>{
  let [nx,ny,nz]=d;
  if d.iter().any(|&n|n==0||n>64)||points.len()!=(nx+1)*(ny+1)*(nz+1){return Err("grid shape".into())}
  let cell=|i,j,k|(i*ny+j)*nz+k;
  let idx=|i,j,k|Self::index(d,i,j,k);
  let mut faces=Vec::new();
  for i in 0..nx{for j in 0..ny{for k in 0..nz{
   let a=cell(i,j,k);
   let v=[idx(i,j,k),idx(i+1,j,k),idx(i,j+1,k),idx(i+1,j+1,k),idx(i,j,k+1),idx(i+1,j,k+1),idx(i,j+1,k+1),idx(i+1,j+1,k+1)];
   let mut face=|q:[usize;4],b|{faces.push(Face{a,b,tri:[v[q[0]],v[q[1]],v[q[2]]]});faces.push(Face{a,b,tri:[v[q[0]],v[q[2]],v[q[3]]]});};
   if i==0{face([0,4,6,2],Boundary::Inlet)}
   face([1,3,7,5],if i+1==nx{Boundary::Outlet(j*nz+k)}else{Boundary::Interior(cell(i+1,j,k))});
   if j==0{face([0,1,5,4],Boundary::Wall)}
   face([2,6,7,3],if j+1==ny{Boundary::Wall}else{Boundary::Interior(cell(i,j+1,k))});
   if k==0{face([0,2,3,1],Boundary::Wall)}
   face([4,5,7,6],if k+1==nz{Boundary::Wall}else{Boundary::Interior(cell(i,j,k+1))});
  }}}
  let mut s=Self{dims:d,points,values:vec![state(RHO,[0.;3],P0);nx*ny*nz],faces,vol:vec![],mu:0.,scratch:Scratch::default(),areas:Vec::new(),old_centers:Vec::new()};
  s.vol=s.volumes(&s.points)?;s.areas=s.faces.iter().map(|f|Self::area(&s.points,f.tri)).collect();s.old_centers=s.centers(&s.points);Ok(s)
 }
 fn area(pts:&[V3],t:[usize;3])->V3{mul(cross(sub(pts[t[1]],pts[t[0]]),sub(pts[t[2]],pts[t[0]])),0.5)}
 fn volumes(&self,pts:&[V3])->Result<Vec<f64>>{
  let mut v=vec![0.;self.values.len()];
  for f in &self.faces{let a=Self::area(pts,f.tri);let c=mul(add(add(pts[f.tri[0]],pts[f.tri[1]]),pts[f.tri[2]]),1./3.);
   let q=dot(a,c)/3.;v[f.a]+=q;if let Boundary::Interior(b)=f.b{v[b]-=q}
  }
  if v.iter().any(|x|!x.is_finite()||*x<=1e-18){return Err("inverted or closed aperture cell; remesh required".into())}Ok(v)
 }
 pub fn stable_dt(&self)->Result<f64>{
  let speed:Vec<f64>=self.values.iter().map(|&u|primitive(u).map(|(_,v,_,c)|norm(v)+c)).collect::<Result<_>>()?;
  let mut s=vec![0.;self.values.len()];
  let centers=if self.mu>0.{self.centers(&self.points)}else{Vec::new()};
  for f in &self.faces{let area=Self::area(&self.points,f.tri);let a=norm(area);
   s[f.a]+=a*speed[f.a];if let Boundary::Interior(b)=f.b{s[b]+=a*speed[b]}
   if self.mu>0.{
    let n=mul(area,1./a);
    let d=match f.b{Boundary::Interior(b)=>sub(centers[b],centers[f.a]),_=>sub(mul(f.tri.iter().fold([0.;3],|s,&k|add(s,self.points[k])),1./3.),centers[f.a])};
    let distance=dot(d,n);if !distance.is_finite()||distance<=1e-12{return Err("invalid diffusive CFL geometry".into())}
    let coeff=2.*self.mu*(4./3_f64).max(GAMMA/PR)*a/distance;
    s[f.a]+=coeff/self.values[f.a][0];
    if let Boundary::Interior(b)=f.b{s[b]+=coeff/self.values[b][0];}
   }
  }
  Ok(self.vol.iter().zip(s).map(|(v,s)|0.35*v/s.max(1e-30)).fold(f64::INFINITY,f64::min))
 }
 pub fn cached_dt(&mut self)->Result<f64>{
  let speed:Vec<f64>=self.values.iter().map(|&u|primitive(u).map(|(_,v,_,c)|norm(v)+c)).collect::<Result<_>>()?;
  let s=&mut self.scratch.cfl_s;s.resize(self.values.len(),0.);s.fill(0.);
  let centers=&self.old_centers;
  for (f,&area) in self.faces.iter().zip(&self.areas){let a=norm(area);
   s[f.a]+=a*speed[f.a];if let Boundary::Interior(b)=f.b{s[b]+=a*speed[b]}
   if self.mu>0.{
    let n=mul(area,1./a);
    let d=match f.b{Boundary::Interior(b)=>sub(centers[b],centers[f.a]),_=>sub(mul(f.tri.iter().fold([0.;3],|s,&k|add(s,self.points[k])),1./3.),centers[f.a])};
    let distance=dot(d,n);if !distance.is_finite()||distance<=1e-12{return Err("invalid diffusive CFL geometry".into())}
    let coeff=2.*self.mu*(4./3_f64).max(GAMMA/PR)*a/distance;
    s[f.a]+=coeff/self.values[f.a][0];
    if let Boundary::Interior(b)=f.b{s[b]+=coeff/self.values[b][0];}
   }
  }
  Ok(self.vol.iter().zip(s.iter().copied()).map(|(v,s)|0.35*v/s.max(1e-30)).fold(f64::INFINITY,f64::min))
 }
 pub fn pressure(&self)->Result<Vec<f64>>{self.values.iter().map(|&u|primitive(u).map(|a|a.2)).collect()}
 // Pressure reservoirs at both axial ends, one downstream pressure per transverse cell.
 // For a wall, the impermeability condition has zero mass flux and p*w work.
 // new_points describes the same topology at t+dt; triangle swept volumes use Simpson.
 pub fn advance(&mut self,dt:f64,new_points:Vec<V3>,mouth:f64,outlet:&[f64],closed:bool)->Result<Report>{
  if new_points.len()!=self.points.len()||outlet.len()!=self.dims[1]*self.dims[2]||!dt.is_finite()||dt<=0.||mouth<=0.||outlet.iter().any(|p|!p.is_finite()||*p<=0.){return Err("invalid boundary".into())}
  let mut buf=std::mem::take(&mut self.scratch);
  let newvol=&mut buf.newvol;newvol.resize(self.values.len(),0.);newvol.fill(0.);
  buf.new_areas.clear();
  for f in &self.faces{
   let area=Self::area(&new_points,f.tri);
   let c=mul(add(add(new_points[f.tri[0]],new_points[f.tri[1]]),new_points[f.tri[2]]),1./3.);
   let q=dot(area,c)/3.;newvol[f.a]+=q;if let Boundary::Interior(b)=f.b{newvol[b]-=q}buf.new_areas.push(area);
  }
  let new_areas=&buf.new_areas;
  if newvol.iter().any(|x|!x.is_finite()||*x<=1e-18){return Err("inverted or closed aperture cell; remesh required".into())}
  buf.prim.clear();for &u in &self.values{buf.prim.push(primitive(u)?);}let prim=&buf.prim;
  buf.mid.clear();buf.mid.extend(self.points.iter().zip(&new_points).map(|(&a,&b)|mul(add(a,b),0.5)));let mid=&buf.mid;
  buf.displacement.clear();buf.displacement.extend(new_points.iter().zip(&self.points).map(|(&a,&b)|sub(a,b)));let displacement=&buf.displacement;
  buf.centers.clear();buf.samples.clear();
  if self.mu>0.{self.centers_into(mid,&mut buf.centers);buf.samples.extend(prim.iter().copied().map(sample));}
  let centers=&buf.centers;let samples=&buf.samples;
  buf.geometry.clear();
  buf.geometry.extend(self.faces.iter().zip(new_areas).zip(&self.areas).map(|((f,&new_area),&old_area)|FaceGeometry{
   area:mul(add(add(old_area,mul(Self::area(mid,f.tri),4.)),new_area),1./6.),
   center:mul(f.tri.iter().fold([0.;3],|s,&k|add(s,mid[k])),1./3.),
   velocity:mul(f.tri.iter().fold([0.;3],|s,&k|add(s,displacement[k])),1./(3.*dt))
  }));
  let geometry=&buf.geometry;
  if self.mu>0.{self.gradients(samples,centers,geometry,closed,&mut buf.m,&mut buf.rhs,&mut buf.gradients)?;}
  let gradients=&buf.gradients;
  buf.q.clear();buf.q.extend(self.values.iter().zip(&self.vol).map(|(u,v)|u.map(|x|x*v)));let q=&mut buf.q;
  let before_mass=q.iter().map(|u|u[0]).sum::<f64>();let before_energy=q.iter().map(|u|u[4]).sum::<f64>();
  let mut rep=Report{mass_residual:0.,energy_residual:0.,boundary_mass:0.,boundary_energy:0.,wall_work:0.,gauge_wall_work:0.,min_volume:newvol.iter().copied().fold(f64::INFINITY,f64::min),cfl:0.,outlet_mass:vec![0.;outlet.len()],outlet_swept:vec![0.;outlet.len()],outlet_energy:vec![0.;outlet.len()],wall_force:vec![[0.;3];new_points.len()]};
  buf.swept.resize(q.len(),0.);buf.swept.fill(0.);let swept=&mut buf.swept;
  buf.spectral.resize(q.len(),0.);buf.spectral.fill(0.);let spectral=&mut buf.spectral;
  for (f,geom) in self.faces.iter().zip(geometry){
   let area=geom.area;
   let a=norm(area);if a<=1e-20{return Err("degenerate face".into())}let n=mul(area,1./a);
   let vel=geom.velocity;
   let w=dot(vel,n);swept[f.a]+=dt*a*w;
   let ua=self.values[f.a];let (ra,va,pa,ca)=prim[f.a];
   let mut speed=(dot(va,n)-w).abs()+ca;
   let wall=closed&&!matches!(f.b,Boundary::Interior(_))||matches!(f.b,Boundary::Wall);
   let mut fl=if wall{
    // No penetration: pressure traction on moving boundary, equal/opposite wall work.
    for &k in &f.tri{rep.wall_force[k]=add(rep.wall_force[k],mul(area,(pa-P0)/3.));}
    rep.wall_work-=dt*pa*a*w;
    rep.gauge_wall_work-=dt*(pa-P0)*a*w;
    [0.,pa*n[0],pa*n[1],pa*n[2],pa*w]
   }else{match f.b{
    Boundary::Interior(b)=>{let (_,vb,_,cb)=prim[b];speed=speed.max((dot(vb,n)-w).abs()+cb);rusanov(ua,self.values[b],prim[f.a],prim[b],n,w)}
    Boundary::Inlet|Boundary::Outlet(_)=>{let p=match f.b{Boundary::Inlet=>mouth,Boundary::Outlet(k)=>outlet[k],_=>unreachable!()};
      // Reservoir ghost pressure, local extrapolated velocity; low-Mach first-order boundary.
      let rb=ra*(p/pa).powf(1./GAMMA);let ub=state(rb,va,p);
      speed=speed.max((dot(va,n)-w).abs()+(GAMMA*p/rb).sqrt());rusanov(ua,ub,prim[f.a],primitive(ub)?,n,w)}
    Boundary::Wall=>unreachable!()
   }};
   // The wall traction and the fluid energy flux use the same stress and
   // face-averaged wall velocity, so the existing transpose map transfers work.
   if self.mu>0.{
    let sa=samples[f.a];
    let mut diff_coeff=0.;
    if wall{
     let d=sub(geom.center,centers[f.a]);
     let delta=[vel[0]-sa[0],vel[1]-sa[1],vel[2]-sa[2],0.];
     let g=correct(gradients[f.a],d,delta,n)?;
     let vf=viscous(g,n,vel,self.mu,true);
     for k in 0..5{fl[k]+=vf[k];}
     let traction=mul([vf[1],vf[2],vf[3]],a);
     for &k in &f.tri{rep.wall_force[k]=add(rep.wall_force[k],mul(traction,1./3.));}
     rep.wall_work-=dt*a*vf[4];rep.gauge_wall_work-=dt*a*vf[4];
     diff_coeff=2.*self.mu*(4./3_f64).max(GAMMA/PR)*a/dot(d,n);
    }else if let Boundary::Interior(b)=f.b{
     let sb=samples[b];let d=sub(centers[b],centers[f.a]);
     let average=std::array::from_fn(|i|mul(add(gradients[f.a][i],gradients[b][i]),0.5));
     let g=correct(average,d,std::array::from_fn(|k|sb[k]-sa[k]),n)?;
     let vf=viscous(g,n,mul(add(va,prim[b].1),0.5),self.mu,false);
     for k in 0..5{fl[k]+=vf[k];}
     diff_coeff=2.*self.mu*(4./3_f64).max(GAMMA/PR)*a/dot(d,n);
     spectral[b]+=diff_coeff/prim[b].0;
    }
    spectral[f.a]+=diff_coeff/ra;
   }
   spectral[f.a]+=a*speed;
   for k in 0..5{q[f.a][k]-=dt*a*fl[k]}
   match f.b{Boundary::Interior(b)=>{for k in 0..5{q[b][k]+=dt*a*fl[k]}swept[b]-=dt*a*w;spectral[b]+=a*speed;}
    _=>{rep.boundary_mass-=dt*a*fl[0];rep.boundary_energy-=dt*a*fl[4];
     if let Boundary::Outlet(k)=f.b{rep.outlet_mass[k]+=dt*a*fl[0];if !wall{rep.outlet_swept[k]+=dt*a*w;}rep.outlet_energy[k]+=dt*a*fl[4];}}
   }
  }
  buf.next.clear();let next=&mut buf.next;
  for i in 0..q.len(){
   if (newvol[i]-self.vol[i]-swept[i]).abs()>1e-9*self.vol[i].max(newvol[i]){return Err("geometric conservation law residual".into())}
   rep.cfl=rep.cfl.max(dt*spectral[i]/self.vol[i].min(newvol[i]));
   let u=q[i].map(|x|x/newvol[i]);primitive(u)?;next.push(u);
  }
  if rep.cfl>0.8{return Err(format!("ALE CFL exceeded: {}",rep.cfl).into())}
  rep.mass_residual=q.iter().map(|u|u[0]).sum::<f64>()-before_mass-rep.boundary_mass;
  rep.energy_residual=q.iter().map(|u|u[4]).sum::<f64>()-before_energy-rep.boundary_energy;
  self.points=new_points;std::mem::swap(&mut self.values,&mut buf.next);std::mem::swap(&mut self.vol,&mut buf.newvol);
  std::mem::swap(&mut self.areas,&mut buf.new_areas);
  // Compute the next-step center cache once. Public points are read-only in Coupled.
  let mut old_centers=std::mem::take(&mut self.old_centers);self.centers_into(&self.points,&mut old_centers);self.old_centers=old_centers;
  self.scratch=buf;Ok(rep)
 }
}
#[cfg(test)]
mod tests{
 use super::*;
 #[test]fn full_stress_and_thermal_flux(){
  let g=[[0.,20.,0.],[30.,0.,0.],[0.,0.,0.],[1000.,0.,0.]];
  let mu=1.8e-5;let f=viscous(g,[1.,0.,0.],[0.,2.,0.],mu,false);
  assert!((f[2]+50.*mu).abs()<1e-14);
  assert!((f[4]+100.*mu+mu*CP/PR*1000.).abs()<1e-12);
  let wall=viscous(g,[1.,0.,0.],[0.,2.,0.],mu,true);
  assert!((wall[4]+100.*mu).abs()<1e-14);
 }
 #[test]fn no_slip_shear_removes_momentum_and_preserves_energy(){
  let mut a=Grid::rectangular([3,4,3],0.002,0.0004,0.003).unwrap();
  let mut b=Grid::rectangular([3,4,3],0.002,0.0004,0.003).unwrap();
  b.set_viscosity(1.8e-5).unwrap();
  for u in &mut a.values{*u=state(RHO,[5.,0.,0.],P0);}
  b.values.clone_from(&a.values);
  let dt=b.stable_dt().unwrap()*0.25;
  let ra=a.advance(dt,a.points.clone(),P0,&[P0;12],true).unwrap();
  let rb=b.advance(dt,b.points.clone(),P0,&[P0;12],true).unwrap();
  let ma=a.values.iter().zip(&a.vol).map(|(q,v)|q[1]*v).sum::<f64>();
  let mb=b.values.iter().zip(&b.vol).map(|(q,v)|q[1]*v).sum::<f64>();
  assert!(mb<ma);
  assert!(rb.wall_force.iter().map(|f|f[0]).sum::<f64>()>ra.wall_force.iter().map(|f|f[0]).sum::<f64>());
  assert!(rb.energy_residual.abs()<1e-13);assert!(rb.mass_residual.abs()<1e-18);
  assert_eq!(rb.wall_work,0.);
 }
 #[test]fn translating_viscous_grid_preserves_uniform_flow(){
  let mut g=Grid::rectangular([3,3,4],0.002,0.0004,0.004).unwrap();
  g.set_viscosity(1.8e-5).unwrap();
  let vel=[1.,-0.3,0.6];let q=state(RHO,vel,P0);g.values.fill(q);
  for _ in 0..5{
   let dt=g.stable_dt().unwrap()*0.25;
   let next=g.points.iter().map(|&p|add(p,mul(vel,dt))).collect();
   let report=g.advance(dt,next,P0,&[P0;12],true).unwrap();
   assert!(report.mass_residual.abs()<1e-18);assert!(report.energy_residual.abs()<1e-13);
  }
  for u in &g.values{for j in 0..5{assert!((u[j]-q[j]).abs()<1e-8*(1.+q[j].abs()));}}
 }
 #[test]fn uniform_three_dimensional_equilibrium(){
  let mut g=Grid::rectangular([4,3,5],0.002,0.0004,0.004).unwrap();let dt=g.stable_dt().unwrap();
  for _ in 0..50{let r=g.advance(dt,g.points.clone(),P0,&[P0;15],true).unwrap();assert!(r.mass_residual.abs()<1e-18);assert!(r.energy_residual.abs()<1e-13);}
  assert!(g.pressure().unwrap().iter().all(|p|(p-P0).abs()<1e-7));
 }
 #[test]fn moving_wall_conservation_and_local_traction(){
  let mut g=Grid::rectangular([3,3,4],0.002,0.0004,0.004).unwrap();
  let base=g.points.clone();let dt=g.stable_dt().unwrap();
  let mut work=0.;let mut external=0.;
  for n in 1..=80{
   let pts=base.iter().map(|v|[v[0],v[1]*(1.+0.02*n as f64/80.*(1.+100.*v[2])),v[2]]).collect();
   let r=g.advance(dt*0.5,pts,P0,&[P0;12],true).unwrap();
   work+=r.wall_work;external+=r.boundary_energy;
   assert!(r.mass_residual.abs()<1e-18);assert!(r.energy_residual.abs()<1e-13);assert!(r.cfl<0.8);
  }
  assert!(work<0.);assert!((work-external).abs()<1e-14);
  let p=g.pressure().unwrap();assert!(p.iter().copied().fold(f64::NEG_INFINITY,f64::max)-p.iter().copied().fold(f64::INFINITY,f64::min)>1.);
 }
 #[test]fn nonuniform_downstream_pressure_produces_transverse_velocity(){
  let mut g=Grid::rectangular([4,3,5],0.002,0.0004,0.004).unwrap();
  let out:Vec<_>=(0..15).map(|i|P0+200.*(i%5) as f64).collect();
  for _ in 0..300{let dt=g.stable_dt().unwrap()*0.5;g.advance(dt,g.points.clone(),P0+1000.,&out,false).unwrap();}
  assert!(g.values.iter().any(|u|(u[3]/u[0]).abs()>1e-4));
 }
 #[test]fn rejects_closed_mesh(){let mut g=Grid::rectangular([2,2,2],0.002,0.0004,0.004).unwrap();let pts=g.points.iter().map(|p|[p[0],0.,p[2]]).collect();assert!(g.advance(1e-8,pts,P0,&[P0;4],true).is_err());}
}