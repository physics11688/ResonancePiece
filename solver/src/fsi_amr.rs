//! Static two-level 3D Cartesian refinement with conservative local time stepping.
//! Periodic verification domain; no moving geometry or dynamic regridding yet.
//! Every interface flux is integrated exactly once and credited to both cells.
//! First-order time coupling: coarse states/gradients held during fine substeps.
use super::{Result,fsi_fluid3d::{State,Primitive,Gas,state,rusanov,roe,viscous_flux}};
use std::{collections::BTreeMap,f64::consts::TAU,time::Instant};
type V3=[f64;3];
type Grad=[[f64;3];4];
fn dot(a:V3,b:V3)->f64{a[0]*b[0]+a[1]*b[1]+a[2]*b[2]}
fn cross(a:V3,b:V3)->V3{[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]}
#[derive(Clone)]
struct Cell{center:V3,h:f64,volume:f64,fine:bool,gradient:Vec<(usize,V3)>}
#[derive(Clone,Copy)]
struct Face{a:usize,b:usize,k:usize,area:f64,delta:V3}
#[derive(Clone)]
struct Domain{
    cells:Vec<Cell>,coarse:Vec<usize>,fine:Vec<usize>,slow:Vec<Face>,fast:Vec<Face>,
    q:Vec<State>,p:Vec<Primitive>,g:Vec<Grad>,pending:Vec<State>,gas:Gas,ratio:usize,
    face_updates:u64,cell_updates:u64,extent:V3,reconstruct:bool,characteristic:bool, slopes:Vec<[[f64;3];5]>,
}
impl Domain{
    fn new(shape:[usize;3],h:f64,ratio:usize,slab:std::ops::Range<usize>,gas:Gas,init:impl Fn(V3)->State)->Result<Self>{
        if shape.iter().any(|&n|!(3..=128).contains(&n))||!h.is_finite()||h<=0.||!matches!(ratio,2|4|8)||
            slab.start>=slab.end||slab.end>=shape[0]||slab.start==0||!gas.mu.is_finite()||gas.mu<0.||!gas.pr.is_finite()||gas.pr<=0.{
            return Err("invalid static refinement".into())
        }
        let extent=shape.map(|n|n as f64*h);
        let micro=shape.map(|n|n*ratio);let count=micro.iter().product::<usize>();
        if count>16_000_000{return Err("micro-grid construction limit exceeded".into())}
        let idx=|x:usize,y:usize,z:usize|(x*micro[1]+y)*micro[2]+z;
        let mut owner=vec![usize::MAX;count];let mut cells=Vec::new();let mut coarse=Vec::new();let mut fine=Vec::new();
        let hf=h/ratio as f64;
        for i in 0..shape[0]{for j in 0..shape[1]{for k in 0..shape[2]{
            let refined=slab.contains(&i);let r=if refined{ratio}else{1};let stride=ratio/r;let hh=h/r as f64;
            for a in 0..r{for b in 0..r{for c in 0..r{
                let center=[(i as f64+(a as f64+0.5)/r as f64)*h,
                    (j as f64+(b as f64+0.5)/r as f64)*h,(k as f64+(c as f64+0.5)/r as f64)*h];
                let id=cells.len();
                cells.push(Cell{center,h:hh,volume:hh.powi(3),fine:refined,gradient:Vec::new()});
                if refined{fine.push(id)}else{coarse.push(id)}
                let start=[i*ratio+a*stride,j*ratio+b*stride,k*ratio+c*stride];
                for x in start[0]..start[0]+stride{for y in start[1]..start[1]+stride{for z in start[2]..start[2]+stride{
                    owner[idx(x,y,z)]=id;
                }}}
            }}}
        }}}
        // Tile each actual face into hf^2 pieces and merge identical owner pairs.
        // Coarse-fine interfaces retain every fine face, no lost area.
        let mut faces=BTreeMap::<(usize,usize,usize),usize>::new();
        for i in 0..micro[0]{for j in 0..micro[1]{for k in 0..micro[2]{
            let a=owner[idx(i,j,k)];
            for (axis,b) in [owner[idx((i+1)%micro[0],j,k)],owner[idx(i,(j+1)%micro[1],k)],owner[idx(i,j,(k+1)%micro[2])]].into_iter().enumerate(){
                if a!=b{*faces.entry((a,b,axis)).or_default()+=1;}
            }
        }}}
        let mut slow=Vec::new();let mut fast=Vec::new();let mut links=vec![Vec::<(usize,V3,f64)>::new();cells.len()];
        let mut area_check=vec![[0.;6];cells.len()];
        for ((a,b,k),pieces) in faces{
            let area=pieces as f64*hf*hf;
            let delta:V3=std::array::from_fn(|d|{let v=cells[b].center[d]-cells[a].center[d];v-(v/extent[d]).round()*extent[d]});
            if delta[k]<=0.{return Err("invalid oriented face".into())}
            let face=Face{a,b,k,area,delta};
            area_check[a][2*k+1]+=area;area_check[b][2*k]+=area;
            let weight=area/dot(delta,delta);
            links[a].push((b,delta,weight));links[b].push((a,delta.map(|x|-x),weight));
            if cells[a].fine||cells[b].fine{fast.push(face)}else{slow.push(face)}
        }
        for (i,c) in cells.iter_mut().enumerate(){
            if area_check[i].iter().any(|a|(*a-c.h*c.h).abs()>1e-10*c.h*c.h){return Err("cell face area conservation failed".into())}
            // Weighted least-squares gradients from actual center offsets.
            let mut m=[[0.;3];3];
            for &(_,d,w) in &links[i]{for a in 0..3{for b in 0..3{m[a][b]+=w*d[a]*d[b];}}}
            let cof=[cross(m[1],m[2]),cross(m[2],m[0]),cross(m[0],m[1])];
            let det=dot(m[0],cof[0]);
            if !det.is_finite()||det<=0.{return Err("singular 3D gradient stencil".into())}
            c.gradient=links[i].iter().map(|&(j,d,w)|(j,std::array::from_fn(|a|w*dot(cof[a],d)/det))).collect();
        }
        let q=cells.iter().map(|c|init(c.center)).collect::<Vec<_>>();
        let p=q.iter().copied().map(Primitive::decode).collect::<Result<Vec<_>>>()?;
        let n=q.len();
        Ok(Self{cells,coarse,fine,slow,fast,q,p,g:vec![[[0.;3];4];n],pending:vec![[0.;5];n],gas,ratio,face_updates:0,cell_updates:0,extent,reconstruct:false,characteristic:false,slopes:vec![[[0.;3];5];n]})
    }
    fn limit(&self,ids:&[usize])->f64{
        let mut rate=0.0_f64;
        for &i in ids{
            let p=self.p[i];let h=self.cells[i].h;
            let wave=(p.v.iter().map(|v|v.abs()).sum::<f64>()+3.*p.c)/h;
            let diff=6.*(4./3_f64).max(1.4/self.gas.pr)*self.gas.mu/(p.rho*h*h);
            rate=rate.max(wave+diff);
        }
        0.15/rate
    }
    fn stable_macro_dt(&self)->f64{self.limit(&self.coarse).min(self.ratio as f64*self.limit(&self.fine))}
    fn totals(&self)->State{std::array::from_fn(|k|self.q.iter().zip(&self.cells).map(|(q,c)|q[k]*c.volume).sum())}
    fn gradients(&mut self,fine:bool){
        if self.gas.mu==0.&&!self.reconstruct{return}
        let ids=if fine{&self.fine}else{&self.coarse};
        for &i in ids{
            let p=self.p[i];
            // Fuse shared velocity gradients; inviscid runs do not need temperature.
            let mut slope=[[0.;3];5];let mut temp=[0.;3];
            for &(j,w) in &self.cells[i].gradient{
                let v=self.p[j];
                let diff=[v.rho-p.rho,v.v[0]-p.v[0],v.v[1]-p.v[1],v.v[2]-p.v[2],v.p-p.p];
                for m in 1..4{for k in 0..3{slope[m][k]+=w[k]*diff[m];}}
                if self.reconstruct{for m in [0,4]{for k in 0..3{slope[m][k]+=w[k]*diff[m];}}}
                if self.gas.mu>0.{for k in 0..3{temp[k]+=w[k]*(v.temp-p.temp);}}
            }
            if self.gas.mu>0.{self.g[i]=[slope[1],slope[2],slope[3],temp];}
            if self.reconstruct{self.slopes[i]=slope;}
        }
    }
    fn reconstructed(&self,i:usize,offset:V3)->(State,Primitive){
        let p=self.p[i];let v=[p.rho,p.v[0],p.v[1],p.v[2],p.p];
        let a:[f64;5]=std::array::from_fn(|m|v[m]+dot(self.slopes[i][m],offset));
        let q=state(a[0],[a[1],a[2],a[3]],a[4]);
        match Primitive::decode(q){Ok(p)=>(q,p),Err(_)=>(self.q[i],self.p[i])}
    }
    fn integrate(&mut self,fast:bool,dt:f64){
        let faces=if fast{&self.fast}else{&self.slow};
        for &Face{a,b,k,area,delta} in faces{
            let pa=self.p[a];let pb=self.p[b];
            let mut f=if self.reconstruct{
                // Actual subface center: tangential coordinates of the smaller cell.
                let da:V3=std::array::from_fn(|d|if d==k{0.5*self.cells[a].h}else if self.cells[a].h>self.cells[b].h{delta[d]}else{0.});
                let db:V3=std::array::from_fn(|d|da[d]-delta[d]);
                let (qa,ra)=self.reconstructed(a,da);let (qb,rb)=self.reconstructed(b,db);
                if self.characteristic{roe(qa,qb,ra,rb,k)}else{rusanov(qa,qb,ra,rb,k)}
            }else{rusanov(self.q[a],self.q[b],pa,pb,k)};
            if self.gas.mu>0.{
                let va=[pa.v[0],pa.v[1],pa.v[2],pa.temp];let vb=[pb.v[0],pb.v[1],pb.v[2],pb.temp];
                let mut g:Grad=std::array::from_fn(|m|std::array::from_fn(|d|0.5*(self.g[a][m][d]+self.g[b][m][d])));
                // Nonorthogonal coarse/fine center offset: correct normal derivative,
                // retaining tangential gradients instead of treating the face as 1D.
                for m in 0..4{
                    let transverse=(0..3).filter(|&d|d!=k).map(|d|g[m][d]*delta[d]).sum::<f64>();
                    g[m][k]=(vb[m]-va[m]-transverse)/delta[k];
                }
                let v=std::array::from_fn(|m|0.5*(pa.v[m]+pb.v[m]));
                let vf=viscous_flux(v,[g[0],g[1],g[2]],g[3],k,self.gas);
                for m in 0..5{f[m]+=vf[m];}
            }
            for m in 0..5{
                let integrated=area*dt*f[m];
                self.pending[a][m]-=integrated;self.pending[b][m]+=integrated;
            }
        }
        self.face_updates+=faces.len() as u64;
    }
    fn commit(&mut self,fine:bool)->Result<()>{
        let ids=if fine{&self.fine}else{&self.coarse};
        for &i in ids{
            let inv=1./self.cells[i].volume;
            let next=std::array::from_fn(|k|self.q[i][k]+self.pending[i][k]*inv);
            let p=Primitive::decode(next)?;
            self.q[i]=next;self.p[i]=p;self.pending[i]=[0.;5];
        }
        self.cell_updates+=ids.len() as u64;Ok(())
    }
    // Synchronous SSPRK2 reference on the identical mixed mesh.
    // Each Euler stage uses a single shared flux per face; averaging conservative
    // states preserves all five integrated quantities.
    fn rk2_step(&mut self,dt:f64)->Result<()>{
        let old=self.q.clone();
        for _ in 0..2{
            if !dt.is_finite()||dt<=0.||dt>self.limit(&self.coarse).min(self.limit(&self.fine))*(1.+1e-12){
                return Err("RK2 CFL exceeded".into())
            }
            self.gradients(false);self.gradients(true);
            self.integrate(false,dt);self.integrate(true,dt);
            self.commit(false)?;self.commit(true)?;
        }
        for (i,q) in old.into_iter().enumerate(){
            self.q[i]=std::array::from_fn(|k|0.5*(q[k]+self.q[i][k]));
            self.p[i]=Primitive::decode(self.q[i])?;
        }
        Ok(())
    }
    // First-order local time stepping; on positivity/CFL failure discard run.
    // Flux register stores all fine->coarse transfers until the coarse sync.
    fn macro_step(&mut self,dt:f64,local:bool)->Result<()>{
        if !dt.is_finite()||dt<=0.||dt>self.stable_macro_dt()*(1.+1e-12){return Err("macro CFL exceeded".into())}
        let micro=dt/self.ratio as f64;
        if local{self.gradients(false);self.integrate(false,dt);}
        for _ in 0..self.ratio{
            if micro>self.limit(&self.fine)*(1.+1e-12){return Err("fine CFL exceeded".into())}
            if !local{
                if micro>self.limit(&self.coarse)*(1.+1e-12){return Err("coarse CFL exceeded".into())}
                self.gradients(false);self.integrate(false,micro);
            }
            self.gradients(true);self.integrate(true,micro);
            self.commit(true)?;
            if !local{self.commit(false)?;}
        }
        if local{self.commit(false)?;}
        Ok(())
    }
}
fn acoustic_initial(pos:V3,extent:V3)->State{
    let wave=[TAU/extent[0],TAU/extent[1],TAU/extent[2]];
    let norm=dot(wave,wave).sqrt();let dir=wave.map(|x|x/norm);
    let c=(1.4_f64*101325./1.2).sqrt();let perturb=50.*dot(wave,pos).cos();
    state(1.2+perturb/(c*c),dir.map(|x|x*perturb/(1.2*c)),101325.+perturb)
}
fn conservation(a:State,b:State)->f64{
    // Normalize by component magnitude, with a nonzero physical scale for
    // near-zero net momentum; volume/mass scale is a unit-speed momentum scale.
    (0..5).map(|i|(a[i]-b[i]).abs()/a[i].abs().max(if i==0||i==4{1e-30}else{a[0]})).fold(0.,f64::max)
}
// Weighted least squares separates cosine and sine even on mixed cell volumes.
fn wave_fit(g:&Domain,w:V3)->(f64,f64){
    let (mut cc,mut ss,mut cs,mut cp,mut sp)=(0.,0.,0.,0.,0.);
    for (cell,p) in g.cells.iter().zip(&g.p){
        let (si,co)=dot(w,cell.center).sin_cos();let v=cell.volume;let q=p.p-101325.;
        cc+=v*co*co;ss+=v*si*si;cs+=v*co*si;cp+=v*co*q;sp+=v*si*q;
    }
    let det=cc*ss-cs*cs;
    ((ss*cp-cs*sp)/det,(cc*sp-cs*cp)/det)
}
fn spectral_bench()->Result<()>{
    let shape=[24,12,12];let h=0.0004;let extent=shape.map(|n|n as f64*h);
    let c=(1.4_f64*101325./1.2).sqrt();
    for harmonic in [1,2,3]{
        let w=extent.map(|x|TAU*harmonic as f64/x);
        let norm=dot(w,w).sqrt();let dir=w.map(|x|x/norm);
        let init=|pos:V3|{let p=10.*dot(w,pos).cos();state(1.2+p/(c*c),dir.map(|x|x*p/(1.2*c)),101325.+p)};
        let d=Domain::new(shape,h,2,11..12,Gas{mu:0.,pr:0.71},init)?;
        let dt=d.stable_macro_dt()*0.15/2.;
        let steps=64;let horizon=steps as f64*dt;
        let (a0,b0)=wave_fit(&d,w);
        for (name,recon,characteristic) in [("first",false,false),("linear",true,false),("roe",true,true)]{
            let mut g=d.clone();g.reconstruct=recon;g.characteristic=characteristic;let start=Instant::now();
            for _ in 0..steps{g.rk2_step(dt)?;}
            let (a,b)=wave_fit(&g,w);
            let phase=b.atan2(a)-b0.atan2(a0)-c*norm*horizon;
            let phase=phase.sin().atan2(phase.cos());
            let cons=conservation(d.totals(),g.totals());
            if cons>1e-10{return Err("spectral conservation failed".into())}
            println!("FSI_AMR_SPECTRAL harmonic={harmonic} scheme={name} frequency_hz={:.9e} time={horizon:.9e} amplitude_ratio={:.9e} phase_error_rad={phase:.9e} conservation={cons:.9e} seconds={:.9}",c*norm/TAU,a.hypot(b)/a0.hypot(b0),start.elapsed().as_secs_f64());
        }
    }
    Ok(())
}
pub fn run(args:&[String])->Result<()>{
    if args.len()!=2{return Err("usage: trumpetforge-solver fsi-amr-bench".into())}
    for ratio in [2,4]{
        let shape=[48,6,6];let h=0.0004;let extent=shape.map(|n|n as f64*h);
        let d=Domain::new(shape,h,ratio,23..24,Gas::default(),|p|acoustic_initial(p,extent))?;
        let mut times=[Vec::new(),Vec::new()];
        let dt=d.stable_macro_dt()*0.65;let initial=d.totals();
        let mut last=[d.clone(),d.clone()];
        for rep in 0..3{for order in 0..2{
            let j=(rep+order)%2;let mut g=d.clone();let start=Instant::now();
            for _ in 0..32{g.macro_step(dt,j==1)?;}
            times[j].push(start.elapsed().as_secs_f64());
            let error=conservation(initial,g.totals());
            if error>1e-10{return Err(format!("AMR conservation error {error}").into())}
            last[j]=g;
        }}
        for t in &mut times{t.sort_by(f64::total_cmp);}
        let a=&last[0];let b=&last[1];
        let mut e=0.;let mut n=0.;let mut initial_norm=0.;let mut global_norm=0.;
        for i in 0..a.cells.len(){
            let volume=a.cells[i].volume;let p=a.p[i].p-101325.;let q=b.p[i].p-101325.;
            e+=volume*(p-q).powi(2);n+=volume*p*p;global_norm+=volume*p*p;
            initial_norm+=volume*(d.p[i].p-101325.).powi(2);
        }
        let relative=(e/n.max(1e-30)).sqrt();
        println!("FSI_AMR ratio={ratio} coarse={} fine={} slow_faces={} fast_faces={} dt={dt:.9e} time={:.9e} global_s={:.9} local_s={:.9} speedup={:.6} global_face_updates={} local_face_updates={} global_cell_updates={} local_cell_updates={} global_conservation={:.9e} local_conservation={:.9e} pressure_relative_l2={relative:.9e} global_pressure_retention={:.9e}",
            d.coarse.len(),d.fine.len(),d.slow.len(),d.fast.len(),32.*dt,times[0][1],times[1][1],times[0][1]/times[1][1],
            a.face_updates,b.face_updates,a.cell_updates,b.cell_updates,conservation(initial,a.totals()),conservation(initial,b.totals()),(global_norm/initial_norm).sqrt());
        let mut high=d.clone();high.reconstruct=true;
        let start=Instant::now();
        // Smaller time step for smooth-wave spatial reconstruction; forward Euler
        // is not a stable general-purpose second-order time integrator.
        for _ in 0..128{high.macro_step(dt/4.,true)?;}
        let c=(1.4_f64*101325./1.2).sqrt();
        let wave=extent.map(|x|TAU/x);let omega=c*dot(wave,wave).sqrt();
        let error=|g:&Domain| {
            let mut e=0.;let mut n=0.;
            for (cell,p) in g.cells.iter().zip(&g.p){
                let exact=50.*(dot(wave,cell.center)-omega*32.*dt).cos();
                e+=cell.volume*(p.p-101325.-exact).powi(2);n+=cell.volume*exact*exact;
            }(e/n).sqrt()
        };
        let retention=(high.cells.iter().zip(&high.p).map(|(cell,p)|cell.volume*(p.p-101325.).powi(2)).sum::<f64>()/initial_norm).sqrt();
        println!("FSI_AMR_RECON ratio={ratio} seconds={:.9} baseline_analytic_l2={:.9e} reconstructed_analytic_l2={:.9e} retention={retention:.9e} conservation={:.9e}",start.elapsed().as_secs_f64(),error(b),error(&high),conservation(initial,high.totals()));
        if conservation(initial,high.totals())>1e-10{return Err("reconstructed flux conservation failed".into())}
        // Matched mesh, physical horizon and microstep for the spatial/time
        // discretization comparison; no local stepping in these controls.
        for (name,recon,rk2) in [("first_euler",false,false),("linear_euler",true,false),("linear_rk2",true,true)]{
            let mut g=d.clone();g.reconstruct=recon;
            let start=Instant::now();
            for _ in 0..128{
                if rk2{for _ in 0..ratio{g.rk2_step(dt/(4.*ratio as f64))?;}}
                else{g.macro_step(dt/4.,false)?;}
            }
            let retain=(g.cells.iter().zip(&g.p).map(|(cell,p)|cell.volume*(p.p-101325.).powi(2)).sum::<f64>()/initial_norm).sqrt();
            let cons=conservation(initial,g.totals());
            println!("FSI_AMR_MATCHED ratio={ratio} scheme={name} seconds={:.9} analytic_l2={:.9e} retention={retain:.9e} conservation={cons:.9e} face_updates={}",start.elapsed().as_secs_f64(),error(&g),g.face_updates);
            if cons>1e-10{return Err("matched scheme conservation failed".into())}
        }
        // Report the time-coupling difference rather than claim acoustic convergence.
        // Neither first-order solution is an exact or low-dissipation reference.
    }
    spectral_bench()?;
    Ok(())
}
#[cfg(test)]
mod tests{
    use super::*;
    #[test]fn fused_gradients_match_independent_stencils(){
        let shape=[9,4,3];let h=0.0004;let extent=shape.map(|n|n as f64*h);
        for mu in [0.,1.8e-5]{for reconstruct in [false,true]{
            let mut d=Domain::new(shape,h,2,4..5,Gas{mu,pr:0.71},|p|acoustic_initial(p,extent)).unwrap();
            d.reconstruct=reconstruct;d.gradients(false);d.gradients(true);
            for (i,cell) in d.cells.iter().enumerate(){
                let value=|p:Primitive|[p.rho,p.v[0],p.v[1],p.v[2],p.p,p.temp];
                let center=value(d.p[i]);
                let expected:[[f64;3];6]=std::array::from_fn(|m|std::array::from_fn(|k|
                    cell.gradient.iter().map(|&(j,w)|w[k]*(value(d.p[j])[m]-center[m])).sum()));
                if reconstruct{for m in 0..5{for k in 0..3{assert_eq!(d.slopes[i][m][k],expected[m][k]);}}}
                if mu>0.{for (m,n) in [1,2,3,5].into_iter().enumerate(){for k in 0..3{assert_eq!(d.g[i][m][k],expected[n][k]);}}}
            }
        }}
    }
    #[test]fn spectral_fit_recovers_initial_amplitude(){
        let shape=[9,4,3];let h=0.0004;let extent=shape.map(|n|n as f64*h);
        let d=Domain::new(shape,h,2,4..5,Gas::default(),|p|acoustic_initial(p,extent)).unwrap();
        let (a,b)=wave_fit(&d,extent.map(|x|TAU/x));
        assert!((a-50.).abs()<1e-9&&b.abs()<1e-9);
    }
    #[test]fn uniform_mixed_grid_and_flux_conservation(){
        let q=state(1.2,[5.,-2.,3.],101325.);
        for ratio in [2,4]{
            let mut d=Domain::new([5,4,3],0.0004,ratio,2..3,Gas::default(),|_|q).unwrap();
            let old=d.totals();let dt=d.stable_macro_dt()*0.65;
            for _ in 0..8{d.macro_step(dt,true).unwrap();}
            assert!(conservation(old,d.totals())<1e-11);
            for u in &d.q{for k in 0..5{assert!((u[k]-q[k]).abs()<1e-10*(1.+q[k].abs()));}}
            assert_eq!(d.cell_updates,8*(d.coarse.len()+ratio*d.fine.len()) as u64);
            assert_eq!(d.face_updates,8*(d.slow.len()+ratio*d.fast.len()) as u64);
        }
    }
    #[test]fn synchronous_rk2_conserves_oblique_wave(){
        let shape=[9,4,3];let h=0.0004;let extent=shape.map(|n|n as f64*h);
        let mut d=Domain::new(shape,h,2,4..5,Gas::default(),|p|acoustic_initial(p,extent)).unwrap();
        d.reconstruct=true;let old=d.totals();let dt=d.stable_macro_dt()*0.1;
        for _ in 0..16{d.rk2_step(dt).unwrap();}
        assert!(conservation(old,d.totals())<1e-10);
        assert!(d.p.iter().any(|p|p.v[1].abs()>1e-5&&p.v[2].abs()>1e-5));
    }
    #[test]fn reconstructed_uniform_flow_conserves(){
        let q=state(1.2,[5.,-2.,3.],101325.);
        let mut d=Domain::new([5,4,3],0.0004,2,2..3,Gas::default(),|_|q).unwrap();
        d.reconstruct=true;let old=d.totals();let dt=d.stable_macro_dt()*0.15;
        for _ in 0..8{d.macro_step(dt,true).unwrap();}
        assert!(conservation(old,d.totals())<1e-11);
        for u in &d.q{for k in 0..5{assert!((u[k]-q[k]).abs()<1e-10*(1.+q[k].abs()));}}
    }
    #[test]fn full_3d_wave_subcycling_conserves(){
        let shape=[9,4,3];let h=0.0004;let extent=shape.map(|n|n as f64*h);
        let mut d=Domain::new(shape,h,2,4..5,Gas::default(),|p|acoustic_initial(p,extent)).unwrap();
        let mut global=d.clone();let old=d.totals();let dt=d.stable_macro_dt()*0.65;
        assert!(d.macro_step(dt*10.,true).is_err());
        for _ in 0..16{d.macro_step(dt,true).unwrap();global.macro_step(dt,false).unwrap();}
        assert!(conservation(old,d.totals())<1e-10);
        assert!(conservation(old,global.totals())<1e-10);
        assert!(d.face_updates<global.face_updates);
        assert!(d.cell_updates<global.cell_updates);
        assert!(d.p.iter().any(|p|p.v[1].abs()>1e-5&&p.v[2].abs()>1e-5));
    }
}
