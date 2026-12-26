//! Four independent f64 cells/edges per AVX2 vector; exact scalar summation order.
//! No FMA, no modification of the 12-pole loss model. Reduced precision only for the stored
//! loss state and only with TRUMPETFORGE_ACOUSTIC_LOSS_F32 (not bit-identical to the reference).
use super::{Edge,Relax,Result,POLES,NL};
#[cfg(target_arch="x86_64")]
use std::arch::x86_64::*;

/// Storage of one relaxation state vector (four lanes). f64 is the reference; f32 is the
/// optional TRUMPETFORGE_ACOUSTIC_LOSS_F32 storage: arithmetic stays f64, only the stored
/// state is rounded to f32 after each update (halves the dominant memory traffic).
trait Lane:Copy{
    const ZERO:Self;
    #[cfg(target_arch="x86_64")]
    unsafe fn load(&self)->__m256d;
    #[cfg(target_arch="x86_64")]
    unsafe fn store(&mut self,v:__m256d);
}
impl Lane for [f64;4]{
    const ZERO:Self=[0.;4];
    #[cfg(target_arch="x86_64")]
    #[inline(always)]
    unsafe fn load(&self)->__m256d{unsafe{_mm256_loadu_pd(self.as_ptr())}}
    #[cfg(target_arch="x86_64")]
    #[inline(always)]
    unsafe fn store(&mut self,v:__m256d){unsafe{_mm256_storeu_pd(self.as_mut_ptr(),v)}}
}
impl Lane for [f32;4]{
    const ZERO:Self=[0.;4];
    #[cfg(target_arch="x86_64")]
    #[inline(always)]
    unsafe fn load(&self)->__m256d{unsafe{_mm256_cvtps_pd(_mm_loadu_ps(self.as_ptr()))}}
    #[cfg(target_arch="x86_64")]
    #[inline(always)]
    unsafe fn store(&mut self,v:__m256d){unsafe{_mm_storeu_ps(self.as_mut_ptr(),_mm256_cvtpd_ps(v))}}
}
/// Per-lane loss state. coef_k = dk*c_k is recomputed (same single rounding as Relax::new)
/// rather than stored: the kernel is memory bound and this removes 12 of 25 loads per lane.
struct Loss4<Z:Lane>{
    dk:[f64;4],den:[f64;4],z:[Z;POLES],
}
enum Loss{D(Box<Loss4<[f64;4]>>),S(Box<Loss4<[f32;4]>>)}
impl Loss{
    fn new(r:[Option<&Relax>;4],f32z:bool)->Option<Self>{
        if !r.iter().any(|v|v.is_some_and(|x|x.active)){return None}
        let dk=std::array::from_fn(|j|r[j].filter(|x|x.active).map_or(0.,|x|x.dk));
        let den=std::array::from_fn(|j|r[j].filter(|x|x.active).map_or(1.,|x|x.den));
        Some(if f32z{Loss::S(Box::new(Loss4{dk,den,z:[Lane::ZERO;POLES]}))}else{Loss::D(Box::new(Loss4{dk,den,z:[Lane::ZERO;POLES]}))})
    }
    #[cfg(target_arch="x86_64")]
    #[target_feature(enable="avx2")]
    #[inline]
    unsafe fn apply(&mut self,x:__m256d,pc:&PoleConst)->__m256d{
        unsafe{match self{Loss::D(l)=>l.apply(x,pc),Loss::S(l)=>l.apply(x,pc)}}
    }
}
impl<Z:Lane> Loss4<Z>{
    #[cfg(target_arch="x86_64")]
    #[target_feature(enable="avx2")]
    #[inline]
    unsafe fn apply(&mut self,x:__m256d,pc:&PoleConst)->__m256d{
        let (r,c)=(&pc.r,&pc.c);
        unsafe{
            let mut sum=_mm256_setzero_pd();let dk=_mm256_loadu_pd(self.dk.as_ptr());
            for k in 0..POLES{
                let coef=_mm256_mul_pd(dk,_mm256_set1_pd(c[k]));
                sum=_mm256_add_pd(sum,_mm256_mul_pd(coef,self.z[k].load()));
            }
            let y=_mm256_mul_pd(_mm256_add_pd(x,sum),_mm256_loadu_pd(self.den.as_ptr()));
            for k in 0..POLES{
                let old=self.z[k].load();
                self.z[k].store(_mm256_add_pd(old,_mm256_mul_pd(_mm256_set1_pd(r[k]),_mm256_sub_pd(y,old))));
            }
            y
        }
    }
}
#[derive(Clone,Copy)]
struct PoleConst{r:[f64;POLES],c:[f64;POLES]}
/// Factors that are exactly 1.0 almost everywhere (sponge damping, matched boundary) are
/// stored out of line and only for batches where some lane differs; x*1.0 is exact, so
/// skipping the multiplication for the other batches is bit-identical and saves traffic.
fn rare(v:[f64;4])->Option<Box<[f64;4]>>{if v.iter().all(|&x|x==1.){None}else{Some(Box::new(v))}}
struct Edge4{
    a:[u32;4],b:[u32;4],gain:[f64;4],damp:Option<Box<[f64;4]>>,
    loss:Option<Loss>,len:u8,bell:u8,
}
struct Cell4{gain:[f64;4],damp:Option<Box<[f64;4]>>,terminal:Option<Box<[f64;4]>>,len:usize,loss:Option<Loss>}
#[cfg(target_arch="x86_64")]
#[target_feature(enable="avx2")]
#[inline]
unsafe fn scale(x:__m256d,f:&Option<Box<[f64;4]>>)->__m256d{
    unsafe{match f{Some(v)=>_mm256_mul_pd(x,_mm256_loadu_pd(v.as_ptr())),None=>x}}
}
pub(super) struct Kernel{
    edges:Vec<Edge4>,u:Vec<[f64;4]>,cells:Vec<Cell4>,pc:PoleConst,
}
pub(super) fn available()->bool{
    #[cfg(target_arch="x86_64")]{std::is_x86_feature_detected!("avx2")}
    #[cfg(not(target_arch="x86_64"))]{false}
}
impl Kernel{
    pub(super) fn new(edges:&[Edge],prelx:&[Relax],gain:&[f64],damp:&[f64],terminal:&[f64],f32z:bool)->Self{
        let e=edges.chunks(4).map(|c|Edge4{
            a:std::array::from_fn(|j|c.get(j).map_or(0,|v|u32::try_from(v.a).expect("cell index fits u32"))),
            b:std::array::from_fn(|j|c.get(j).map_or(0,|v|u32::try_from(v.b).expect("cell index fits u32"))),
            gain:std::array::from_fn(|j|c.get(j).map_or(0.,|v|v.gain)),
            damp:rare(std::array::from_fn(|j|c.get(j).map_or(1.,|v|v.damp))),
            bell:c.iter().enumerate().map(|(j,v)|(v.bell as u8)<<j).sum(),
            len:c.len() as u8,loss:Loss::new(std::array::from_fn(|j|c.get(j).map(|v|&v.relax)),f32z)
        }).collect::<Vec<_>>();
        let c=prelx.chunks(4).enumerate().map(|(i,c)|{
            let start=i*4;
            Cell4{gain:std::array::from_fn(|j|gain.get(start+j).copied().unwrap_or(0.)),
                damp:rare(std::array::from_fn(|j|damp.get(start+j).copied().unwrap_or(1.))),
                terminal:rare(std::array::from_fn(|j|terminal.get(start+j).copied().unwrap_or(1.))),
                len:c.len(),loss:Loss::new(std::array::from_fn(|j|c.get(j)),f32z)}
        }).collect::<Vec<_>>();
        let active=e.iter().filter(|x|x.loss.is_some()).count()+c.iter().filter(|x|x.loss.is_some()).count();
        eprintln!("acoustic_avx2 edge_batches={} cell_batches={} active_loss_batches={active} loss_state={}",e.len(),c.len(),if f32z{"f32"}else{"f64"});
        Self{u:vec![[0.;4];e.len()],edges:e,cells:c,pc:PoleConst{r:prelx[0].r,c:prelx[0].c}}
    }
    pub(super) fn finite(&self)->bool{self.edges.iter().zip(&self.u).all(|(e,u)|u[..e.len as usize].iter().all(|x|x.is_finite()))}
    pub(super) fn step(&mut self,p:&mut[f64],q:&mut[f64],div:&mut[f64],nonlinear:bool)->Result<f64>{
        #[cfg(target_arch="x86_64")]{
            // Caller constructs this kernel only after runtime AVX2 detection.
            unsafe{return self.step_avx2(p,q,div,nonlinear)}
        }
        #[cfg(not(target_arch="x86_64"))]{let _=(p,q,div,nonlinear);Err("AVX2 unavailable".into())}
    }
    #[cfg(target_arch="x86_64")]
    #[target_feature(enable="avx2")]
    unsafe fn step_avx2(&mut self,p:&mut[f64],q:&mut[f64],div:&mut[f64],nonlinear:bool)->Result<f64>{
        unsafe{
            div.fill(0.);let mut bell=0.;
            for (e,eu) in self.edges.iter_mut().zip(self.u.iter_mut()){
                let pa=std::array::from_fn::<_,4,_>(|i|p[e.a[i] as usize]);
                let pb=std::array::from_fn::<_,4,_>(|i|p[e.b[i] as usize]);
                let x=scale(_mm256_add_pd(_mm256_loadu_pd(eu.as_ptr()),
                    _mm256_mul_pd(_mm256_loadu_pd(e.gain.as_ptr()),_mm256_sub_pd(_mm256_loadu_pd(pa.as_ptr()),_mm256_loadu_pd(pb.as_ptr())))),
                    &e.damp);
                let y=if let Some(l)=&mut e.loss{l.apply(x,&self.pc)}else{x};
                _mm256_storeu_pd(eu.as_mut_ptr(),y);
                // Keep the original edge order for each cell's divergence and bell sum.
                for i in 0..e.len as usize{let u=eu[i];div[e.a[i] as usize]-=u;div[e.b[i] as usize]+=u;if e.bell>>i&1==1{bell+=u}}
            }
            for (i,c) in self.cells.iter_mut().enumerate(){
                let start=i*4;
                let old=std::array::from_fn::<_,4,_>(|j|q.get(start+j).copied().unwrap_or(0.));
                let d=std::array::from_fn::<_,4,_>(|j|div.get(start+j).copied().unwrap_or(0.));
                let x=scale(_mm256_add_pd(_mm256_loadu_pd(old.as_ptr()),
                    _mm256_mul_pd(_mm256_loadu_pd(c.gain.as_ptr()),_mm256_loadu_pd(d.as_ptr()))),&c.damp);
                let y=if let Some(l)=&mut c.loss{l.apply(x,&self.pc)}else{x};
                let y=scale(y,&c.terminal);
                let pressure=if nonlinear{
                    let rad=_mm256_sub_pd(_mm256_set1_pd(1.),_mm256_mul_pd(_mm256_set1_pd(4.*NL),y));
                    let good=_mm256_cmp_pd::<{_CMP_GE_OQ}>(rad,_mm256_set1_pd(4./9.));
                    let finite=_mm256_cmp_pd::<{_CMP_LE_OQ}>(rad,_mm256_set1_pd(f64::MAX));
                    if _mm256_movemask_pd(_mm256_and_pd(good,finite))!=15{return Err("weak nonlinear CFL/amplitude guard exceeded".into())}
                    _mm256_div_pd(_mm256_mul_pd(_mm256_set1_pd(2.),y),_mm256_add_pd(_mm256_set1_pd(1.),_mm256_sqrt_pd(rad)))
                }else{y};
                let mut a=[0.;4];let mut b=[0.;4];
                _mm256_storeu_pd(a.as_mut_ptr(),y);_mm256_storeu_pd(b.as_mut_ptr(),pressure);
                q[start..start+c.len].copy_from_slice(&a[..c.len]);p[start..start+c.len].copy_from_slice(&b[..c.len]);
            }
            Ok(bell)
        }
    }
}

use std::sync::{Arc,atomic::{AtomicU64,AtomicUsize,AtomicBool,Ordering}};
use std::thread::JoinHandle;
/// Sense-reversing spin barrier. Workers are woken thousands of times per second, so
/// futex-based std::sync::Barrier dominated short steps. Spins, then yields if oversubscribed.
struct SpinBarrier{count:AtomicUsize,generation:AtomicUsize,n:usize}
impl SpinBarrier{
    fn new(n:usize)->Self{Self{count:AtomicUsize::new(0),generation:AtomicUsize::new(0),n}}
    fn wait(&self){
        let g=self.generation.load(Ordering::Acquire);
        if self.count.fetch_add(1,Ordering::AcqRel)+1==self.n{
            self.count.store(0,Ordering::Relaxed);self.generation.store(g.wrapping_add(1),Ordering::Release);return
        }
        let mut spins=0u32;
        while self.generation.load(Ordering::Acquire)==g{
            if spins<20_000{std::hint::spin_loop();spins+=1}else{std::thread::yield_now()}
        }
    }
}
struct Shared{
    p:Vec<AtomicU64>,q:Vec<AtomicU64>,u:Vec<AtomicU64>,
    start:SpinBarrier,edges_done:SpinBarrier,done:SpinBarrier,
    stop:AtomicBool,nonlinear:AtomicBool,failed:AtomicBool,
}
fn read(a:&AtomicU64)->f64{f64::from_bits(a.load(Ordering::Relaxed))}
fn write(a:&AtomicU64,v:f64){a.store(v.to_bits(),Ordering::Relaxed)}
fn atomic_vec(n:usize)->Vec<AtomicU64>{(0..n).map(|_|AtomicU64::new(0)).collect()}
/// One contiguous share of edge and cell batches. Incidence is flat (CSR); each entry is
/// edge*2+1 for "+u" (cell is b) and edge*2 for "-u" (cell is a), in original edge order,
/// so every cell's divergence is summed exactly as in the serial kernel.
struct Part{edges:Vec<Edge4>,cells:Vec<Cell4>,inc_ptr:Vec<u32>,inc:Vec<u32>,es:usize,cs:usize}
pub(super) struct Pool{
    shared:Arc<Shared>,jobs:Vec<JoinHandle<()>>,bell:Vec<usize>,main:Part,pc:PoleConst,sync:Vec<usize>,
}
/// Split weighted items into `parts` contiguous ranges of about equal total weight.
fn split(weights:&[f64],parts:usize)->Vec<usize>{
    let total:f64=weights.iter().sum();let mut cuts=vec![0];let mut acc=0.;
    for (i,w) in weights.iter().enumerate(){
        acc+=w;
        if cuts.len()<parts&&acc>=total*cuts.len() as f64/parts as f64{cuts.push(i+1)}
    }
    while cuts.len()<parts{cuts.push(weights.len())}
    cuts.push(weights.len());cuts
}
impl Pool{
    /// `sync` lists the cells the caller reads or changes between steps (source, microphone).
    /// Only those are copied in and out each step; call `read_all` for the full state.
    pub(super) fn new(k:Kernel,workers:usize,n:usize,sync:Vec<usize>)->Self{
        // Spin barriers need one core per thread; more threads than cores only wait.
        let cores=std::thread::available_parallelism().map_or(1,|c|c.get());
        let workers=workers.min(cores).min(k.edges.len()).min(k.cells.len()).max(1);
        let ne=k.edges.len()*4;
        let mut deg=vec![0usize;n];let mut bell=Vec::new();
        for e in &k.edges{for j in 0..e.len as usize{deg[e.a[j] as usize]+=1;deg[e.b[j] as usize]+=1;}}
        assert!(k.edges.iter().all(|e|e.a.iter().chain(&e.b).all(|&x|(x as usize)<n)),"edge index out of range");
        let mut ptr=vec![0usize;n+1];for i in 0..n{ptr[i+1]=ptr[i]+deg[i]}
        assert!(ne*2<=u32::MAX as usize&&ptr[n]<=u32::MAX as usize,"mesh too large for u32 incidence");
        let mut fill=ptr.clone();let mut inc=vec![0u32;ptr[n]];
        for (batch,e) in k.edges.iter().enumerate(){for j in 0..e.len as usize{
            let i=batch*4+j;let (a,b)=(e.a[j] as usize,e.b[j] as usize);
            inc[fill[a]]=(i*2) as u32;fill[a]+=1;inc[fill[b]]=(i*2+1) as u32;fill[b]+=1;
            if e.bell>>j&1==1{bell.push(i);}
        }}
        // Loss batches cost several times a plain batch (12 poles in and out of memory).
        let ew:Vec<f64>=k.edges.iter().map(|e|1.+if e.loss.is_some(){3.}else{0.}).collect();
        let cw:Vec<f64>=k.cells.iter().enumerate().map(|(b,c)|{
            let s=b*4;let t=(s+4).min(n);(ptr[t]-ptr[s]) as f64/8.+1.+if c.loss.is_some(){3.}else{0.}
        }).collect();
        let ecut=split(&ew,workers);let ccut=split(&cw,workers);
        let mut edge_iter=k.edges.into_iter();let mut cell_iter=k.cells.into_iter();
        let mut parts=Vec::new();
        for w in 0..workers{
            let edges=edge_iter.by_ref().take(ecut[w+1]-ecut[w]).collect::<Vec<_>>();
            let cells=cell_iter.by_ref().take(ccut[w+1]-ccut[w]).collect::<Vec<_>>();
            let cs=(ccut[w]*4).min(n);let ce=(ccut[w+1]*4).min(n);
            let inc_ptr=ptr[cs..=ce].iter().map(|&x|(x-ptr[cs]) as u32).collect::<Vec<_>>();
            parts.push(Part{edges,cells,inc_ptr,inc:inc[ptr[cs]..ptr[ce]].to_vec(),es:ecut[w]*4,cs});
        }
        let shared=Arc::new(Shared{p:atomic_vec(n),q:atomic_vec(n),u:atomic_vec(ne),
            start:SpinBarrier::new(workers),edges_done:SpinBarrier::new(workers),done:SpinBarrier::new(workers),
            stop:AtomicBool::new(false),nonlinear:AtomicBool::new(false),failed:AtomicBool::new(false)});
        let pc=k.pc;let mut parts=parts.into_iter();let main=parts.next().expect("at least one part");
        // The calling thread works on part 0, so `workers` threads run in total.
        let jobs=parts.map(|part|{
            let sh=shared.clone();
            std::thread::spawn(move||{
                #[cfg(target_arch="x86_64")]
                unsafe{worker_loop(sh,part,pc)}
                #[cfg(not(target_arch="x86_64"))]
                {let _=(sh,part,pc);}
            })
        }).collect();
        eprintln!("acoustic_parallel_threads={workers}");
        Self{shared,jobs,bell,main,pc,sync}
    }
    pub(super) fn step(&mut self,p:&mut[f64],q:&mut[f64],nonlinear:bool)->Result<f64>{
        let sh=&*self.shared;
        for &i in &self.sync{write(&sh.p[i],p[i]);write(&sh.q[i],q[i]);}
        sh.nonlinear.store(nonlinear,Ordering::Relaxed);
        sh.start.wait();
        #[cfg(target_arch="x86_64")]
        unsafe{edge_phase(sh,&mut self.main,&self.pc);}
        sh.edges_done.wait();
        #[cfg(target_arch="x86_64")]
        unsafe{cell_phase(sh,&mut self.main,&self.pc,nonlinear);}
        sh.done.wait();
        if sh.failed.load(Ordering::Relaxed){return Err("parallel nonlinear amplitude guard exceeded".into())}
        for &i in &self.sync{p[i]=read(&sh.p[i]);q[i]=read(&sh.q[i]);}
        Ok(self.bell.iter().map(|&i|read(&sh.u[i])).sum())
    }
    /// Copy the complete pressure and q state out of the pool.
    pub(super) fn read_all(&self,p:&mut[f64],q:&mut[f64]){
        for (v,a) in p.iter_mut().zip(&self.shared.p){*v=read(a)}
        for (v,a) in q.iter_mut().zip(&self.shared.q){*v=read(a)}
    }
    pub(super) fn finite(&mut self)->bool{
        self.shared.u.iter().all(|x|read(x).is_finite())&&!self.shared.failed.load(Ordering::Relaxed)
    }
}
impl Drop for Pool{
    fn drop(&mut self){
        self.shared.stop.store(true,Ordering::Relaxed);self.shared.start.wait();
        for job in self.jobs.drain(..){let _=job.join();}
    }
}
#[cfg(target_arch="x86_64")]
#[target_feature(enable="avx2")]
unsafe fn edge_phase(sh:&Shared,part:&mut Part,pc:&PoleConst){
    unsafe{
        let es=part.es;
        for (i,e) in part.edges.iter_mut().enumerate(){
            // Indices were checked against n when the pool was built; padding lanes use cell 0.
            let pa=std::array::from_fn::<_,4,_>(|j|read(sh.p.get_unchecked(e.a[j] as usize)));
            let pb=std::array::from_fn::<_,4,_>(|j|read(sh.p.get_unchecked(e.b[j] as usize)));
            // The previous flow lives only in the shared array (padding lanes stay 0).
            let base=es+i*4;
            let old=std::array::from_fn::<_,4,_>(|j|if j<e.len as usize{read(sh.u.get_unchecked(base+j))}else{0.});
            let x=scale(_mm256_add_pd(_mm256_loadu_pd(old.as_ptr()),
                _mm256_mul_pd(_mm256_loadu_pd(e.gain.as_ptr()),_mm256_sub_pd(_mm256_loadu_pd(pa.as_ptr()),_mm256_loadu_pd(pb.as_ptr())))),
                &e.damp);
            let y=if let Some(l)=&mut e.loss{l.apply(x,pc)}else{x};
            let mut out=[0.;4];_mm256_storeu_pd(out.as_mut_ptr(),y);
            for j in 0..e.len as usize{write(sh.u.get_unchecked(base+j),out[j])}
        }
    }
}
#[cfg(target_arch="x86_64")]
#[target_feature(enable="avx2")]
unsafe fn cell_phase(sh:&Shared,part:&mut Part,pc:&PoleConst,nonlinear:bool){
    unsafe{
        let cs=part.cs;let n=part.inc_ptr.len()-1;
        for (i,c) in part.cells.iter_mut().enumerate(){
            let start=i*4;
            let old=std::array::from_fn::<_,4,_>(|j|if j<c.len{read(&sh.q[cs+start+j])}else{0.});
            let d=std::array::from_fn::<_,4,_>(|j|{
                let mut sum=0.;
                if start+j<n{for &k in &part.inc[part.inc_ptr[start+j] as usize..part.inc_ptr[start+j+1] as usize]{
                    let k=k as usize;
                    let u=read(sh.u.get_unchecked(k>>1));if k&1==1{sum+=u}else{sum-=u}
                }}
                sum
            });
            let x=scale(_mm256_add_pd(_mm256_loadu_pd(old.as_ptr()),
                _mm256_mul_pd(_mm256_loadu_pd(c.gain.as_ptr()),_mm256_loadu_pd(d.as_ptr()))),&c.damp);
            let y=if let Some(l)=&mut c.loss{l.apply(x,pc)}else{x};
            let y=scale(y,&c.terminal);
            let pressure=if nonlinear{
                let rad=_mm256_sub_pd(_mm256_set1_pd(1.),_mm256_mul_pd(_mm256_set1_pd(4.*NL),y));
                let good=_mm256_cmp_pd::<{_CMP_GE_OQ}>(rad,_mm256_set1_pd(4./9.));
                let finite=_mm256_cmp_pd::<{_CMP_LE_OQ}>(rad,_mm256_set1_pd(f64::MAX));
                if _mm256_movemask_pd(_mm256_and_pd(good,finite))!=15{sh.failed.store(true,Ordering::Relaxed);}
                _mm256_div_pd(_mm256_mul_pd(_mm256_set1_pd(2.),y),_mm256_add_pd(_mm256_set1_pd(1.),_mm256_sqrt_pd(rad)))
            }else{y};
            let mut a=[0.;4];let mut b=[0.;4];_mm256_storeu_pd(a.as_mut_ptr(),y);_mm256_storeu_pd(b.as_mut_ptr(),pressure);
            for j in 0..c.len{write(&sh.q[cs+start+j],a[j]);write(&sh.p[cs+start+j],b[j]);}
        }
    }
}
#[cfg(target_arch="x86_64")]
#[target_feature(enable="avx2")]
unsafe fn worker_loop(sh:Arc<Shared>,mut part:Part,pc:PoleConst){
    unsafe{
        loop{
            sh.start.wait();
            if sh.stop.load(Ordering::Relaxed){break}
            edge_phase(&sh,&mut part,&pc);
            sh.edges_done.wait();
            cell_phase(&sh,&mut part,&pc,sh.nonlinear.load(Ordering::Relaxed));
            sh.done.wait();
        }
    }
}
