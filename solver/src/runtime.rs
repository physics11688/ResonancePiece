//! Optional worker pinning and short spin/yield barrier. No system-wide settings.
use std::sync::{Barrier,atomic::{AtomicUsize,Ordering}};
pub struct Sync{normal:Barrier,workers:usize,count:AtomicUsize,epoch:AtomicUsize,spin:bool}
impl Sync{
    pub fn new(workers:usize)->Self{Self{normal:Barrier::new(workers),workers,count:AtomicUsize::new(0),epoch:AtomicUsize::new(0),spin:std::env::var_os("TRUMPETFORGE_SPIN").is_some()}}
    pub fn wait(&self){
        if !self.spin{self.normal.wait();return}
        let e=self.epoch.load(Ordering::Acquire);
        if self.count.fetch_add(1,Ordering::AcqRel)+1==self.workers{
            self.count.store(0,Ordering::Relaxed);
            self.epoch.fetch_add(1,Ordering::Release);
        }else{
            let mut i=0;
            while self.epoch.load(Ordering::Acquire)==e{
                if i<256{std::hint::spin_loop();i+=1;}else{std::thread::yield_now();}
            }
        }
    }
}
pub fn pin(worker:usize){
    if std::env::var_os("TRUMPETFORGE_AFFINITY").is_none(){return}
    let offset=std::env::var("TRUMPETFORGE_CORE_OFFSET").ok().and_then(|s|s.parse::<usize>().ok()).unwrap_or(0);
    if let Err(e)=pin_impl(worker.saturating_add(offset)){eprintln!("affinity worker={worker} failed: {e}");}
}
#[cfg(windows)]
fn pin_impl(worker:usize)->std::result::Result<(),String>{
    use std::ffi::c_void;
    #[link(name="kernel32")]
    unsafe extern "system"{
        fn GetCurrentProcess()->*mut c_void;
        fn GetCurrentThread()->*mut c_void;
        fn GetProcessAffinityMask(p:*mut c_void,process:*mut usize,system:*mut usize)->i32;
        fn SetThreadAffinityMask(t:*mut c_void,mask:usize)->usize;
    }
    let mut mask=0;let mut system=0;
    unsafe{
        if GetProcessAffinityMask(GetCurrentProcess(),&mut mask,&mut system)==0{return Err(std::io::Error::last_os_error().to_string())}
        let allowed:Vec<_>=(0..usize::BITS).filter(|&i|mask&(1usize<<i)!=0).collect();
        if allowed.is_empty(){return Err("empty CPU mask".into())}
        let cpu=allowed[worker%allowed.len()];
        if SetThreadAffinityMask(GetCurrentThread(),1usize<<cpu)==0{return Err(std::io::Error::last_os_error().to_string())}
        eprintln!("affinity worker={worker} cpu={cpu}");
    }Ok(())
}
#[cfg(target_os="linux")]
fn pin_impl(worker:usize)->std::result::Result<(),String>{
    unsafe extern "C"{fn sched_getaffinity(pid:i32,size:usize,mask:*mut usize)->i32;fn sched_setaffinity(pid:i32,size:usize,mask:*const usize)->i32;}
    let mut mask=[0usize;128/std::mem::size_of::<usize>()];
    unsafe{
        if sched_getaffinity(0,128,mask.as_mut_ptr())!=0{return Err(std::io::Error::last_os_error().to_string())}
        let ids:Vec<_>=(0..1024).filter(|i|mask[i/(usize::BITS as usize)]&(1usize<<(i%(usize::BITS as usize)))!=0).collect();
        if ids.is_empty(){return Err("empty CPU mask".into())}
        let cpu=ids[worker%ids.len()];mask.fill(0);mask[cpu/(usize::BITS as usize)]=1usize<<(cpu%(usize::BITS as usize));
        if sched_setaffinity(0,128,mask.as_ptr())!=0{return Err(std::io::Error::last_os_error().to_string())}
        eprintln!("affinity worker={worker} cpu={cpu}");
    }Ok(())
}
#[cfg(not(any(windows,target_os="linux")))]
fn pin_impl(_:usize)->std::result::Result<(),String>{Err("unsupported platform".into())}
/// Conservative estimated per-worker cache budget, accounting for shared L2.
pub fn cache_cells(workers:usize)->usize{
    let mut bytes=0usize;let mut sharing=workers;
    #[cfg(target_arch="x86_64")]
    {
        use std::arch::x86_64::{__cpuid,__cpuid_count};
        let max=unsafe{__cpuid(0)}.eax;
        if max>=4{
            for i in 0..32{
                let r=unsafe{__cpuid_count(4,i)};
                if r.eax&31==0{break}
                if (r.eax>>5)&7==2{
                    let line=(r.ebx&4095) as usize+1;let partitions=((r.ebx>>12)&1023) as usize+1;
                    let ways=((r.ebx>>22)&1023) as usize+1;let sets=r.ecx as usize+1;
                    bytes=line.saturating_mul(partitions).saturating_mul(ways).saturating_mul(sets);
                    sharing=(((r.eax>>14)&4095) as usize+1).min(workers).max(1);break
                }
            }
        }
    }
    if let Ok(s)=std::env::var("TRUMPETFORGE_L2_BYTES"){if let Ok(v)=s.parse::<usize>(){bytes=v;sharing=workers;}}
    if bytes==0{bytes=256*1024;sharing=1;}
    let cells=((bytes/sharing*3/4/96)/8*8).max(64);
    eprintln!("l2_bytes={bytes} sharing={sharing} estimated_tile_cells={cells}");
    cells
}
#[cfg(test)]mod tests{
    use super::*;
    #[test]fn spin_generations(){
        let s=Sync{normal:Barrier::new(4),workers:4,count:AtomicUsize::new(0),epoch:AtomicUsize::new(0),spin:true};
        let a:Vec<_>=(0..4).map(|_|AtomicUsize::new(0)).collect();
        std::thread::scope(|scope|{for i in 0..4{let(s,a)=(&s,&a);scope.spawn(move||{
            for t in 1..=1000{a[i].store(t,Ordering::Relaxed);s.wait();assert!(a.iter().all(|v|v.load(Ordering::Relaxed)>=t));s.wait();}
        });}});
    }
}
