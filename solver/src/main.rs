//! CPU-only port of the archived grid/solver.cpp recurrence.
//! Input: little-endian CSR mesh. Output: little-endian float32 pressure.
use std::{env, fs, io::{self, Write, BufWriter}, path::Path, process::ExitCode, time::Instant};

mod geometry;
mod parallel;
mod export;
mod simd;
mod pipeline;
mod halo;
mod temporal;
mod runtime;
mod acoustic;
mod fsi_bore;
mod fsi_solid;
mod fsi_aperture;
mod fsi_coupled;
mod fsi_port;
mod fsi_fluid3d;
mod fsi_amr;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
const C: f64 = 343.0;
const C2: f32 = 343.0 * 343.0;

#[derive(Debug)]
struct Mesh {
    steps: usize, mic: usize, dt: f64,
    ptr: Vec<usize>, idx: Vec<usize>, w: Vec<f32>,
    v: Vec<f32>, d: Vec<f32>, s: Vec<f32>,
}
struct Reader<'a> { bytes: &'a [u8], pos: usize }
impl<'a> Reader<'a> {
    fn take<const N: usize>(&mut self) -> Result<[u8; N]> {
        let end = self.pos.checked_add(N).ok_or("offset overflow")?;
        let a = self.bytes.get(self.pos..end).ok_or("truncated mesh")?.try_into()?;
        self.pos = end; Ok(a)
    }
    fn size(&mut self) -> Result<usize> {
        Ok(usize::try_from(i32::from_le_bytes(self.take()?))?)
    }
    fn sizes(&mut self, n: usize) -> Result<Vec<usize>> {
        (0..n).map(|_| self.size()).collect()
    }
    fn floats(&mut self, n: usize) -> Result<Vec<f32>> {
        (0..n).map(|_| Ok(f32::from_le_bytes(self.take()?))).collect()
    }
}
impl Mesh {
    fn decode(bytes: &[u8]) -> Result<Self> {
        let mut r = Reader { bytes, pos: 0 };
        let n = r.size()?; let m = r.size()?; let steps = r.size()?; let mic = r.size()?;
        let dt = f64::from_le_bytes(r.take()?);
        if n == 0 || steps == 0 || mic >= n || !dt.is_finite() || dt <= 0.0 {
            return Err("invalid mesh header".into());
        }
        let expected = 24u64 + 4*(n as u64+1+2*m as u64+3*n as u64);
        if expected != bytes.len() as u64 { return Err("wrong mesh byte count".into()); }
        let ptr = r.sizes(n+1)?; let idx = r.sizes(m)?;
        let w = r.floats(m)?; let v = r.floats(n)?; let d = r.floats(n)?; let s = r.floats(n)?;
        if ptr[0]!=0 || ptr[n]!=m || ptr.windows(2).any(|p| p[0]>p[1]) || idx.iter().any(|&i| i>=n) {
            return Err("invalid CSR structure".into());
        }
        if v.iter().any(|x| !x.is_finite() || *x<=0.0)
            || d.iter().chain(w.iter()).any(|x| !x.is_finite() || *x<0.0)
            || s.iter().any(|x| !x.is_finite()) { return Err("invalid coefficients".into()); }
        Ok(Self {steps,mic,dt,ptr,idx,w,v,d,s})
    }
}
fn source(t: usize, steps: usize, dt: f64) -> f32 {
    let time = t as f64 * dt; let dur = steps as f64 * dt;
    let phase = (233.08188*time)%1.0;
    let envelope = 1.0_f64.min(time/0.025).min(((dur-time)/0.075).max(0.0));
    (dt*dt*8e9*((-((phase-0.25)/0.12).powi(2)).exp()-0.12*std::f64::consts::PI.sqrt())
       *envelope*(0.45+0.55*(-((time-dur*0.55)/(dur*0.26)).powi(2)).exp())) as f32
}
fn solve(mut mesh: Mesh, h: f64, mut out: impl Write) -> Result<()> {
    if !h.is_finite() || h<=0.0 { return Err("invalid spacing".into()); }
    let n=mesh.v.len(); let k=(C*mesh.dt/h).powi(2);
    let mut u=vec![0.0_f32;n]; let mut z=u.clone();
    for i in 0..n {
        let denom=1.0+mesh.d[i];
        u[i]=2.0/denom; z[i]=(1.0-mesh.d[i])/denom;
        for j in mesh.ptr[i]..mesh.ptr[i+1] {
            mesh.w[j]=(mesh.w[j] as f64*k/mesh.v[i] as f64/denom as f64) as f32;
            if !mesh.w[j].is_finite() { return Err("nonfinite weight".into()); }
        }
    }
    let mut a=vec![0.0_f32;n]; let mut b=a.clone(); let mut c=a.clone(); let mut p=a.clone();
    let avx2=simd::available() && env::var_os("TRUMPETFORGE_SCALAR").is_none();
    eprintln!("pressure_avx2={avx2}");
    for t in 0..mesh.steps {
        simd::pressure(&b,&mut p,avx2)?;
        let drive=source(t,mesh.steps,mesh.dt);
        for i in 0..n {
            let mut q=0.0_f32;
            for j in mesh.ptr[i]..mesh.ptr[i+1] {
                q+=mesh.w[j]*(p[mesh.idx[j]]-p[i]);
            }
            c[i]=u[i]*b[i]-z[i]*a[i]+q+drive*mesh.s[i];
        }
        out.write_all(&p[mesh.mic].to_le_bytes())?;
        if t%1024==0 { out.flush()?; }
        std::mem::swap(&mut a,&mut b);
        std::mem::swap(&mut b,&mut c);
    }
    if b.iter().any(|p| !p.is_finite()) { return Err("nonfinite terminal state".into()); }
    out.flush()?; Ok(())
}
fn run() -> Result<()> {
    let args: Vec<String> = env::args().collect();
    if args.get(1).map(String::as_str)==Some("fsi-bore"){return fsi_coupled::run_bore(&args)}
    if args.get(1).map(String::as_str)==Some("fsi-local"){return fsi_coupled::run(&args)}
    if args.get(1).map(String::as_str)==Some("mesh"){
        if !(args.len()==6||args.len()==7){return Err("usage: mesh KIND SPACING_M DURATION_S OUTPUT.bin [WORKERS]".into())}
        let kind=geometry::Kind::parse(&args[2])?;
        let workers=if args.len()==7{args[6].parse()?}else{std::thread::available_parallelism().map_or(1,|n|n.get())};
        let start=Instant::now();
        let m=geometry::build(kind,args[3].parse()?,args[4].parse()?,workers)?;
        geometry::write_mesh(&m,BufWriter::new(fs::File::create(&args[5])?))?;
        eprintln!("mesh_elapsed_s={:.6}",start.elapsed().as_secs_f64());return Ok(())
    }
    if args.get(1).map(String::as_str)==Some("fsi-amr-bench"){return fsi_amr::run(&args)}
    if args.get(1).map(String::as_str)==Some("acoustic"){return acoustic::run(&args)}
    if args.get(1).map(String::as_str)==Some("modal"){return acoustic::modal::run(&args)}
    if args.get(1).map(String::as_str)==Some("export"){return export::run(&args)}
    if !(args.len()==4||args.len()==5) { return Err("usage: trumpetforge-solver MESH.bin OUTPUT.raw GRID_SPACING_M [WORKERS]".into()); }
    let h: f64=args[3].parse()?;
    let mesh=Mesh::decode(&fs::read(&args[1])?)?;
    let output=Path::new(&args[2]);
    if fs::canonicalize(&args[1]).ok()==fs::canonicalize(output).ok() { return Err("input and output coincide".into()); }
    let start=Instant::now(); let cells=mesh.v.len(); let steps=mesh.steps;
    let workers:usize=if args.len()==5{args[4].parse()?}else{1};
    let writer=BufWriter::new(fs::File::create(output)?);
    if workers>1 && env::var_os("TRUMPETFORGE_TEMPORAL").is_some(){
        let depth=env::var("TRUMPETFORGE_TEMPORAL")?.parse()?;temporal::solve(mesh,h,workers,depth,writer)?;
    }else if workers>1 && env::var_os("TRUMPETFORGE_HALO").is_some(){halo::solve(mesh,h,workers,writer)?;}
    else if workers>1 && env::var_os("TRUMPETFORGE_PIPELINE").is_some(){pipeline::solve(mesh,h,workers,writer)?;}
    else if workers>1{parallel::solve(mesh,h,workers,writer)?;}else{runtime::pin(0);solve(mesh,h,writer)?;}
    eprintln!("cells={cells} steps={steps} elapsed_s={:.6}",start.elapsed().as_secs_f64());
    Ok(())
}
fn main() -> ExitCode {
    match run() { Ok(())=>ExitCode::SUCCESS, Err(e)=>{ let _=writeln!(io::stderr(),"{e}"); ExitCode::FAILURE } }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test] fn truncated_input_is_rejected() { assert!(Mesh::decode(&[0;23]).is_err()); }
    #[test] fn zero_source_stays_zero() {
        let mesh=Mesh{steps:16,mic:0,dt:4e-6,ptr:vec![0,1,2],idx:vec![1,0],
            w:vec![1.0;2],v:vec![1.0;2],d:vec![0.0;2],s:vec![0.0;2]};
        let mut output=Vec::new(); solve(mesh,0.004,&mut output).unwrap();
        assert_eq!(output,vec![0;64]);
    }
    #[test] fn invalid_spacing_is_rejected() {
        let mesh=Mesh{steps:1,mic:0,dt:4e-6,ptr:vec![0,0],idx:vec![],
            w:vec![],v:vec![1.0],d:vec![0.0],s:vec![0.0]};
        assert!(solve(mesh,0.0,Vec::new()).is_err());
    }
}
