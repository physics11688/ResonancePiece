//! Direct finite-duration audio and idealized open-bore shell geometry.
use super::{geometry::Kind,Mesh,Result};
use std::{f64::consts::PI,fs,io::Write,path::Path};
fn wav(data:&[f32],dt:f64)->Result<Vec<u8>>{
    const RATE:u32=48000;
    let count=(data.len() as f64*dt*RATE as f64).floor() as usize;
    let bytes=u32::try_from(count.checked_mul(2).ok_or("WAV size overflow")?)?;
    let peak=data.iter().map(|p|p.abs()).fold(0.,f32::max);
    let gain=if peak>0.{0.9/peak as f64}else{1.};
    let cutoff=(0.45*RATE as f64*dt).min(0.45);
    let radius=(16./cutoff).ceil().clamp(32.,512.) as i64;
    let mut o=Vec::new();o.extend(b"RIFF");o.extend((36+bytes).to_le_bytes());o.extend(b"WAVEfmt ");
    o.extend(16u32.to_le_bytes());o.extend(1u16.to_le_bytes());o.extend(1u16.to_le_bytes());
    o.extend(RATE.to_le_bytes());o.extend((2*RATE).to_le_bytes());o.extend(2u16.to_le_bytes());o.extend(16u16.to_le_bytes());
    o.extend(b"data");o.extend(bytes.to_le_bytes());
    for i in 0..count{
        let t=i as f64/(RATE as f64*dt);let center=t.floor() as i64;let mut sum=0.;let mut norm=0.;
        for j in center-radius+1..=center+radius{
            let d=t-j as f64;if d.abs()>=radius as f64{continue}
            let a=2.*PI*cutoff*d;
            let sinc=if a.abs()<1e-12{1.}else{a.sin()/a};
            let w=sinc*0.5*(1.+(PI*d/radius as f64).cos());
            norm+=w;if j>=0&&(j as usize)<data.len(){sum+=data[j as usize] as f64*w;}
        }
        let p=(sum/norm*gain).clamp(-1.,1.);
        o.extend(((p*32767.).round() as i16).to_le_bytes());
    }
    Ok(o)
}
type P=[f32;3];
fn stl(kind:Kind,mut out:impl Write)->Result<()>{
    let nx=280usize;let na=64usize;let mut vertices=Vec::<P>::new();
    for wall in [0.,0.0007]{
        for i in 0..=nx{
            let x=1.4*i as f64/nx as f64;let(r,e,a,cy)=kind.section(x);
            for j in 0..na{
                let t=2.*PI*j as f64/na as f64;let(u,q)=((r*e+wall)*t.cos(),(r/e+wall)*t.sin());
                vertices.push([(1000.*x) as f32,(1000.*(cy+u*a.cos()-q*a.sin())) as f32,(1000.*(u*a.sin()+q*a.cos())) as f32]);
            }
        }
    }
    let stride=(nx+1)*na;let mut tris=Vec::new();
    for i in 0..nx{for j in 0..na{
        let k=(j+1)%na;let(a,b,c,d)=(i*na+j,i*na+k,(i+1)*na+j,(i+1)*na+k);
        tris.extend([[a,c,b],[b,c,d],[a+stride,b+stride,c+stride],[b+stride,d+stride,c+stride]]);
    }}
    for j in 0..na{
        let k=(j+1)%na;
        tris.extend([[j,k,j+stride],[k,k+stride,j+stride]]);
        let(a,b)=(nx*na+j,nx*na+k);
        tris.extend([[a,a+stride,b],[b,a+stride,b+stride]]);
    }
    let mut header=[0u8;80];let title=b"TrumpetForge idealized shell; mm; not fabrication validated";
    header[..title.len()].copy_from_slice(title);out.write_all(&header)?;
    out.write_all(&(tris.len() as u32).to_le_bytes())?;
    for [a,b,c] in tris{
        let(a,b,c)=(vertices[a],vertices[b],vertices[c]);
        let u=[b[0]-a[0],b[1]-a[1],b[2]-a[2]];let v=[c[0]-a[0],c[1]-a[1],c[2]-a[2]];
        let n=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];
        let len=(n.iter().map(|x|x*x).sum::<f32>()).sqrt();
        for p in [n.map(|x|if len>0.{x/len}else{0.}),a,b,c]{for f in p{out.write_all(&f.to_le_bytes())?;}}
        out.write_all(&0u16.to_le_bytes())?;
    }
    Ok(())
}
fn b64(bytes:&[u8])->String{
    const A:&[u8]=b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut s=String::new();
    for c in bytes.chunks(3){
        let v=((c[0] as usize)<<16)|((c.get(1).copied().unwrap_or(0) as usize)<<8)|(c.get(2).copied().unwrap_or(0) as usize);
        for i in 0..4{s.push(if i>c.len(){'='}else{A[(v>>(18-6*i))&63] as char});}
    }s
}
pub fn run(args:&[String])->Result<()>{
    if args.len()!=6{return Err("usage: export KIND MESH.bin PRESSURE.raw OUTPUT_PREFIX".into())}
    let kind=Kind::parse(&args[2])?;let mesh=Mesh::decode(&fs::read(&args[3])?)?;
    let raw=fs::read(&args[4])?;if raw.len()!=mesh.steps*4{return Err("pressure length mismatch".into())}
    let data:Vec<_>=raw.chunks_exact(4).map(|p|f32::from_le_bytes(p.try_into().unwrap())).collect();
    if data.iter().any(|x|!x.is_finite()){return Err("nonfinite pressure".into())}
    let prefix=&args[5];
    if let Some(p)=Path::new(prefix).parent(){if !p.as_os_str().is_empty(){fs::create_dir_all(p)?;}}
    let audio=wav(&data,mesh.dt)?;fs::write(format!("{prefix}.wav"),&audio)?;
    stl(kind,fs::File::create(format!("{prefix}.stl"))?)?;
    let rms=(data.iter().map(|x|(*x as f64).powi(2)).sum::<f64>()/data.len() as f64).sqrt();
    let mut rings=String::from("[");
    for i in 0..=100{if i>0{rings.push(',');}let x=1.4*i as f64/100.;let(r,e,a,cy)=kind.section(x);
        rings.push_str(&format!("[{x},{r},{e},{a},{cy}]"));}
    rings.push(']');
    let html=include_str!("report.html").replace("__KIND__",&args[2]).replace("__RINGS__",&rings)
        .replace("__AUDIO__",&b64(&audio)).replace("__DURATION__",&format!("{:.6}",data.len() as f64*mesh.dt))
        .replace("__RMS__",&format!("{rms:.8}"));
    fs::write(format!("{prefix}.html"),html)?;
    Ok(())
}
#[cfg(test)]mod tests{
    use super::*;
    #[test]fn wav_header(){let w=wav(&[0.0;100],1./48000.).unwrap();assert_eq!(&w[..4],b"RIFF");assert_eq!(w.len(),244);}
    #[test]fn base64(){assert_eq!(b64(b"abc"),"YWJj");assert_eq!(b64(b"a"),"YQ==");}
}
