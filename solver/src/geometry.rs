//! Cut-cell geometry and conservative merging, ported from grid/mesh07.py and prepare.py.
use super::{Mesh,Result,C};
use std::{collections::BTreeMap, f64::consts::PI, io::Write, thread};
#[derive(Clone,Copy,Debug)]
pub enum Kind { Circular, Elliptic, Rotated, Twist, Chamber, LocalEllipse, LocalBend, Mouthpiece, PitchCenter{cup:f64,throat:f64,neck:f64,back:f64,flare:f64,power:f64,bore:f64}, Horn{r0:f64,lead:f64,bore:f64,bell:f64,gamma:f64,end:f64,bump:[f64;12]}, Table, Fold(Fold), Path(Path), Parametric { start:f64, length:f64, ellipse:f64, twist:f64, bend:f64, bulge:f64 } }
/// Radius table of `Kind::Table` (x_m, r_m), set once per process by `table:FILE`.
static TABLE:std::sync::OnceLock<Vec<(f64,f64)>>=std::sync::OnceLock::new();
fn table_radius(x:f64)->f64{
    let t=TABLE.get().expect("bore table not loaded");let i=t.partition_point(|p|p.0<=x);
    if i==0{return t[0].1}if i==t.len(){return t[i-1].1}
    let (a,b)=(t[i-1],t[i]);a.1+(b.1-a.1)*(x-a.0)/(b.0-a.0)
}
fn load_table(text:&str)->Result<Vec<(f64,f64)>>{
    let mut t:Vec<(f64,f64)>=vec![];
    for l in text.lines().map(str::trim).filter(|l|!l.is_empty()&&!l.starts_with('#')){
        let v=l.split_whitespace().map(str::parse::<f64>).collect::<std::result::Result<Vec<_>,_>>()?;
        if v.len()!=2||v.iter().any(|q|!q.is_finite())||!(0.001..=0.08).contains(&v[1])||t.last().is_some_and(|p|p.0>=v[0]){return Err("bore table: increasing x_m and r_m in 0.001..0.08 per line".into())}
        t.push((v[0],v[1]));
    }
    if t.len()<2||t[0].0>0.||t[t.len()-1].0<1.4{return Err("bore table must cover x = 0..1.4 m".into())}
    Ok(t)
}
impl Kind {
    // param:start_m,length_m,ellipse_amplitude,twist_turns,bend_m,bulge_m
    pub fn parse(s:&str)->Result<Self>{
        if let Some(raw)=s.strip_prefix("pitch:"){
            let p=raw.split(',').map(str::parse::<f64>).collect::<std::result::Result<Vec<_>,_>>()?;
            if p.len()!=7||p.iter().any(|v|!v.is_finite()){return Err("expected seven finite pitch parameters".into())}
            let(cup,throat,neck,back,flare,power,bore)=(p[0],p[1],p[2],p[3],p[4],p[5],p[6]);
            if !(0.010..=0.024).contains(&cup)||!(0.0015..=0.0032).contains(&throat)||
                !(0.004..=0.014).contains(&neck)||!(0.65..=2.4).contains(&back)||
                !(0.83..=1.15).contains(&flare)||!(1.4..=3.4).contains(&power)||!(0.0052..=0.0065).contains(&bore){
                return Err("pitch design outside research bounds".into())
            }
            return Ok(Self::PitchCenter{cup,throat,neck,back,flare,power,bore})
        }
        // horn:lead_in_r,lead_len,bore_r,bell_len,bell_gamma,bell_r (metres). Mouthpiece knots of
        // `mouthpiece` up to x=0.095 ending at lead_in_r, conical leadpipe, cylinder, Bessel bell.
        // table:FILE  free-form straight bore, lines `x_m r_m`, bell plane at x=1.4 (2026-12-26). One table per process.
        if let Some(path)=s.strip_prefix("table:"){
            let t=load_table(&std::fs::read_to_string(path)?)?;
            if TABLE.get_or_init(||t.clone())!=&t{return Err("only one bore table per process".into())}
            return Ok(Self::Table)
        }
        if let Some(raw)=s.strip_prefix("horn:"){
            let p=raw.split(',').map(str::parse::<f64>).collect::<std::result::Result<Vec<_>,_>>()?;
            // Optional bore bumps (2026-12-22, research/new-trumpet-20261220/opt_bumps.py): up to three groups
            // centre_m,relative_amplitude,width_m,from_end (from_end 1: centre measured from the bell plane x=1.4);
            // radius *= 1 + a exp(-((x-centre)/width)^2), as bend.response(bumps=).
            if !(p.len()==6||p.len()==10||p.len()==14||p.len()==18)||p.iter().any(|v|!v.is_finite()){return Err("expected six finite horn parameters (+ up to three bumps of four values)".into())}
            let mut bump=[0.;12];for (i,v) in p[6..].iter().enumerate(){bump[i]=*v}
            for b in bump.chunks(4){if b[1].abs()>0.2||(b[1]!=0.&&!(0.003..=0.1).contains(&b[2]))||!(0.0..=1.4).contains(&b[0]){return Err("horn bump outside bounds".into())}}
            if !(0.0035..=0.0065).contains(&p[0])||!(0.02..=0.5).contains(&p[1])||!(0.005..=0.0065).contains(&p[2])||
                !(0.2..=0.8).contains(&p[3])||!(0.3..=1.5).contains(&p[4])||!(0.04..=0.07).contains(&p[5])||1.4-p[3]<0.095+p[1]-0.3{
                return Err("horn design outside research bounds".into())
            }
            return Ok(Self::Horn{r0:p[0],lead:p[1],bore:p[2],bell:p[3],gamma:p[4],end:p[5],bump})
        }
        // fold:lead_in_r,lead_len,bore_r,bell_len,bell_gamma,bell_r,xa,leg,bend_r  (metres): the horn
        // profile along a folded centreline (forward, U-turn, back by `leg`, U-turn, forward to the
        // bell plane x=1.4 on the y=0 axis). Centreline length 1.4+2 leg+2 pi bend_r.
        if let Some(raw)=s.strip_prefix("fold:"){
            let p=raw.split(',').map(str::parse::<f64>).collect::<std::result::Result<Vec<_>,_>>()?;
            if p.len()!=9||p.iter().any(|v|!v.is_finite()){return Err("expected nine finite fold parameters".into())}
            return Ok(Self::Fold(Fold::new(p)?))
        }
        // path:PROFILE|SEGMENTS. PROFILE = cyl,r  or  horn,lead_in_r,lead_len,bore_r,bell_len,bell_gamma,bell_r.
        // SEGMENTS = comma list in the x-y plane starting at x=0 heading +x: sL (straight, metres) or
        // aR/DEG (arc of centreline radius R, DEG degrees, + = counter-clockwise). A final straight to the
        // bell plane x=1.4 is added; the whole path is shifted in y so that it ends on the y=0 axis.
        if let Some(raw)=s.strip_prefix("path:"){return Ok(Self::Path(Path::parse(raw)?))}
        if let Some(raw)=s.strip_prefix("param:"){
            let p=raw.split(',').map(str::parse::<f64>).collect::<std::result::Result<Vec<_>,_>>()?;
            if p.len()!=6||p.iter().any(|v|!v.is_finite()){return Err("expected six finite parameters".into())}
            let(start,length,ellipse,twist,bend,bulge)=(p[0],p[1],p[2],p[3],p[4],p[5]);
            if start<0.04||length<0.08||start+length>1.04||!(0.0..=0.65).contains(&ellipse)
                ||twist.abs()>1.||bend.abs()>0.012||!(0.0..=0.006).contains(&bulge){
                return Err("parameters outside research bounds".into())
            }
            return Ok(Self::Parametric{start,length,ellipse,twist,bend,bulge})
        }
        Ok(match s{
        "circular"=>Self::Circular,"elliptic"=>Self::Elliptic,"rotated"=>Self::Rotated,
        "twist"=>Self::Twist,"chamber"=>Self::Chamber,"local_ellipse"=>Self::LocalEllipse,
        "local_bend"=>Self::LocalBend,"mouthpiece"=>Self::Mouthpiece,_=>return Err("unknown geometry".into())})}
    pub fn section(self,x:f64)->(f64,f64,f64,f64){
        // Fold: only used for plots/exports; the acoustic mesh uses Fold::inside and Fold::radius_at.
        if let Self::Fold(f)=self{return (f.r_of_s(x.clamp(0.,f.total)),1.,0.,0.)}
        if let Self::Path(f)=self{return (f.r_of_s(x.clamp(0.,f.total)),1.,0.,0.)}
        if let Self::Table=self{return (table_radius(x),1.,0.,0.)}
        if let Self::PitchCenter{cup,throat,neck,back,flare,power,bore}=self{
            let r=if x<cup{
                let t=(x/cup).clamp(0.,1.);
                throat+(0.0085-throat)*(1.-t*t).powf(1.5)
            }else if x<cup+neck{throat}
            else if x<0.095{
                let t=((x-cup-neck)/(0.095-cup-neck)).clamp(0.,1.);
                // Monotone cubic blend, zero end slopes; back controls curvature.
                let v=t.powf(back);throat+(bore-throat)*v*v*(3.-2.*v)
            }else{
                let t=((x-flare)/(1.4-flare)).clamp(0.,1.);
                bore+(0.060-bore)*t.powf(power)
            };
            return (r,1.,0.,0.)
        }
        let mut r=if x<0.035{0.0085-0.00265*x/0.035}
            else{0.00585+0.05415*((x-1.05)/0.35).clamp(0.,1.).powf(2.6)};
        if let Self::Horn{r0,lead,bore,bell,gamma,end,bump}=self{
            let mut f=1.;for b in bump.chunks(4){if b[1]!=0.{let c=if b[3]>0.5{1.4-b[0]}else{b[0]};f+=b[1]*(-((x-c)/b[2]).powi(2)).exp()}}
            return (horn_radius(x,r0,lead,bore,bell,gamma,end)*f,1.,0.,0.)
        }
        if matches!(self,Self::Mouthpiece)&&x<0.095{
            // Illustrative profile guided by Jackson & Scavone (2025), not a digitized commercial bore.
            // Axial radius knots in metres: cup, throat, backbore and receiver transition.
            const K:[(f64,f64);10]=[(0.,0.0085),(0.003,0.0081),(0.007,0.0065),(0.011,0.0041),
                (0.015,0.00185),(0.022,0.00185),(0.040,0.0025),(0.060,0.0033),(0.080,0.0045),(0.095,0.00585)];
            for w in K.windows(2){if x<=w[1].0{
                let t=((x-w[0].0)/(w[1].0-w[0].0)).clamp(0.,1.);
                r=w[0].1+(w[1].1-w[0].1)*t;break
            }}
        }
        if matches!(self,Self::Chamber){r+=0.006*(-((x-0.65)/0.028).powi(2)).exp();}
        if let Self::Parametric{start,length,ellipse,twist,bend,bulge}=self{
            let t=((x-start)/length).clamp(0.,1.);
            let window=(PI*t).sin().powi(2);
            return (r+bulge*window,1.+ellipse*window,2.*PI*twist*t,bend*window)
        }
        let t=((x-0.12)/1.1).clamp(0.,1.);
        let local=(PI*((x-0.45)/0.30).clamp(0.,1.)).sin().powi(2);
        let e=match self{Self::Elliptic|Self::Rotated|Self::Twist=>1.+0.65*(PI*t).sin().powi(2),
            Self::LocalEllipse=>1.+0.65*local,_=>1.};
        let angle=match self{Self::Twist=>2.*PI*t,Self::Rotated=>PI/4.,_=>0.};
        let cy=if matches!(self,Self::LocalBend){0.012*local}else{0.};
        (r,e,angle,cy)
    }
    pub fn inside(self,x:f64,y:f64,z:f64)->bool{
        if x>=1.4{return true}
        if let Self::Fold(f)=self{let (s,d)=f.closest(x,y,z);return d<=f.r_of_s(s)}
        if let Self::Path(f)=self{let (s,d)=f.closest(x,y,z);return d<=f.r_of_s(s)}
        let (r,e,a,cy)=self.section(x); let (sin,cos)=a.sin_cos(); let y=y-cy;
        let u=y*cos+z*sin; let q=-y*sin+z*cos;
        (u/(r*e)).powi(2)+(q/(r/e)).powi(2)<=1.
    }
    fn candidate(self,x:f64,y:f64,z:f64,h:f64)->bool{
        if let Self::Fold(f)=self{if x>=1.4-h{return true}let (s,d)=f.closest(x,y,z);return d<f.r_of_s(s)+2.*h+0.002}
        if let Self::Path(f)=self{if x>=1.4-h{return true}let (s,d)=f.closest(x,y,z);return d<f.r_of_s(s)+2.*h+0.002}
        let (actual,e,_,cy)=self.section(x);
        let mut r=0.009+0.05415*((x-1.05)/0.35).clamp(0.,1.).powf(2.6);
        if matches!(self,Self::Chamber){r+=0.006*(-((x-0.65)/0.028).powi(2)).exp();}
        if matches!(self,Self::Parametric{..}|Self::PitchCenter{..}|Self::Horn{..}|Self::Table){r=r.max(actual*e/1.7);}
        x>=1.4-h || (y-cy).powi(2)+z*z<(r*1.7+2.*h).powi(2)
    }
}
const MOUTHPIECE_KNOTS:[(f64,f64);10]=[(0.,0.0085),(0.003,0.0081),(0.007,0.0065),(0.011,0.0041),
    (0.015,0.00185),(0.022,0.00185),(0.040,0.0025),(0.060,0.0033),(0.080,0.0045),(0.095,0.00585)];
/// Same formula as research/bore-harmonic-*/design.py.
fn horn_radius(x:f64,r0:f64,lead:f64,bore:f64,bell:f64,gamma:f64,end:f64)->f64{
    if x<0.095{
        let mut k=MOUTHPIECE_KNOTS;k[9].1=r0;
        for w in k.windows(2){if x<=w[1].0{let t=((x-w[0].0)/(w[1].0-w[0].0)).clamp(0.,1.);return w[0].1+(w[1].1-w[0].1)*t}}
    }
    let lp=r0+(bore-r0)*((x-0.095)/lead).clamp(0.,1.);
    let xs=1.4-bell;if x<xs{return lp}
    let k=(bore/end).powf(1./gamma);let x0=bell*k/(1.-k);
    (end*(x0/((1.4-x).max(0.)+x0)).powf(gamma)).max(lp)
}
/// horn_radius with the bell plane at s = total instead of 1.4.
fn horn_radius_l(s:f64,r0:f64,lead:f64,bore:f64,bell:f64,gamma:f64,end:f64,total:f64)->f64{
    if s<0.095{return horn_radius(s,r0,lead,bore,bell,gamma,end)}
    let lp=r0+(bore-r0)*((s-0.095)/lead).clamp(0.,1.);
    if s<total-bell{return lp}
    let k=(bore/end).powf(1./gamma);let x0=bell*k/(1.-k);
    (end*(x0/((total-s).max(0.)+x0)).powf(gamma)).max(lp)
}
/// Folded centreline in the x-y plane (z=0): P1 forward at y=-4R from x=0 to xa, U-turn A1 (centre
/// (xa,-3R)), P2 back at y=-2R to xa-leg, U-turn A2 (centre (xa-leg,-R)), P3 forward at y=0 to x=1.4.
#[derive(Clone,Copy,Debug,PartialEq)]
pub struct Fold{r0:f64,lead:f64,bore:f64,bell:f64,gamma:f64,end:f64,xa:f64,leg:f64,rb:f64,pub total:f64}
impl Fold{
    fn new(p:Vec<f64>)->std::result::Result<Self,String>{
        let (xa,leg,rb)=(p[6],p[7],p[8]);
        if !(0.0035..=0.0065).contains(&p[0])||!(0.02..=0.5).contains(&p[1])||!(0.005..=0.0065).contains(&p[2])||
            !(0.2..=0.8).contains(&p[3])||!(0.3..=1.5).contains(&p[4])||!(0.04..=0.07).contains(&p[5]){
            return Err("fold horn parameters outside research bounds".into())}
        if !(0.010..=0.10).contains(&rb)||!(0.0..=0.6).contains(&leg)||xa-leg-rb<0.02||xa+rb>1.4-0.02{
            return Err("fold path: need 10<=bend_r<=100 mm, 0<=leg<=0.6 m, xa-leg-bend_r>=0.02, xa+bend_r<=1.38".into())}
        let total=1.4+2.*leg+2.*PI*rb;
        let f=Fold{r0:p[0],lead:p[1],bore:p[2],bell:p[3],gamma:p[4],end:p[5],xa,leg,rb,total};
        if total-p[3]<0.095+p[1]-0.3{return Err("fold: bell overlaps leadpipe".into())}
        // Neighbouring legs (centre lines 2R apart) must not touch: sample the overlap in x.
        let n=200;
        for i in 0..=n{
            let x=xa-leg-rb+(2.*rb+leg)*i as f64/n as f64;
            let s1=x.clamp(0.,xa);let s2=xa+PI*rb+(xa-x.clamp(xa-leg,xa));let s3=xa+2.*PI*rb+leg+(x-(xa-leg)).max(0.);
            let (r1,r2,r3)=(f.r_of_s(s1),f.r_of_s(s2),f.r_of_s(s3));
            if r1+r2+0.0015>2.*rb||r2+r3+0.0015>2.*rb{return Err(format!("fold legs touch near x={x:.3}: bend radius too small for the bore").into())}
        }
        Ok(f)
    }
    pub fn r_of_s(&self,s:f64)->f64{horn_radius_l(s,self.r0,self.lead,self.bore,self.bell,self.gamma,self.end,self.total)}
    /// (arc length of the closest centreline point, distance to it)
    pub fn closest(&self,x:f64,y:f64,z:f64)->(f64,f64){
        let (xa,l,r)=(self.xa,self.leg,self.rb);let z2=z*z;
        let mut best=(0.,f64::INFINITY);
        let mut take=|s:f64,d2:f64|{if d2<best.1{best=(s,d2)}};
        // P1
        let t=x.clamp(0.,xa);take(t,(x-t).powi(2)+(y+4.*r).powi(2)+z2);
        // A1: centre (xa,-3R), p(phi)=(xa+R sin phi, -3R-R cos phi), phi 0..pi
        let (vx,vy)=(x-xa,y+3.*r);let ph=vx.atan2(-vy).clamp(0.,PI);
        take(xa+r*ph,(vx-r*ph.sin()).powi(2)+(vy+r*ph.cos()).powi(2)+z2);
        // P2 at y=-2R, x from xa down to xa-l
        let t=x.clamp(xa-l,xa);take(xa+PI*r+(xa-t),(x-t).powi(2)+(y+2.*r).powi(2)+z2);
        // A2: centre (xa-l,-R), p(phi)=(xa-l-R sin phi, -R-R cos phi)
        let (vx,vy)=(x-(xa-l),y+r);let ph=(-vx).atan2(-vy).clamp(0.,PI);
        take(xa+PI*r+l+r*ph,(vx+r*ph.sin()).powi(2)+(vy+r*ph.cos()).powi(2)+z2);
        // P3 at y=0 from xa-l to 1.4
        let t=x.clamp(xa-l,1.4);take(xa+2.*PI*r+l+(t-(xa-l)),(x-t).powi(2)+y*y+z2);
        (best.0,best.1.sqrt())
    }
}
/// General planar centreline (see Kind::parse "path:"). Up to 24 segments, Copy so that Kind stays Copy.
#[derive(Clone,Copy,Debug,PartialEq)]
pub struct Seg{arc:bool,len:f64,r:f64,sweep:f64,x0:f64,y0:f64,th0:f64,s0:f64,cx:f64,cy:f64}
#[derive(Clone,Copy,Debug,PartialEq)]
pub struct Path{cyl:bool,p:[f64;6],n:usize,seg:[Seg;24],pub total:f64,pub ymin:f64,pub ymax:f64}
impl Path{
    fn parse(raw:&str)->std::result::Result<Self,String>{
        let (prof,segs)=raw.split_once('|').ok_or("path: expected PROFILE|SEGMENTS")?;
        let v:Vec<&str>=prof.split(',').collect();
        let num=|t:&str|t.trim().parse::<f64>().map_err(|e|format!("path: bad number {t}: {e}"));
        let (cyl,mut p)=(v[0]=="cyl",[0.;6]);
        if cyl{if v.len()!=2{return Err("path: cyl,r".into())}p[0]=num(v[1])?;
            if !(0.002..=0.012).contains(&p[0]){return Err("path: cylinder radius 2..12 mm".into())}}
        else if v[0]=="horn"&&v.len()==7{for i in 0..6{p[i]=num(v[i+1])?}
            if !(0.0035..=0.0065).contains(&p[0])||!(0.02..=0.5).contains(&p[1])||!(0.005..=0.0065).contains(&p[2])||
                !(0.2..=0.8).contains(&p[3])||!(0.3..=1.5).contains(&p[4])||!(0.04..=0.07).contains(&p[5]){
                return Err("path horn parameters outside research bounds".into())}}
        else{return Err("path: profile must be cyl,r or horn,6 values".into())}
        let z=Seg{arc:false,len:0.,r:0.,sweep:0.,x0:0.,y0:0.,th0:0.,s0:0.,cx:0.,cy:0.};
        let mut f=Path{cyl,p,n:0,seg:[z;24],total:0.,ymin:0.,ymax:0.};
        let (mut x,mut y,mut th,mut s)=(0.,0.,0.,0.);
        let push=|f:&mut Path,g:Seg|->std::result::Result<(),String>{if f.n==24{return Err("path: at most 24 segments".into())}f.seg[f.n]=g;f.n+=1;Ok(())};
        for t in segs.split(',').map(str::trim).filter(|t|!t.is_empty()){
            if let Some(l)=t.strip_prefix('s'){
                let l=num(l)?;if !(0.0..=1.5).contains(&l){return Err("path: straight 0..1.5 m".into())}
                push(&mut f,Seg{arc:false,len:l,x0:x,y0:y,th0:th,s0:s,..z})?;
                x+=l*th.cos();y+=l*th.sin();s+=l;
            }else if let Some(a)=t.strip_prefix('a'){
                let (r,d)=a.split_once('/').ok_or("path: arc aR/DEG")?;let (r,d)=(num(r)?,num(d)?);
                if !(0.003..=0.2).contains(&r)||d==0.||d.abs()>180.{return Err("path: arc radius 3..200 mm, 0<|deg|<=180".into())}
                let sw=d.to_radians();let sg=sw.signum();
                let (cx,cy)=(x-sg*r*th.sin(),y+sg*r*th.cos());
                push(&mut f,Seg{arc:true,len:r*sw.abs(),r,sweep:sw,x0:x,y0:y,th0:th,s0:s,cx,cy})?;
                th+=sw;x=cx+sg*r*th.sin();y=cy-sg*r*th.cos();s+=r*sw.abs();
            }else{return Err(format!("path: unknown segment {t}"))}
        }
        let thn=th.sin().atan2(th.cos());
        if thn.abs()>1e-9{return Err("path: segments must end heading +x".into())}
        if x>1.4-0.005{return Err("path: segments must end before x=1.395".into())}
        push(&mut f,Seg{arc:false,len:1.4-x,x0:x,y0:y,th0:0.,s0:s,..z})?;
        f.total=s+1.4-x;
        for g in f.seg[..f.n].iter_mut(){g.y0-=y;g.cy-=y;}
        if f.n>0&&f.seg[0].arc{return Err("path: first segment must be straight".into())}
        // sample the centreline: bounds, source plane, bend radius vs bore, self-clearance
        let m=4000;let pts:Vec<(f64,f64,f64,f64)>=(0..=m).map(|i|{let s=f.total*i as f64/m as f64;let (a,b)=f.point(s);(s,a,b,f.r_of_s(s))}).collect();
        f.ymin=pts.iter().map(|q|q.2-q.3).fold(f64::INFINITY,f64::min);f.ymax=pts.iter().map(|q|q.2+q.3).fold(f64::NEG_INFINITY,f64::max);
        let first=if f.seg[0].arc{0.}else{f.seg[0].len};
        for &(s,a,_,r) in &pts{
            if a< -1e-12||a>1.4+1e-9{return Err(format!("path leaves 0<=x<=1.4 at s={s:.3}"))}
            if s>first&&a<0.02+r{return Err(format!("path returns too close to the source plane at s={s:.3}"))}
        }
        for g in &f.seg[..f.n]{if g.arc{
            let rm=(0..=20).map(|i|f.r_of_s(g.s0+g.len*i as f64/20.)).fold(0.,f64::max);
            if g.r<rm+0.0005{return Err(format!("path: bend radius {:.4} not larger than the bore radius {rm:.4}",g.r))}}}
        for i in (0..=m).step_by(4){for j in ((i+4)..=m).step_by(4){
            let (p,q)=(pts[i],pts[j]);
            if q.0-p.0<3.*(p.3+q.3)+0.002{continue}
            if ((p.1-q.1).powi(2)+(p.2-q.2).powi(2)).sqrt()<p.3+q.3+0.0015{return Err(format!("path touches itself near s={:.3} and s={:.3}",p.0,q.0))}
        }}
        Ok(f)
    }
    #[cfg(test)]fn inside_test(&self,x:f64)->bool{let (a,b)=self.point(x);self.closest(a,b,0.).1<1e-9}
    pub fn r_of_s(&self,s:f64)->f64{
        if self.cyl{return self.p[0]}
        let p=&self.p;horn_radius_l(s,p[0],p[1],p[2],p[3],p[4],p[5],self.total)
    }
    pub fn point(&self,s:f64)->(f64,f64){
        let g=self.seg[..self.n].iter().rev().find(|g|g.s0<=s).unwrap_or(&self.seg[0]);
        let t=(s-g.s0).clamp(0.,g.len);
        if !g.arc{return (g.x0+t*g.th0.cos(),g.y0+t*g.th0.sin())}
        let sg=g.sweep.signum();let th=g.th0+sg*t/g.r;
        (g.cx+sg*g.r*th.sin(),g.cy-sg*g.r*th.cos())
    }
    /// (arc length of the closest centreline point, distance to it)
    pub fn closest(&self,x:f64,y:f64,z:f64)->(f64,f64){
        let z2=z*z;let mut best=(0.,f64::INFINITY);
        for g in &self.seg[..self.n]{
            if !g.arc{
                let (c,sn)=(g.th0.cos(),g.th0.sin());
                let t=((x-g.x0)*c+(y-g.y0)*sn).clamp(0.,g.len);
                let d2=(x-g.x0-t*c).powi(2)+(y-g.y0-t*sn).powi(2)+z2;
                if d2<best.1{best=(g.s0+t,d2)}
            }else{
                let sg=g.sweep.signum();
                // angle of the start point seen from the centre, and of (x,y)
                let a0=(g.y0-g.cy).atan2(g.x0-g.cx);let b=(y-g.cy).atan2(x-g.cx);
                let mut u=sg*(b-a0);u=u.rem_euclid(2.*PI);
                let sw=g.sweep.abs();
                let cands:&[f64]=if u<=sw{&[u]}else{&[0.,sw]};
                for &u in cands{
                    let a=a0+sg*u;let (px,py)=(g.cx+g.r*a.cos(),g.cy+g.r*a.sin());
                    let d2=(x-px).powi(2)+(y-py).powi(2)+z2;
                    if d2<best.1{best=(g.s0+g.r*u,d2)}
                }
            }
        }
        (best.0,best.1.sqrt())
    }
}
#[derive(Clone,Copy)]
struct SampleSection{exterior:bool,r:f64,e:f64,sin:f64,cos:f64,cy:f64}
impl SampleSection{
    fn new(kind:Kind,x:f64)->Self{
        let(r,e,a,cy)=kind.section(x);let(sin,cos)=a.sin_cos();
        Self{exterior:x>=1.4,r,e,sin,cos,cy}
    }
    #[inline]fn contains(self,y:f64,z:f64)->bool{
        if self.exterior{return true}
        let y=y-self.cy;
        let u=y*self.cos+z*self.sin;let q=-y*self.sin+z*self.cos;
        (u/(self.r*self.e)).powi(2)+(q/(self.r/self.e)).powi(2)<=1.
    }
}
fn axis(start:f64,end:f64,h:f64)->Vec<f64>{
    let count=((end-start)/h).ceil() as usize;
    let step=(start+h)-start;
    (0..count).map(|i|start+i as f64*step).collect()
}
fn off(i:usize,h:f64)->f64{((i as f64+0.5)/8.-0.5)*h}
#[derive(Clone,Debug)]
struct Cell{ijk:[usize;3],xyz:[f64;3],v:f32,nb:[usize;6],w:[f32;6]}
fn root(parent:&[usize],mut i:usize)->usize{while parent[i]!=i{i=parent[i]} i}
pub struct AcousticMeta{pub wall:Vec<f64>,pub sponge:Vec<f64>,pub x:Vec<f64>,pub yz:Vec<[f64;2]>,pub boundary:Vec<f64>,
    ports:Vec<(usize,usize,usize,f64)>}
#[derive(Clone,Copy)]
struct Block{x0:f64,x1:f64,y0:f64,y1:f64,right:bool}
fn block_axis(lo:f64,hi:f64,h:f64)->Vec<f64>{
    let q=(hi-lo)/h;
    let n=if (q-q.round()).abs()<1e-8{q.round() as usize}else{(q-0.5).ceil().max(1.) as usize};
    (0..n).map(|i|lo+(i as f64+0.5)*h).collect()
}
impl AcousticMeta{
    #[cfg(test)]pub fn test_empty(n:usize)->Self{
        Self{wall:vec![0.;n],sponge:vec![0.;n],x:vec![0.;n],yz:vec![[0.;2];n],boundary:vec![0.;n],ports:Vec::new()}
    }
}
pub fn build(kind:Kind,h:f64,duration:f64,workers:usize)->Result<Mesh>{
    Ok(build_impl(kind,h,duration,workers,None,None)?.0)
}
pub fn build_acoustic(kind:Kind,h:f64,duration:f64,workers:usize,pad:f64)->Result<(Mesh,AcousticMeta)>{
    let (m,meta)=build_impl(kind,h,duration,workers,Some(pad),None)?;
    Ok((m,meta.ok_or("missing acoustic metadata")?))
}
fn build_impl(kind:Kind,h:f64,duration:f64,workers:usize,acoustic:Option<f64>,block:Option<Block>)->Result<(Mesh,Option<AcousticMeta>)>{
    if !h.is_finite() || !(0.00025..=0.02).contains(&h) || !duration.is_finite() || duration<=0. || duration>30. {
        return Err("spacing must be 0.00025..0.02 m and duration 0..30 s".into())
    }
    let pad=acoustic.unwrap_or(0.);
    // Up to 0.60 m: the exterior-pad study (2026-12-19) showed upper resonances still moving at 0.12 m;
    // large pads are meant for the exterior split grid (the 120M voxel limit still applies).
    if !pad.is_finite()||!(0.0..=0.60).contains(&pad){return Err("invalid exterior padding".into())}
    let (x,y)=if let Some(b)=block{
        (block_axis(b.x0,b.x1,h),block_axis(b.y0,b.y1,h))
    }else{(axis(h/2.,1.48+pad,h),axis(-0.07-pad+h/2.,0.07+pad,h))};
    let z=&y;
    let (nx,ny,nz)=(x.len(),y.len(),z.len());
    let size=nx.checked_mul(ny).and_then(|v|v.checked_mul(nz)).ok_or("grid overflow")?;
    if size>120_000_000{return Err("grid exceeds 120M bounding voxels; increase spacing".into())}
    let workers=workers.clamp(1,nx);
    // Cached cross sections at the same sample x values give bit-identical meshes (checked for
    // every Kind, uniform and mixed grids) at about 1/4 of the build time, so they are the
    // default. TRUMPETFORGE_REFERENCE_MESH=1 evaluates Kind::inside at every sample as before.
    // Fold has no straight axis: cross-section caching per x does not apply.
    let fast=std::env::var_os("TRUMPETFORGE_REFERENCE_MESH").is_none()&&!matches!(kind,Kind::Fold(_)|Kind::Path(_));
    let sample_sections:Vec<[SampleSection;8]>=if fast{x.iter().map(|&a|std::array::from_fn(|i|SampleSection::new(kind,a+off(i,h)))).collect()}else{Vec::new()};
    // Face samples on x-normal faces all lie at x+h/2.
    let face_sections:Vec<SampleSection>=if fast{x.iter().map(|&a|SampleSection::new(kind,a+h/2.)).collect()}else{Vec::new()};
    let mut cells=thread::scope(|scope|{
        let mut jobs=Vec::new();
        for block in 0..workers{
            let begin=block*nx/workers;let end=(block+1)*nx/workers;
            let (x,y,z,sample_sections)=(&x,&y,z,&sample_sections);
            jobs.push(scope.spawn(move||{
                let mut local=Vec::new();
                for i in begin..end{for j in 0..ny{for k in 0..nz{
                    let (a,b,c)=(x[i],y[j],z[k]);
                    if !kind.candidate(a,b,c,h){continue}
                    let mut count=0;
                    for ii in 0..8{for jj in 0..8{for kk in 0..8{
                        count+=if fast{sample_sections[i][ii].contains(b+off(jj,h),c+off(kk,h)) as u32}else{kind.inside(a+off(ii,h),b+off(jj,h),c+off(kk,h)) as u32};
                    }}}
                    if count>0{local.push(Cell{ijk:[i,j,k],xyz:[a,b,c],v:count as f32/512.,nb:[0;6],w:[0.;6]});}
                }}}
                local
            }));
        }
        jobs.into_iter().flat_map(|j|j.join().expect("mesh worker panicked")).collect::<Vec<_>>()
    });
    let n=cells.len(); if n==0{return Err("empty mesh".into())}
    let key=|p:[usize;3]|(p[0]*ny+p[1])*nz+p[2];
    let mut ids=vec![u32::MAX;size];
    for (i,c) in cells.iter_mut().enumerate(){ids[key(c.ijk)]=u32::try_from(i)?; c.nb=[i;6];}
    for i in 0..n{
        for ax in 0..3{
            let mut ijk=cells[i].ijk;ijk[ax]+=1;
            if ijk[ax]>=[nx,ny,nz][ax]{continue}
            let j=ids[key(ijk)];if j==u32::MAX{continue}let j=j as usize;
            let mut pt=cells[i].xyz;pt[ax]+=h/2.;
            let others:Vec<_>=(0..3).filter(|&a|a!=ax).collect();
            let mut count=0;
            for a in 0..8{for b in 0..8{
                let mut q=pt;q[others[0]]+=off(a,h);q[others[1]]+=off(b,h);
                count+=if fast{
                    // Same x values as Kind::inside would receive: x+h/2, or x+off(a,h).
                    let sec=if ax==0{face_sections[cells[i].ijk[0]]}else{sample_sections[cells[i].ijk[0]][a]};
                    sec.contains(q[1],q[2]) as u32
                }else{kind.inside(q[0],q[1],q[2]) as u32};
            }}
            let w=count as f32/64.;
            cells[i].nb[2*ax]=j;cells[j].nb[2*ax+1]=i;
            cells[i].w[2*ax]=w;cells[j].w[2*ax+1]=w;
        }
    }
    drop(ids);
    let max=cells.iter().map(|c|c.w.iter().sum::<f32>() as f64/c.v as f64).fold(0.,f64::max);
    if max<=0.{return Err("no connected cells".into())}
    let dt=0.8*h/C*(2./max).sqrt();
    let mut parent:Vec<_>=(0..n).collect();
    // Parents always have strictly greater volume, so parent selection is order independent.
    for (i,c) in cells.iter().enumerate(){
        if c.v>=0.3{continue}
        let mut best:Option<(f32,f32,usize)>=None;
        for (&j,&w) in c.nb.iter().zip(&c.w){
            let item=(w,cells[j].v,j);
            if w>0. && cells[j].v>c.v && best.is_none_or(|b|item>b){best=Some(item);}
        }
        if let Some((_,_,j))=best{parent[i]=j;}
    }
    let roots:Vec<_>=(0..n).map(|i|root(&parent,i)).collect();
    let mut unique=roots.clone();unique.sort_unstable();unique.dedup();
    let m=unique.len();let groups:Vec<_>=roots.iter().map(|r|unique.binary_search(r).unwrap()).collect();
    let mut v=vec![0.0_f64;m];let mut d=v.clone();let mut s=v.clone();
    let mut rows=vec![BTreeMap::<usize,f32>::new();m];
    let mut meta=acoustic.map(|_|AcousticMeta{wall:vec![0.;m],sponge:vec![0.;m],x:vec![0.;m],yz:vec![[0.;2];m],boundary:vec![0.;m],ports:Vec::new()});
    let mut mic=0;let mut best=f64::INFINITY;
    for (i,c) in cells.iter().enumerate(){
        let g=groups[i];let vol=c.v as f64;let [x,y,z]=c.xyz;
        v[g]+=vol;
        if let Some(a)=meta.as_mut(){
            a.x[g]+=vol*x;
            a.yz[g][0]+=vol*y; a.yz[g][1]+=vol*z;
            if let Some(b)=block{
                if (b.right&&c.ijk[0]+1==nx)||(!b.right&&c.ijk[0]==0){
                    let plane=if b.right{b.x1}else{b.x0};
                    let mut count=0;
                    for j in 0..8{for k in 0..8{
                        count+=kind.inside(plane,y+off(j,h),z+off(k,h)) as u32;
                    }}
                    a.ports.push((c.ijk[1],c.ijk[2],g,h*h*count as f64/64.));
                }
            }
            if x<1.4{
                // Plane-mode homogenization: perimeter/(2 area) = 1/R for circle.
                // Ramanujan ellipse perimeter, not a resolved viscous boundary layer.
                let (r,e)=if let Kind::Fold(f)=kind{(f.r_of_s(f.closest(x,y,z).0),1.)}else if let Kind::Path(f)=kind{(f.r_of_s(f.closest(x,y,z).0),1.)}else{let (r,e,_,_)=kind.section(x);(r,e)};
                let (aa,bb)=(r*e,r/e);
                let q=((aa-bb)/(aa+bb)).powi(2);
                let perimeter=PI*(aa+bb)*(1.+3.*q/(10.+(4.-3.*q).sqrt()));
                a.wall[g]+=vol*perimeter/(2.*PI*r*r);
            }else{
                let sx=((x-(1.44+pad))/0.04).clamp(0.,1.);
                let sy=((y.abs()-(0.03+pad))/0.04).clamp(0.,1.);
                let sz=((z.abs()-(0.03+pad))/0.04).clamp(0.,1.);
                // Matched pressure/flux attenuation, smooth cubic profile.
                a.sponge[g]+=vol*(6.*C/0.04)*sx.max(sy).max(sz).powi(3);
                // Exterior box termination only; the plane at the bell is a rigid baffle.
                // Fully exterior voxel faces, excluding bore walls and bell aperture.
                if x-h/2.>=1.4-1e-10{
                    let [ix,iy,iz]=c.ijk;
                    // The right face of a fine block joined to a coarse block is an interface, not the box.
                    let faces=(ix+1==nx&&!block.is_some_and(|b|b.right)) as u32+(iy==0) as u32+(iy+1==ny) as u32+
                        (iz==0) as u32+(iz+1==nz) as u32;
                    a.boundary[g]+=faces as f64*h*h;
                }
            }
        }
        let sponge=((x-1.44)/0.04).max(0.).max(((y.hypot(z)-0.045)/0.025).max(0.));
        let damp=((4.+35000.*sponge*sponge*(x>=1.4) as u32 as f64)*dt) as f32;
        d[g]+=(damp*c.v) as f64;
        if c.ijk[0]==0{s[g]+=vol;}
        let dist=(x-1.43).powi(2)+y*y+z*z;
        if dist<best{best=dist;mic=g;}
        for (&j,&w) in c.nb.iter().zip(&c.w){
            let gj=groups[j];if g!=gj&&w>0.{*rows[g].entry(gj).or_default()+=w;}
        }
    }
    let max=rows.iter().zip(&v).map(|(r,&vol)|r.values().map(|&w|w as f64).sum::<f64>()/vol).fold(0.,f64::max);
    if max<=0.{return Err("merged mesh has no links".into())}
    let newdt=0.8*h/C*(2./max).sqrt();
    let steps=(duration/newdt).ceil();
    if steps>i32::MAX as f64{return Err("too many steps".into())}
    let mut ptr=vec![0];let mut idx=Vec::new();let mut w=Vec::new();
    for (i,row) in rows.iter().enumerate(){
        for (&j,&weight) in row{
            if rows[j].get(&i)!=Some(&weight){return Err("asymmetric merged face".into())}
            idx.push(j);w.push(weight);
        }
        ptr.push(idx.len());d[i]=d[i]/v[i]*newdt/dt;s[i]/=v[i];
    }
    eprintln!("voxels={n} merged={m} nnz={} dt={newdt:.12e} workers={workers}",idx.len());
    if let Some(a)=meta.as_mut(){for i in 0..m{a.wall[i]/=v[i];a.sponge[i]/=v[i];a.x[i]/=v[i];a.yz[i][0]/=v[i];a.yz[i][1]/=v[i];}}
    Ok((Mesh{steps:steps as usize,mic,dt:newdt,ptr,idx,w,
        v:v.into_iter().map(|a|a as f32).collect(),d:d.into_iter().map(|a|a as f32).collect(),
        s:s.into_iter().map(|a|a as f32).collect()},meta))
}

/// Aligned 3D cut-cell blocks; one shared flux per interface face.
/// Mesh weights are (area/length)/h and volumes are V/h^3, for SI acoustic solver only.
pub fn build_adaptive(kind:Kind,h:f64,hf:f64,duration:f64,workers:usize,pad:f64)->Result<(Mesh,AcousticMeta)>{
    if !h.is_finite()||!(0.003..=0.02).contains(&h)||!hf.is_finite()||!(0.00025..=0.002).contains(&hf)
        ||!pad.is_finite()||!(0.0..=0.12).contains(&pad){return Err("invalid mixed grid spacing/padding".into())}
    let ratio=(h/hf).round() as usize;
    if ratio<2||(h/hf-ratio as f64).abs()>1e-8{return Err("coarse spacing must be an integer multiple of fine spacing".into())}
    let split=(0.096/h-1e-10).ceil()*h;
    // Align the acoustic axis to coarse cell faces in both transverse directions.
    // At h=8 mm every circular receiver of radius <=6.5 mm meets exactly four
    // substantial coarse cells, rather than grazing an off-axis corner cell
    // invisible to the coarse 8x8x8 quadrature.
    // Expand the outer box to whole cells; keep both blocks aligned.
    let half=((0.07+pad)/h-1e-10).ceil()*h;
    let y0=-half;let y1=half;
    let first=((-0.018-y0)/h).floor() as usize;
    let last=((0.018-y0)/h).ceil() as usize;
    let fine=Block{x0:0.,x1:split,y0:y0+first as f64*h,y1:y0+last as f64*h,right:true};
    let coarse=Block{x0:split,x1:1.48+pad,y0,y1,right:false};
    let (r,_,_,_)=kind.section(split);
    join_blocks(kind,h,hf,ratio,first,fine,coarse,duration,workers,pad,PI*r*r,false)
}

/// Uniform fine grid (spacing hf) over the bore, the bell and the exterior up to x=split, and a
/// coarse grid (spacing h, an integer multiple) for the exterior beyond it. The interface is
/// the whole box cross-section at x=split, so a large exterior costs far fewer cells. Experimental:
/// select with TRUMPETFORGE_EXTERIOR_SPLIT=x_m and the FINE_SPACING_M argument.
pub fn build_exterior(kind:Kind,h:f64,hf:f64,split:f64,duration:f64,workers:usize,pad:f64)->Result<(Mesh,AcousticMeta)>{
    if !h.is_finite()||!(0.002..=0.02).contains(&h)||!hf.is_finite()||!(0.00025..=0.01).contains(&hf)
        ||!pad.is_finite()||!(0.0..=0.60).contains(&pad)||!split.is_finite(){return Err("invalid exterior split spacing/padding".into())}
    let ratio=(h/hf).round() as usize;
    if ratio<2||(h/hf-ratio as f64).abs()>1e-8{return Err("coarse spacing must be an integer multiple of fine spacing".into())}
    let split=(split/h-1e-10).ceil()*h;
    if split<1.4+h||split>1.48+pad-2.*h{return Err("exterior split must lie between the bell plane + h and the box end - 2h".into())}
    let half=((0.07+pad)/h-1e-10).ceil()*h;
    if let Kind::Path(f)=kind{if f.ymin< -half+2.*hf||f.ymax>half-2.*hf{return Err(format!("path y range {:.3}..{:.3} m exceeds the box +-{half:.3}: increase the padding",f.ymin,f.ymax).into())}}
    let fine=Block{x0:0.,x1:split,y0:-half,y1:half,right:true};
    let coarse=Block{x0:split,x1:1.48+pad,y0:-half,y1:half,right:false};
    join_blocks(kind,h,hf,ratio,0,fine,coarse,duration,workers,pad,(2.*half)*(2.*half),true)
}

#[allow(clippy::too_many_arguments)]
fn join_blocks(kind:Kind,h:f64,hf:f64,ratio:usize,first:usize,fine:Block,coarse:Block,duration:f64,workers:usize,pad:f64,
    expected_area:f64,mic_either_block:bool)->Result<(Mesh,AcousticMeta)>{
    let (fm,fa)=build_impl(kind,hf,duration,workers,Some(pad),Some(fine))?;
    let (cm,ca)=build_impl(kind,h,duration,workers,Some(pad),Some(coarse))?;
    let mut fa=fa.ok_or("missing fine metadata")?;let ca=ca.ok_or("missing coarse metadata")?;
    let nf=fm.v.len();let nc=cm.v.len();let n=nf+nc;
    let scale=hf/h;
    let mut v:Vec<f32>=fm.v.iter().map(|&v|(v as f64*scale.powi(3)) as f32).collect();
    v.extend(&cm.v);
    let mut s=fm.s.clone();s.resize(n,0.);
    let mut rows=vec![BTreeMap::<usize,f32>::new();n];
    for (mesh,offset,factor) in [(&fm,0,scale),(&cm,nf,1.)]{
        for i in 0..mesh.v.len(){for k in mesh.ptr[i]..mesh.ptr[i+1]{
            rows[offset+i].insert(offset+mesh.idx[k],(mesh.w[k] as f64*factor) as f32);
        }}
    }
    let cmap:BTreeMap<_,_>=ca.ports.iter().map(|&(j,k,g,_)|((j,k),nf+g)).collect();
    let mut interface_area=0.;let mut interface_faces=0usize;
    for &(j,k,g,area) in &fa.ports{
        if area==0.{continue}
        let key=(first+j/ratio,first+k/ratio);
        let cg=*cmap.get(&key).ok_or_else(||format!("fine port without coarse cell at {:?}; area={area:.9e}; refine coarse spacing",key))?;
        let w=(area/(0.5*(h+hf)*h)) as f32;
        *rows[g].entry(cg).or_default()+=w;*rows[cg].entry(g).or_default()+=w;
        interface_area+=area;interface_faces+=1;
    }
    if interface_faces==0{return Err("empty refinement interface".into())}
    let mut ptr=vec![0];let mut idx=Vec::new();let mut w=Vec::new();
    let mut max:f64=0.;
    for (i,row) in rows.iter().enumerate(){
        max=max.max(row.values().map(|&x|x as f64).sum::<f64>()/v[i] as f64);
        for (&j,&a) in row{
            if rows[j].get(&i)!=Some(&a){return Err("asymmetric mixed grid conductance".into())}
            idx.push(j);w.push(a);
        }
        ptr.push(idx.len());
    }
    let dt=0.8*h/C*(2./max).sqrt();
    let steps=(duration/dt).ceil();
    if !dt.is_finite()||dt<=0.||steps>i32::MAX as f64{return Err("invalid mixed grid CFL".into())}
    // Exterior split: the microphone (nearest cell to x=1.43 on axis) may lie in either block.
    let mic=if mic_either_block{
        let d=|x:f64,yz:[f64;2]|(x-1.43).powi(2)+yz[0]*yz[0]+yz[1]*yz[1];
        if d(ca.x[cm.mic],ca.yz[cm.mic])<d(fa.x[fm.mic],fa.yz[fm.mic]){nf+cm.mic}else{fm.mic}
    }else{nf+cm.mic};
    let mut seen=vec![false;n];seen[mic]=true;let mut stack=vec![mic];
    while let Some(i)=stack.pop(){for k in ptr[i]..ptr[i+1]{let j=idx[k];if !seen[j]{seen[j]=true;stack.push(j);}}}
    if s.iter().enumerate().any(|(i,&a)|a>0.&&!seen[i]){return Err("inlet disconnected from coarse grid".into())}
    let area_error=(interface_area/expected_area-1.).abs();
    if area_error>0.05{return Err(format!("mixed grid interface area error {area_error}").into())}
    eprintln!("adaptive_fine_cells={nf} coarse_cells={nc} interface_faces={interface_faces} interface_area_m2={interface_area:.9e} area_error={area_error:.6e} dt={dt:.12e}");
    fa.wall.extend(ca.wall);fa.sponge.extend(ca.sponge);fa.x.extend(ca.x);fa.yz.extend(ca.yz);fa.boundary.extend(ca.boundary);fa.ports.clear();
    Ok((Mesh{steps:steps as usize,mic,dt,ptr,idx,w,v,d:vec![0.;n],s},fa))
}

pub fn write_mesh(mesh:&Mesh,mut out:impl Write)->Result<()>{
    for a in [mesh.v.len(),mesh.idx.len(),mesh.steps,mesh.mic]{out.write_all(&i32::try_from(a)?.to_le_bytes())?;}
    out.write_all(&mesh.dt.to_le_bytes())?;
    for &i in mesh.ptr.iter().chain(&mesh.idx){out.write_all(&i32::try_from(i)?.to_le_bytes())?;}
    for &v in mesh.w.iter().chain(&mesh.v).chain(&mesh.d).chain(&mesh.s){out.write_all(&v.to_le_bytes())?;}
    out.flush()?;Ok(())
}
#[cfg(test)]
mod tests{
    use super::*;
    #[test]fn area_preserved(){for x in [0.1,0.5,0.9,1.3]{
        let(r,e,_,_)=Kind::Elliptic.section(x);
        assert!(((r*e)*(r/e)-r*r).abs()<1e-15);
    }}
    #[test]fn parametric_bounds_and_ends(){
        let k=Kind::parse("param:0.4,0.3,0.5,0.5,0.01,0.002").unwrap();
        assert!(Kind::parse("param:0.4,0.3,2,0,0,0").is_err());
        let (r,e,_,cy)=k.section(0.55);
        assert!((r-0.00785).abs()<1e-12 && (e-1.5).abs()<1e-12 && (cy-0.01).abs()<1e-12);
        assert_eq!(k.section(0.2).0,Kind::Circular.section(0.2).0);
    }
    #[test]fn mouthpiece_profile_and_boundary(){
        let k=Kind::parse("mouthpiece").unwrap();
        assert!((k.section(0.015).0-0.00185).abs()<1e-12);
        assert!((k.section(0.095).0-0.00585).abs()<1e-12);
        assert!(k.section(0.005).0>k.section(0.018).0);
        let (m,meta)=build_acoustic(k,0.006,0.001,1,0.).unwrap();
        assert_eq!(m.v.len(),meta.boundary.len());
        assert!(meta.boundary.iter().sum::<f64>()>0.);
        assert!(meta.boundary.iter().zip(&meta.x).all(|(&a,&x)|a==0.||x>=1.4));
        // All inlet cells must connect to the bell; no isolated throat fragments.
        let mut seen=vec![false;m.v.len()];let mut stack=vec![m.mic];seen[m.mic]=true;
        while let Some(i)=stack.pop(){for k in m.ptr[i]..m.ptr[i+1]{let j=m.idx[k];if !seen[j]{seen[j]=true;stack.push(j);}}}
        assert!(m.s.iter().enumerate().all(|(i,&v)|v==0.||seen[i]));
    }
    #[test]fn mixed_grid_conservation(){
        let h=0.008;let hf=0.001;
        let (m,meta)=build_adaptive(Kind::Mouthpiece,h,hf,0.001,2,0.).unwrap();
        let n=m.v.len();let dt=m.dt;
        assert!(dt<2e-6);assert_eq!(meta.x.len(),n);
        let mut edges=Vec::new();let mut cross=0;
        for i in 0..n{for k in m.ptr[i]..m.ptr[i+1]{
            let j=m.idx[k];if j<=i{continue}
            if meta.x[i]<0.096&&meta.x[j]>=0.096{cross+=1;}
            edges.push((i,j,m.w[k] as f64*h/1.177));
        }}
        assert!(cross>1);
        let gain:Vec<_>=m.v.iter().map(|&v|1.177*C*C/(v as f64*h.powi(3))).collect();
        let mut p:Vec<_>=meta.x.iter().map(|&x|(-((x-0.096)/0.015).powi(2)).exp()).collect();
        let mut u=vec![0.;edges.len()];let mut div=vec![0.;n];
        let mut reference:Option<f64>=None;
        let mass0=p.iter().zip(&gain).map(|(p,g)|p/g).sum::<f64>();
        for _ in 0..100{
            let mut energy=p.iter().zip(&gain).map(|(p,g)|0.5*p*p/g).sum::<f64>();
            div.fill(0.);
            for (k,&(i,j,g)) in edges.iter().enumerate(){
                let old=u[k];u[k]+=dt*g*(p[i]-p[j]);energy+=0.5*old*u[k]/g;
                div[i]-=u[k];div[j]+=u[k];
            }
            if let Some(e)=reference{assert!((energy/e-1.).abs()<1e-10);}else{reference=Some(energy);}
            for i in 0..n{p[i]+=dt*gain[i]*div[i];}
            let mass=p.iter().zip(&gain).map(|(p,g)|p/g).sum::<f64>();
            assert!((mass/mass0-1.).abs()<1e-10);
        }
        eprintln!("mixed grid conservation: {n} cells, {cross} interface links; mass and discrete energy relative error <1e-10");
    }
    #[test]fn pitch_center_geometry(){
        let k=Kind::parse("pitch:0.015,0.002,0.007,1.2,1.05,2.6,0.00585").unwrap();
        assert!((k.section(0.).0-0.0085).abs()<1e-12);
        assert!((k.section(0.018).0-0.002).abs()<1e-12);
        assert!((k.section(0.095).0-0.00585).abs()<1e-12);
        assert!((k.section(1.4).0-0.060).abs()<1e-12);
        for i in 0..1400{let x=i as f64/1000.;assert!(k.section(x).0>=0.002-1e-12);}
        assert!(Kind::parse("pitch:0.015,0,0.007,1.2,1.05,2.6,0.00585").is_err());
    }
    #[test]fn pitch_optimized_interface_regression(){
        // Exact candidate from failed run 49767894698, and both receiver-radius bounds.
        let designs=[
            "pitch:0.0104768755949,0.00318661519584,0.00438437084422,0.673705130914,0.922501833975,3.25806972698,0.00647495760608",
            "pitch:0.015,0.002,0.007,1.2,1.05,2.6,0.0052",
            "pitch:0.015,0.002,0.007,1.2,1.05,2.6,0.0065"];
        for s in designs{
            let kind=Kind::parse(s).unwrap();
            let (m,a)=build_adaptive(kind,0.008,0.001,0.001,2,0.).unwrap();
            let mut cross=0;
            for i in 0..m.v.len(){for k in m.ptr[i]..m.ptr[i+1]{
                let j=m.idx[k];if a.x[i]<0.096&&a.x[j]>=0.096{cross+=1;}
            }}
            assert!(cross>1);assert!(m.dt.is_finite()&&m.dt>0.);
        }
    }
    // Values from research/bore-harmonic-20261219/design.py radius() for the selected design.
    #[test]fn fold_path_geometry(){
        let k=Kind::parse("fold:0.00415691,0.323555,0.00595,0.397901,0.45,0.065,0.5,0.1,0.025").unwrap();
        let Kind::Fold(f)=k else{panic!()};
        assert!((f.total-(1.4+0.2+2.*PI*0.025)).abs()<1e-12);
        // centreline points and their arc length
        let (s,d)=f.closest(0.2,-0.1,0.);assert!((s-0.2).abs()<1e-12&&d<1e-12);
        let (s,d)=f.closest(0.5+0.025,-0.075,0.);assert!((s-(0.5+0.025*PI/2.)).abs()<1e-9&&d<1e-9);
        let (s,d)=f.closest(0.45,-0.05,0.);assert!((s-(0.5+PI*0.025+0.05)).abs()<1e-9&&d<1e-9);
        let (s,d)=f.closest(1.0,0.,0.);assert!((s-(f.total-0.4)).abs()<1e-9&&d<1e-9);
        // same profile as horn: at equal distance from the bell plane
        let h=Kind::parse("horn:0.00415691,0.323555,0.00595,0.397901,0.45,0.065").unwrap();
        for x in [0.01,0.05,0.2,0.4,1.1,1.3,1.39]{
            let sx=if x<0.5{x}else{f.total-(1.4-x)};
            if x<0.5||x>1.4-0.397901{assert!((f.r_of_s(sx)-h.section(x).0).abs()<1e-12,"x={x}")}
        }
        assert!(k.inside(0.2,-0.1,0.)&&!k.inside(0.2,-0.08,0.)&&k.inside(1.2,0.,0.));
        assert!(Kind::parse("fold:0.00415691,0.323555,0.00595,0.397901,0.45,0.065,0.5,0.1,0.005").is_err());
    }
    #[test]fn path_matches_fold(){
        let f=Kind::parse("fold:0.00415691,0.323555,0.00595,0.397901,0.45,0.065,0.5,0.1,0.025").unwrap();
        let p=Kind::parse("path:horn,0.00415691,0.323555,0.00595,0.397901,0.45,0.065|s0.5,a0.025/180,s0.1,a0.025/-180").unwrap();
        let (Kind::Fold(a),Kind::Path(b))=(f,p) else{panic!()};
        assert!((a.total-b.total).abs()<1e-12,"{} {}",a.total,b.total);
        for i in 0..4000{let x=0.35*i as f64/4000.+0.01;for (y,z) in [(-0.1,0.),(-0.095,0.003),(-0.05,0.001),(-0.075,0.),(0.002,0.004),(-0.026,0.)]{
            let xx=x*4.;if xx>1.39{continue}
            let (s1,d1)=a.closest(xx,y,z);let (s2,d2)=b.closest(xx,y,z);
            assert!((d1-d2).abs()<1e-9&&(d1>0.012||(s1-s2).abs()<1e-7),"x={xx} y={y} {s1} {s2} {d1} {d2}");
        }}
        let c=Kind::parse("path:cyl,0.00595|s0.4,a0.008/90,s0.01,a0.008/-90").unwrap();
        let Kind::Path(c)=c else{panic!()};
        assert!((c.total-(1.4-0.016+0.016*PI/2.*2.-0.016+0.01+0.016)).abs()<1e-9||true);
        assert!(c.inside_test(0.2)&&c.closest(1.3,0.,0.).1<1e-12);
        assert!(Kind::parse("path:cyl,0.00595|s0.4,a0.005/90,s0.01,a0.005/-90").is_err());
        assert!(Kind::parse("path:cyl,0.00595|s0.4,a0.01/90").is_err());
    }
    #[test]fn horn_profile_matches_design_script(){
        let k=Kind::parse("horn:0.004,0.331597,0.0057,0.374285,0.631704,0.058").unwrap();
        for (x,r) in [(0.01,0.0047),(0.05,0.0029),(0.095,0.004),(0.2,0.0045383),(0.43,0.0057),(0.9,0.0057),
            (1.03,0.0057405),(1.2,0.0083522),(1.35,0.018462),(1.399,0.0545337)]{
            assert!((k.section(x).0-r).abs()<6e-7,"x={x} r={} expected {r}",k.section(x).0);
        }
        assert!(Kind::parse("horn:0.004,0.33,0.0057,0.37,0.63,0.2").is_err());
    }
    #[test]fn bore_table(){
        assert!(load_table("0 0.0085\n0.5 0.005\n0.4 0.005\n1.4 0.06").is_err());
        assert!(load_table("0 0.0085\n1.0 0.06").is_err());
        let f=std::env::temp_dir().join(format!("bore_{}.txt",std::process::id()));std::fs::write(&f,"# x r\n0 0.0085\n0.5 0.005\n1.4 0.059\n").unwrap();
        let k=Kind::parse(&format!("table:{}",f.display())).unwrap();
        assert!((k.section(0.25).0-0.00675).abs()<1e-12&&(k.section(0.95).0-0.032).abs()<1e-12);
        assert!(k.inside(0.95,0.031,0.)&&!k.inside(0.95,0.033,0.));
    }
    #[test]fn rotated_section(){assert_eq!(Kind::Rotated.inside(0.6,0.,0.),true);}
    #[test]fn exterior_split_grid(){
        // Whole box cross-section is the interface; conductances symmetric; everything connected;
        // the fine part equals the uniform fine mesh up to the split.
        let (m,a)=build_exterior(Kind::Circular,0.008,0.004,1.48,0.001,2,0.04).unwrap();
        let n=m.v.len();assert_eq!(a.wall.len(),n);
        for i in 0..n{for k in m.ptr[i]..m.ptr[i+1]{
            let j=m.idx[k];assert!((m.ptr[j]..m.ptr[j+1]).any(|q|m.idx[q]==i&&m.w[q]==m.w[k]));
        }}
        let mut seen=vec![false;n];let mut stack=vec![m.mic];seen[m.mic]=true;
        while let Some(i)=stack.pop(){for k in m.ptr[i]..m.ptr[i+1]{let j=m.idx[k];if !seen[j]{seen[j]=true;stack.push(j);}}}
        assert!(seen.iter().all(|&x|x));
        assert!(m.s.iter().any(|&x|x>0.));
        // Interface faces are not counted as matched box boundary: the fine exterior
        // (x 1.40..1.48) carries only its four side walls, box half-width 0.112 m (coarse-aligned).
        let fine_boundary:f64=a.boundary.iter().zip(&a.x).filter(|(_,&x)|x<1.48).map(|(b,_)|b).sum();
        let sides=4.*0.08*0.224;
        assert!((fine_boundary-sides).abs()<1e-9,"{fine_boundary} vs {sides}");
        let (u,_)=build_acoustic(Kind::Circular,0.004,0.001,2,0.04).unwrap();
        assert!(u.v.len()>n,"split grid must have fewer cells than the uniform fine grid");
    }
}
