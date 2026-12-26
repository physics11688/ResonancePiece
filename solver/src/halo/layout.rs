//! Experimental graph layout and edge-aware contiguous partition cuts.
use super::Mesh;
pub(super) fn cuts(mesh:&Mesh,workers:usize,aware:bool)->Vec<usize>{
    let n=mesh.v.len();
    if !aware{return (0..=workers).map(|w|w*n/workers).collect()}
    let mut delta=vec![0i64;n+1];
    for i in 0..n{
        for &j in &mesh.idx[mesh.ptr[i]..mesh.ptr[i+1]]{
            let a=i.min(j);let b=i.max(j);
            if a<b{delta[a+1]+=1;delta[b+1]-=1;}
        }
    }
    let mut cross=0;
    for d in &mut delta{cross+=*d;*d=cross;}
    let mut cuts=vec![0];
    let radius=(n/workers/8).max(1);
    for w in 1..workers{
        let target=w*n/workers;
        let lo=target.saturating_sub(radius).max(cuts[w-1]+1);
        let hi=(target+radius).min(n-(workers-w));
        // Modest penalty for imbalance; prefer fewer crossing edges.
        let cut=(lo..=hi).min_by_key(|&i|(delta[i]+2*i.abs_diff(target) as i64,i.abs_diff(target))).unwrap_or(target);
        cuts.push(cut);
    }
    cuts.push(n);cuts
}
pub(super) fn reorder(mesh:&mut Mesh,workers:usize){reorder_by(mesh,workers,false)}
pub(super) fn reorder_by(mesh:&mut Mesh,workers:usize,degree:bool){
    let n=mesh.v.len();
    let mut order=Vec::with_capacity(n);
    // Stable regular-first ordering within original shards. Preserve row edge
    // order, source/mic identity and coefficients. May reduce or improve locality.
    for w in 0..workers{
        let range=w*n/workers..(w+1)*n/workers;
        if degree{let mut block:Vec<_>=range.collect();block.sort_by_key(|&i|mesh.ptr[i+1]-mesh.ptr[i]);order.extend(block);}else{
            for regular in [true,false]{order.extend(range.clone().filter(|&i|(mesh.ptr[i+1]-mesh.ptr[i]==6)==regular));}
        }
    }
    let mut inverse=vec![0;n];
    for (i,&j) in order.iter().enumerate(){inverse[j]=i;}
    let mut ptr=vec![0];let mut idx=Vec::with_capacity(mesh.idx.len());let mut weights=Vec::with_capacity(mesh.w.len());
    for &j in &order{
        let r=mesh.ptr[j]..mesh.ptr[j+1];
        idx.extend(mesh.idx[r.clone()].iter().map(|&i|inverse[i]));
        weights.extend_from_slice(&mesh.w[r]);ptr.push(idx.len());
    }
    let remap=|v:&[f32]|order.iter().map(|&i|v[i]).collect::<Vec<_>>();
    mesh.v=remap(&mesh.v);mesh.d=remap(&mesh.d);mesh.s=remap(&mesh.s);
    mesh.mic=inverse[mesh.mic];mesh.ptr=ptr;mesh.idx=idx;mesh.w=weights;
}
