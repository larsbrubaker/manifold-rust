//! Signed multiplicities and contiguous output vertex ranges for
//! Boolean assembly. No wrapping arithmetic or i32::MIN.abs().
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

#[cfg(verus_keep_ghost)]
verus! {
pub(crate) open spec fn weight(v:int,include:bool,positive:bool)->int {
    (if include {1int}else{0int})+(if positive {v}else{-v})
}

pub(crate) open spec fn width(v:int)->int {if v<0{-v}else{v}}

pub(crate) open spec fn total(input:Seq<i32>,n:nat,include:bool,positive:bool)->int
    decreases n,
{
    if n==0 {0} else {total(input,(n-1) as nat,include,positive)+width(weight(input[n-1] as int,include,positive))}
}

proof fn monotone(s:Seq<i32>,a:nat,b:nat,c:bool,d:bool)
    requires a<=b<=s.len(),
    ensures total(s,a,c,d)<=total(s,b,c,d),
    decreases b,
{
    if a<b {monotone(s,a,(b-1) as nat,c,d);}
}

pub(crate) open spec fn entry(input:Seq<i32>,init:i32,include:bool,positive:bool,
    counts:Seq<i32>, starts:Seq<i32>, end:i32,i:int)->bool {
        &&& counts[i]==weight(input[i] as int,include,positive)
        &&& init<= starts[i]<=end
        &&& starts[i]==init+total(input,i as nat,include,positive)
        &&& starts[i]+width(counts[i] as int)<=end
}
pub(crate) open spec fn ranges(input:Seq<i32>,init:i32,include:bool,positive:bool,
    counts:Seq<i32>, starts:Seq<i32>, end:i32)->bool {
    &&& counts.len()==starts.len()<=input.len()
    &&& 0<=init<=end
    &&& end==init+total(input,counts.len(),include,positive)
    &&& forall|i:int|0<=i<counts.len() ==> #[trigger] entry(input,init,include,positive,counts,starts,end,i)
}
proof fn extend(input:Seq<i32>,init:i32,c:bool,d:bool,counts:Seq<i32>,starts:Seq<i32>,end:i32,w:i32,next:i32)
    requires ranges(input,init,c,d,counts,starts,end), counts.len()<input.len(),
        w==weight(input[counts.len() as int] as int,c,d),
        next==end+width(w as int),
    ensures ranges(input,init,c,d,counts.push(w),starts.push(end),next),
{
    let cs=counts.push(w);
    let ss=starts.push(end);
    assert(cs.len()==ss.len()<=input.len());
    assert(0<=init<=next);
    assert(next==init+total(input,cs.len(),c,d));
    assert(total(input,cs.len(),c,d)==total(input,counts.len(),c,d)+width(w as int));
    assert forall|j:int|0<=j<cs.len() implies #[trigger] entry(input,init,c,d,cs,ss,next,j) by {
        if j<counts.len() {
            assert(entry(input,init,c,d,counts,starts,end,j));
        }
    }
}

}

pub(crate) type Layout = (Vec<i32>, Vec<i32>, i32);

#[cfg_attr(verus_keep_ghost,verus_spec(r=>
    requires init>=0,
    ensures match r {
        Some((c,s,e))=>c.len()==input.len() && ranges(input@,init,include,positive,c@,s@,e),
        None=>init+total(input@,input@.len(),include,positive)>i32::MAX,
    },
))]
pub(crate) fn layout(input: &[i32], init: i32, include: bool, positive: bool) -> Option<Layout> {
    let mut counts = Vec::with_capacity(input.len());
    let mut starts = Vec::with_capacity(input.len());
    let mut end = init;
    let mut i = 0;
    #[cfg_attr(verus_keep_ghost,verus_spec(
        invariant
            i<=input.len(), init>=0,
            counts.len()==i, ranges(input@,init,include,positive,counts@,starts@,end),
        decreases input.len()-i,
    ))]
    while i < input.len() {
        let v = input[i] as i64;
        let w = (if include { 1i64 } else { 0 }) + (if positive { v } else { -v });
        let next = end as i64 + if w < 0 { -w } else { w };
        #[cfg(verus_keep_ghost)]
        proof! {
            assert(next==init+total(input@,(i+1) as nat,include,positive));
        }
        if next > i32::MAX as i64 {
            #[cfg(verus_keep_ghost)]
            proof! {monotone(input@,(i+1) as nat,input@.len(),include,positive);}
            return None;
        }
        #[cfg(verus_keep_ghost)]
        proof! { extend(input@,init,include,positive,counts@,starts@,end,w as i32,next as i32); }
        counts.push(w as i32);
        starts.push(end);
        end = next as i32;
        i += 1;
    }
    Some((counts, starts, end))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn contiguous_through_empty_and_signed_blocks() {
        let (counts, starts, end) = layout(&[1, 0, 3, -2], 4, true, false).unwrap();
        assert_eq!(counts, [0, 1, -2, 3]);
        assert_eq!(starts, [4, 4, 5, 7]);
        assert_eq!(end, 10);
        assert_eq!(layout(&[], end, false, true).unwrap().2, end);
    }
    #[test]
    fn refuses_overflow_before_vertex_allocation() {
        for v in [i32::MIN, i32::MAX] {
            assert!(layout(&[v], 1, false, true).is_none());
            assert!(layout(&[v], 1, false, false).is_none());
        }
        assert_eq!(layout(&[i32::MAX], 0, false, true).unwrap().2, i32::MAX);
        assert!(layout(&[i32::MIN], 0, true, false).is_none());
        assert!(layout(&[i32::MAX, -1], 0, false, true).is_none());
    }
}
