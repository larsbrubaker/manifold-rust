//! Intersection of a triangle with a plane from its three orientation
//! signs. Features 0..3 are on-plane vertices, 3..6 are open edges
//! crossing the plane. This order keeps the existing endpoint tie breaks.
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

#[cfg_attr(verus_keep_ghost, verus_verify)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Section {
    Separate,
    Coplanar,
    Point(usize),
    Segment(usize, usize),
}

#[cfg(verus_keep_ghost)]
verus! {
pub(super) open spec fn crosses(s:[i8;3],i:int)->bool {
    let a=s[i];
    let b=s[(i+1)%3];
    (a<0 && b>0)||(a>0 && b<0)
}
pub(super) open spec fn feature(s:[i8;3],i:int)->bool {
    0<=i<6 && (if i<3{s[i]==0}else{crosses(s,i-3)})
}

pub(super) open spec fn plane(s:[i8;3],r:Section)->bool {
    &&& (r is Separate)==((s[0]>0 && s[1]>0 && s[2]>0)||(s[0]<0 && s[1]<0 && s[2]<0))
    &&& (r is Coplanar)==(s[0]==0 && s[1]==0 && s[2]==0)
    &&& match r {
        Section::Separate=>forall|i:int| !#[trigger] feature(s,i),
        Section::Coplanar=>true,
        Section::Point(x)=>x<3 && forall|i:int|#[trigger] feature(s,i)==(i==x),
        Section::Segment(x,y)=>x<y<6 && forall|i:int|#[trigger] feature(s,i)==(i==x || i==y),
    }
}
}

#[cfg_attr(verus_keep_ghost,verus_spec(r=> ensures plane(s,r),))]
pub(super) fn section(s: [i8; 3]) -> Section {
    use Section::*;
    let [a, b, c] = s;
    if a == 0 {
        if b == 0 {
            return if c == 0 { Coplanar } else { Segment(0, 1) };
        }
        if c == 0 {
            return Segment(0, 2);
        }
        return if (b < 0) == (c < 0) {
            Point(0)
        } else {
            Segment(0, 4)
        };
    }
    if b == 0 {
        if c == 0 {
            return Segment(1, 2);
        }
        return if (a < 0) == (c < 0) {
            Point(1)
        } else {
            Segment(1, 5)
        };
    }
    if c == 0 {
        return if (a < 0) == (b < 0) {
            Point(2)
        } else {
            Segment(2, 3)
        };
    }
    if (a < 0) == (b < 0) {
        if (a < 0) == (c < 0) {
            Separate
        } else {
            Segment(4, 5)
        }
    } else if (a < 0) == (c < 0) {
        Segment(3, 4)
    } else {
        Segment(3, 5)
    }
}

// Interval endpoints are symbolic indices into four exact parameters.
// A one-point section uses the same endpoint twice. Keep the first
// endpoint on ties, both within an operand and across the two operands.
#[cfg_attr(verus_keep_ghost, verus_verify)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Overlap {
    Empty,
    Touch(usize),
    Span(usize, usize),
}

#[cfg(verus_keep_ghost)]
verus! {
#[verifier::prophetic]
pub(super) open spec fn compares<F:Fn(usize,usize)->i8>(f:F,p:Seq<int>)->bool {
    &&& p.len()==4
    &&& forall|i:usize,j:usize|i<4 && j<4 ==> #[trigger] f.requires((i,j))
    &&& forall|i:usize,j:usize,r:i8| i<4 && j<4 && #[trigger] f.ensures((i,j),r) ==>
        ((r<0)==(p[i as int]<p[j as int]) && (r==0)==(p[i as int]==p[j as int]))
}

pub(super) open spec fn between(x:int,a:int,b:int)->bool {
    a<=x<=b || b<=x<=a
}
pub(super) open spec fn contains(r:Overlap,p:Seq<int>,x:int)->bool {
    match r {
        Overlap::Empty=>false,
        Overlap::Touch(i)=>x==p[i as int],
        Overlap::Span(i,j)=>p[i as int]<=x<=p[j as int],
    }
}

pub(super) open spec fn exact(r:Overlap,p:Seq<int>)->bool{
    &&& match r {
        Overlap::Empty=>true,
        Overlap::Touch(i)=>i<4,
        Overlap::Span(i,j)=>i<4 && j<4 && p[i as int]<p[j as int],
    }
    &&& forall|x:int|#[trigger] contains(r,p,x)==(between(x,p[0],p[1]) && between(x,p[2],p[3]))
}
}

#[cfg_attr(verus_keep_ghost,verus_spec(r=>
    requires exists|p:Seq<int>| #[trigger] compares(cmp,p),
    ensures forall|p:Seq<int>| #[trigger] compares(cmp,p) ==> exact(r,p),
))]
pub(super) fn overlap<F: Fn(usize, usize) -> i8>(cmp: F) -> Overlap {
    #[cfg(verus_keep_ghost)]
    proof! {let ghost p=choose|p:Seq<int>|compares(cmp,p);}
    let a = cmp(0, 1);
    let b = cmp(2, 3);
    let al = if a <= 0 { 0 } else { 1 };
    let ah = if a >= 0 { 0 } else { 1 };
    let bl = if b <= 0 { 2 } else { 3 };
    let bh = if b >= 0 { 2 } else { 3 };
    let lo = if cmp(al, bl) >= 0 { al } else { bl };
    let hi = if cmp(ah, bh) <= 0 { ah } else { bh };
    let order = cmp(lo, hi);
    if order > 0 {
        Overlap::Empty
    } else if order == 0 {
        Overlap::Touch(lo)
    } else {
        Overlap::Span(lo, hi)
    }
}

// Closed half-plane clipping. Boundary points are emitted once as
// the end of the incoming edge. Only strict sign changes need division.
#[cfg_attr(verus_keep_ghost,verus_spec(r=>
    ensures r.0==((a<0 && b>0)||(a>0 && b<0)), r.1==(b>=0),
            r.0 ==> a!=b && 0 < (if a>0 {a as int}else{-(a as int)}) <
                (if a>0 {a as int-b as int}else{b as int-a as int}),
))]
pub(super) fn clip_step(a: i8, b: i8) -> (bool, bool) {
    (a != 0 && b != 0 && (a < 0) != (b < 0), b >= 0)
}

#[cfg(verus_keep_ghost)]
verus! {
// Integer heights after a common exact scaling. Normalising the
// denominator gives an interior convex combination on the plane.
proof fn crossing(a:int,b:int)
    requires a<0<b || b<0<a,
    ensures ({
        let n=if a>0{a}else{-a};
        let d=if a>0{a-b}else{b-a};
        0<n<d && (d-n)*a+n*b==0
    })
{
    assert(a*b==b*a) by(nonlinear_arith);
    if a>0 {assert(a-b-a == -b);} else {assert(b-a-(-a)==b);}
    assert((-b)*a+a*b==0 && b*a+(-a)*b==0) by(nonlinear_arith);
}
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn every_sign_pattern_and_closed_clip_transition() {
        for a in -1..=1 {
            for b in -1..=1 {
                assert_eq!(clip_step(a, b), (a * b < 0, b >= 0));
                for c in -1..=1 {
                    let s = [a, b, c];
                    let ids: Vec<_> = (0..6)
                        .filter(|&i| {
                            if i < 3 {
                                s[i] == 0
                            } else {
                                s[i - 3] * s[(i + 1) % 3] < 0
                            }
                        })
                        .collect();
                    assert_eq!(
                        section(s),
                        match ids.as_slice() {
                            [] => Section::Separate,
                            [i] => Section::Point(*i),
                            [i, j] => Section::Segment(*i, *j),
                            [0, 1, 2] => Section::Coplanar,
                            _ => unreachable!(),
                        }
                    );
                }
            }
        }
    }
    #[test]
    fn all_interval_orders_and_equalities() {
        for n in 0..256 {
            let p = [n % 4, n / 4 % 4, n / 16 % 4, n / 64];
            let lo = p[0].min(p[1]).max(p[2].min(p[3]));
            let hi = p[0].max(p[1]).min(p[2].max(p[3]));
            match overlap(|i, j| p[i].cmp(&p[j]) as i8) {
                Overlap::Empty => assert!(lo > hi),
                Overlap::Touch(i) => assert_eq!((lo, hi), (p[i], p[i])),
                Overlap::Span(i, j) => {
                    assert!(lo < hi);
                    assert_eq!((lo, hi), (p[i], p[j]));
                }
            }
        }
    }
}
