//! Integer validation at the MeshGL import boundary. Keep counts wide
//! until every value needed by the signed half-edge representation fits.
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

#[cfg_attr(verus_keep_ghost, verus_verify)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Layout {
    Empty,
    MissingPositions,
    BadProperties,
    BadTriangles,
    TooLarge,
    Ready(usize, usize, usize),
}

#[cfg_attr(verus_keep_ghost, verus_spec(result =>
    ensures
        (result == Layout::Empty) == (properties == 0 && corners == 0),
        (result matches Layout::Ready(_,_,_)) == (
            (properties != 0 || corners != 0) && 3 <= stride <= usize::MAX
            && properties % (stride as usize) == 0 && corners % 3 == 0
            && properties / (stride as usize) <= i32::MAX && corners <= i32::MAX),
        result matches Layout::Ready(s,n,t) ==> (
            s == stride && 3 <= s && n <= i32::MAX && 3*t <= i32::MAX
            && 3*t == corners && n*s == properties),
))]
pub(crate) fn layout(stride: u64, properties: usize, corners: usize) -> Layout {
    if properties == 0 && corners == 0 {
        return Layout::Empty;
    }
    if stride < 3 {
        return Layout::MissingPositions;
    }
    if stride > usize::MAX as u64 {
        return Layout::TooLarge;
    }
    let s = stride as usize;
    if properties % s != 0 {
        return Layout::BadProperties;
    }
    if corners % 3 != 0 {
        return Layout::BadTriangles;
    }
    let n = properties / s;
    if n > i32::MAX as usize || corners > i32::MAX as usize {
        return Layout::TooLarge;
    }
    #[cfg(verus_keep_ghost)]
    proof! {
        vstd::arithmetic::div_mod::lemma_fundamental_div_mod(properties as int,s as int);
        vstd::arithmetic::mul::lemma_mul_is_commutative(s as int,n as int);
    }
    Layout::Ready(s, n, corners / 3)
}

// The transform table is optional. Compare counts by division to
// avoid overflowing a host-sized product for malformed metadata.
#[cfg_attr(verus_keep_ghost, verus_spec(ok =>
    ensures ok == (values == 0 || values == 12*runs),
))]
pub(crate) fn transforms(values: usize, runs: usize) -> bool {
    values == 0 || (values % 12 == 0 && values / 12 == runs)
}

#[cfg(verus_keep_ghost)]
verus! {
#[verifier::prophetic]
pub(crate) open spec fn value<I,F:Fn(I)->u64>(f:F,x:I) -> u64 {
    choose|k:u64| f.ensures((x,),k)
}

#[verifier::prophetic]
pub(crate) open spec fn conversion<I,F:Fn(I)->u64>(f:F) -> bool {
    &&& forall|x:I| #[trigger] f.requires((x,))
    &&& forall|x:I,k:u64| #[trigger] f.ensures((x,),k) ==> k == value(f,x)
}
}

// The two supported encodings widen losslessly. Verify a whole table
// before casting any vertex index to a signed kernel index.
#[cfg_attr(verus_keep_ghost, verus_spec(ok =>
    requires conversion(f), n <= i32::MAX,
    ensures ok == (forall|i:int| 0 <= i < ids.len() ==> value(f,#[trigger] ids@[i]) < n),
        ok ==> forall|i:int| 0 <= i < ids.len() ==> (
            0 <= (value(f,#[trigger] ids@[i]) as i32) < n
            && (value(f,ids@[i]) as i32) == value(f,ids@[i])),
))]
pub(crate) fn bounded<I: Copy, F: Fn(I) -> u64>(ids: &[I], n: usize, f: F) -> bool {
    let mut i = 0;
    #[cfg_attr(verus_keep_ghost, verus_spec(
        invariant conversion(f), i <= ids.len(), n <= i32::MAX,
            forall|j:int| 0 <= j < i ==> value(f,#[trigger] ids@[j]) < n,
        decreases ids.len()-i
    ))]
    while i < ids.len() {
        if f(ids[i]) >= n as u64 {
            return false;
        }
        i += 1;
    }
    true
}

// Trigger on the complete predicate. Triggering on runs[i] also
// instantiates the preceding run recursively through runs[i-1].
#[cfg(verus_keep_ghost)]
verus! {
#[verifier::prophetic]
pub(crate) open spec fn run_at<I,F:Fn(I)->u64>(runs:Seq<I>,corners:usize,f:F,i:int)->bool {
    let x=value(f,runs[i]);
    x <= corners && x % 3 == 0 &&
        (if i==0 { x==0 } else { value(f,runs[i-1]) <= x })
}
}

#[cfg_attr(verus_keep_ghost, verus_spec(ok =>
    requires conversion(f),
    ensures ok == (forall|i:int| 0 <= i < runs.len() ==> #[trigger] run_at(runs@,corners,f,i)),
))]
pub(crate) fn ordered_runs<I: Copy, F: Fn(I) -> u64>(runs: &[I], corners: usize, f: F) -> bool {
    let mut i = 0;
    let mut previous = 0;
    #[cfg_attr(verus_keep_ghost, verus_spec(
        invariant conversion(f), i <= runs.len(),
            i > 0 ==> previous == value(f,runs@[i-1]),
            forall|j:int| 0 <= j < i ==> #[trigger] run_at(runs@,corners,f,j),
        decreases runs.len()-i
    ))]
    while i < runs.len() {
        let x = f(runs[i]);
        if x > corners as u64 || x % 3 != 0 || (if i == 0 { x != 0 } else { x < previous }) {
            #[cfg(verus_keep_ghost)]
            proof! {assert(!run_at(runs@,corners,f,i as int));}
            return false;
        }
        previous = x;
        i += 1;
    }
    true
}

// A property vertex redirects directly to a position vertex. Merge pairs
// are assignments in order, not union-find operations. This preserves UV
// seams and the existing last assignment rule for duplicate sources.
#[cfg(verus_keep_ghost)]
verus! {
#[verifier::prophetic]
pub(crate) open spec fn redirects<I,F:Fn(I)->u64>(
    from:Seq<I>,to:Seq<I>,f:F,k:int,m:Seq<i32>
) -> bool {
    &&& forall|i:int| 0 <= i < m.len() ==> 0 <= #[trigger] m[i] < m.len()
    &&& forall|i:int| 0 <= i < m.len() && #[trigger] m[i] != i ==>
        exists|j:int| 0 <= j < k && value(f,#[trigger] from[j]) == i && value(f,to[j]) == m[i]
    &&& forall|j:int| 0 <= j < k && (forall|a:int| j < a < k ==> value(f,#[trigger] from[a]) != value(f,from[j]))
        ==> m[value(f,#[trigger] from[j]) as int] == value(f,to[j])
}
}

#[cfg_attr(verus_keep_ghost,verus_spec(m =>
    requires conversion(f), n <= i32::MAX, from.len()==to.len(),
        forall|i:int| 0 <= i < from.len() ==> value(f,#[trigger] from@[i]) < n,
        forall|i:int| 0 <= i < to.len() ==> value(f,#[trigger] to@[i]) < n,
    ensures m@.len() == n, redirects(from@,to@,f,from.len() as int,m@),
))]
pub(crate) fn merge_map<I: Copy, F: Fn(I) -> u64>(
    n: usize,
    from: &[I],
    to: &[I],
    f: F,
) -> Vec<i32> {
    let mut m = Vec::with_capacity(n);
    #[cfg_attr(verus_keep_ghost, verus_spec(
        invariant m@.len() <= n <= i32::MAX, forall|i:int| 0 <= i < m@.len() ==> #[trigger] m@[i] == i,
        decreases n-m@.len()
    ))]
    while m.len() < n {
        m.push(m.len() as i32);
    }
    let mut i = 0;
    #[cfg_attr(verus_keep_ghost, verus_spec(
        invariant i <= from.len() == to.len(), m@.len() == n <= i32::MAX, conversion(f),
            forall|j:int| 0 <= j < from.len() ==> value(f,#[trigger] from@[j]) < n,
            forall|j:int| 0 <= j < to.len() ==> value(f,#[trigger] to@[j]) < n,
            redirects(from@,to@,f,i as int,m@),
        decreases from.len()-i
    ))]
    while i < from.len() {
        m[f(from[i]) as usize] = f(to[i]) as i32;
        i += 1;
    }
    m
}

#[cfg(verus_keep_ghost)]
verus! {
pub(crate) open spec fn target(m:Seq<i32>,v:i32) -> i32 {
    if m.len() == 0 {v} else {m[v as int]}
}
}

#[cfg_attr(verus_keep_ghost,verus_spec(out =>
    requires 0 <= a, 0 <= b, 0 <= c,
        m.len() > 0 ==> a < m.len() && b < m.len() && c < m.len(),
        forall|i:int| 0 <= i < m.len() ==> 0 <= #[trigger] m@[i] < m.len(),
    ensures out.is_some() == (target(m@,a)!=target(m@,b) && target(m@,b)!=target(m@,c) && target(m@,c)!=target(m@,a)),
        out matches Some((x,y,z)) ==> x==target(m@,a) && y==target(m@,b) && z==target(m@,c)
            && (m.len() > 0 ==> 0 <= x < m.len() && 0 <= y < m.len() && 0 <= z < m.len()),
))]
pub(crate) fn triangle(m: &[i32], a: i32, b: i32, c: i32) -> Option<(i32, i32, i32)> {
    let (x, y, z) = if m.is_empty() {
        (a, b, c)
    } else {
        (m[a as usize], m[b as usize], m[c as usize])
    };
    if x == y || y == z || z == x {
        None
    } else {
        Some((x, y, z))
    }
}
